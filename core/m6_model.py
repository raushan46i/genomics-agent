"""Train-only LightGBM fusion with OOF calibration and test predictions."""

from __future__ import annotations

from pathlib import Path

import joblib
import lightgbm as lgb
import numpy as np
import pandas as pd
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold, cross_val_predict

from core.m5_model import (
    CLINVAR_DEPENDENT_PREDICTORS,
    PREDICTORS,
    _best_threshold,
    _mcc,
    _number,
    _prior_only_groups,
    _train_priors,
    model_group,
)


PARAM_GRID = {
    "num_leaves": [15, 31],
    "learning_rate": [0.05, 0.1],
    "n_estimators": [100, 200],
    "min_child_samples": [20, 50],
}
MODEL_CONFIGS = (
    ("m6_with_router", True, {item.name for item in PREDICTORS}),
    ("m6_without_router", False, {item.name for item in PREDICTORS}),
    (
        "m6_without_clinvar",
        True,
        {item.name for item in PREDICTORS} - CLINVAR_DEPENDENT_PREDICTORS,
    ),
)


def _features(
    rows: list[dict[str, str]],
    predictor_names: set[str],
    include_router: bool,
    router_categories: list[str] | None = None,
) -> pd.DataFrame:
    data: dict[str, object] = {}
    for predictor in PREDICTORS:
        if predictor.name not in predictor_names:
            continue
        column = f"cal_{predictor.name}"
        values = [_number(row.get(column)) for row in rows]
        data[column] = np.asarray(
            [np.nan if value is None else value for value in values],
            dtype=np.float64,
        )
        data[f"missing_{predictor.name}"] = np.asarray(
            [value is None for value in values],
            dtype=np.int8,
        )
    frame = pd.DataFrame(data)
    if include_router:
        groups = [model_group(row["router_class"]) for row in rows]
        if router_categories is None:
            router_categories = sorted(set(groups))
        frame["router_group"] = pd.Categorical(
            groups, categories=router_categories
        )
    return frame


def _classifier(seed: int) -> lgb.LGBMClassifier:
    return lgb.LGBMClassifier(
        objective="binary",
        class_weight="balanced",
        random_state=seed,
        n_jobs=1,
        deterministic=True,
        force_col_wise=True,
        verbosity=-1,
    )


def fit_m6_models(
    feature_rows: list[dict[str, str]],
    model_dir: str | Path = "models",
    seed: int = 20250308,
) -> dict[str, object]:
    """Fit all three variants before reading any test labels or predicting test rows."""
    rows = [dict(row) for row in feature_rows]
    group_names = list(
        dict.fromkeys(
            model_group(row["router_class"])
            for row in rows
            if row["split"] == "train"
            and row["label_broad"] in {"0", "1"}
            and row["router_class"]
        )
    )
    prior_only_groups = _prior_only_groups(rows, group_names)
    prior_rates = _train_priors(rows, group_names)
    training = [
        row
        for row in rows
        if row["split"] == "train"
        and row["label_broad"] in {"0", "1"}
        and model_group(row["router_class"]) not in prior_only_groups
    ]
    labels = np.asarray([int(row["label_broad"]) for row in training], dtype=np.int8)
    class_counts = np.bincount(labels, minlength=2)
    if len(training) == 0 or int(class_counts.min()) < 5:
        raise ValueError(
            "M6 requires at least five training records in each label class "
            "after excluding prior-only groups"
        )
    folds = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    output_dir = Path(model_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    fitted: dict[str, dict[str, object]] = {}
    for name, include_router, predictor_names in MODEL_CONFIGS:
        router_categories = (
            sorted({model_group(row["router_class"]) for row in training})
            if include_router
            else None
        )
        training_features = _features(
            training, predictor_names, include_router, router_categories
        )
        search = GridSearchCV(
            estimator=_classifier(seed),
            param_grid=PARAM_GRID,
            scoring="roc_auc",
            cv=folds,
            n_jobs=1,
            refit=True,
            return_train_score=False,
        )
        search.fit(training_features, labels)
        out_of_fold = cross_val_predict(
            search.best_estimator_,
            training_features,
            labels,
            cv=folds,
            method="predict_proba",
            n_jobs=1,
        )[:, 1]
        calibrator = IsotonicRegression(
            y_min=0.0, y_max=1.0, out_of_bounds="clip", increasing=True
        )
        calibrator.fit(out_of_fold, labels)
        calibrated_oof = calibrator.predict(out_of_fold)
        threshold = _best_threshold(calibrated_oof.tolist(), labels.tolist())
        estimator = search.best_estimator_
        importance = estimator.booster_.feature_importance(importance_type="gain")
        importance_rows = [
            {
                "feature": feature,
                "gain": f"{float(gain):.8f}",
            }
            for feature, gain in zip(training_features.columns, importance)
        ]
        artifact_path = output_dir / f"{name}.joblib"
        joblib.dump(
            {
                "estimator": estimator,
                "isotonic": calibrator,
                "threshold": threshold,
                "feature_columns": list(training_features.columns),
                "router_categories": router_categories,
                "predictor_names": sorted(predictor_names),
                "include_router": include_router,
                "seed": seed,
            },
            artifact_path,
        )
        fitted[name] = {
            "estimator": estimator,
            "isotonic": calibrator,
            "threshold": threshold,
            "feature_columns": list(training_features.columns),
            "router_categories": router_categories,
            "predictor_names": predictor_names,
            "include_router": include_router,
            "params": {
                key: value
                for key, value in search.best_params_.items()
            },
            "cv_auc": float(search.best_score_),
            "oof_auc": float(roc_auc_score(labels, out_of_fold)),
            "oof_threshold_mcc": (
                "NA"
                if threshold is None
                else f"{_mcc(labels.tolist(), (calibrated_oof >= threshold).astype(np.int8).tolist()):.8f}"
            ),
            "importance_rows": importance_rows,
            "artifact_path": str(artifact_path),
        }

    test_rows = [
        row
        for row in rows
        if row["split"] == "test" and row["label_broad"] in {"0", "1"}
    ]
    unseen_test_groups = {
        model_group(row["router_class"])
        for row in test_rows
    } - prior_rates.keys()
    prior_only_groups.update(unseen_test_groups)
    prior_rates.update({group: 0.0 for group in unseen_test_groups})
    predictions: dict[str, list[dict[str, object]]] = {}
    for name, model in fitted.items():
        predictor_names = model["predictor_names"]
        include_router = model["include_router"]
        router_categories = model["router_categories"]
        test_features = _features(
            test_rows, predictor_names, include_router, router_categories
        )
        prior_only = set(prior_only_groups)
        non_prior_indices = [
            index
            for index, row in enumerate(test_rows)
            if model_group(row["router_class"]) not in prior_only
        ]
        calibrated_probabilities: dict[int, float] = {}
        if non_prior_indices:
            raw_probabilities = model["estimator"].predict_proba(
                test_features.iloc[non_prior_indices]
            )[:, 1]
            calibrated_values = model["isotonic"].predict(raw_probabilities)
            calibrated_probabilities = {
                index: float(probability)
                for index, probability in zip(non_prior_indices, calibrated_values)
            }
        model_predictions = []
        for index, row in enumerate(test_rows):
            group = model_group(row["router_class"])
            if group in prior_only:
                probability = prior_rates[group]
            else:
                probability = calibrated_probabilities[index]
            threshold = model["threshold"]
            prediction = int(probability > 0.5) if group in prior_only else int(
                threshold is not None and probability >= threshold
            )
            has_score = any(
                _number(row.get(f"cal_{predictor.name}")) is not None
                for predictor in PREDICTORS
                if predictor.name in predictor_names
            )
            model_predictions.append(
                {
                    "VariationID": row["VariationID"],
                    "label": int(row["label_broad"]),
                    "model_group": group,
                    "probability": probability,
                    "prediction": prediction,
                    "scored": has_score,
                }
            )
        predictions[name] = model_predictions

    return {
        "models": fitted,
        "predictions": predictions,
        "test_rows": test_rows,
        "prior_only_groups": sorted(prior_only_groups),
        "prior_rates": prior_rates,
        "train_labelled": len(training),
        "train_pathogenic": int(class_counts[1]),
        "train_benign": int(class_counts[0]),
        "seed": seed,
        "grid": PARAM_GRID,
    }
