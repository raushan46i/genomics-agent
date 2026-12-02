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
    raw_score,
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
M6_REPORT_NAMES = {
    "m6_with_router": "M6 (i) with router",
    "m6_without_router": "M6 (ii) without router",
    "m6_without_clinvar": "M6 (iii) without ClinVar predictors",
}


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


def _read_cached_training_metrics(path: str | Path) -> dict[str, dict[str, str]]:
    text = Path(path).read_text(encoding="utf-8")
    marker = "| Model | Selected parameters | Train CV AUC | OOF train AUC | OOF train MCC | OOF threshold | Saved model |"
    try:
        table = text.split(marker, 1)[1]
    except IndexError as error:
        raise ValueError(f"Cached M6 metrics table not found in {path}") from error

    metrics = {}
    for line in table.splitlines():
        if not line.startswith("|"):
            if metrics:
                break
            continue
        columns = [column.strip() for column in line.strip("|").split("|")]
        if not columns or columns[0] in {"---", "Model"} or set(columns[0]) <= {"-", ":"}:
            continue
        if len(columns) != 7:
            raise ValueError(f"Malformed cached M6 metric row in {path}: {line}")
        metrics[columns[0]] = {
            "cv_auc": columns[2],
            "oof_auc": columns[3],
            "oof_threshold_mcc": columns[4],
        }
    return metrics


def fit_m6_models(
    feature_rows: list[dict[str, str]],
    model_dir: str | Path = "models",
    seed: int = 20250308,
    reuse_existing: bool = False,
    cached_metrics_path: str | Path | None = None,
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

    cached_metrics: dict[str, dict[str, str]] = {}
    if reuse_existing:
        if cached_metrics_path is None:
            raise ValueError("A cached M6 report is required when reusing model artifacts")
        cached_metrics = _read_cached_training_metrics(cached_metrics_path)

    fitted: dict[str, dict[str, object]] = {}
    for name, include_router, predictor_names in MODEL_CONFIGS:
        artifact_path = output_dir / f"{name}.joblib"
        if reuse_existing:
            if not artifact_path.is_file():
                raise FileNotFoundError(f"Requested cached M6 model is missing: {artifact_path}")
            artifact = joblib.load(artifact_path)
            expected_predictors = sorted(predictor_names)
            if (
                artifact.get("seed") != seed
                or artifact.get("include_router") != include_router
                or artifact.get("predictor_names") != expected_predictors
                or M6_REPORT_NAMES[name] not in cached_metrics
            ):
                raise ValueError(f"Cached M6 model does not match the current setup: {artifact_path}")
            estimator = artifact["estimator"]
            booster = estimator.booster_
            importance_rows = [
                {"feature": feature, "gain": f"{float(gain):.8f}"}
                for feature, gain in zip(
                    booster.feature_name(),
                    booster.feature_importance(importance_type="gain"),
                )
            ]
            fitted[name] = {
                **artifact,
                "params": {
                    key: estimator.get_params()[key]
                    for key in ("learning_rate", "min_child_samples", "n_estimators", "num_leaves")
                },
                "cv_auc": float(cached_metrics[M6_REPORT_NAMES[name]]["cv_auc"]),
                "oof_auc": float(cached_metrics[M6_REPORT_NAMES[name]]["oof_auc"]),
                "oof_threshold_mcc": cached_metrics[M6_REPORT_NAMES[name]]["oof_threshold_mcc"],
                "importance_rows": importance_rows,
                "artifact_path": str(artifact_path),
            }
            continue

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


def predict_frozen_models(
    feature_rows: list[dict[str, str]],
    training_feature_rows: list[dict[str, str]],
    model_dir: str | Path = "models",
    seed: int = 20250308,
) -> list[dict[str, str]]:
    training = [
        row
        for row in training_feature_rows
        if row["split"] == "train"
        and row["label_broad"] in {"0", "1"}
        and row["router_class"]
    ]
    group_names = list(dict.fromkeys(model_group(row["router_class"]) for row in training))
    if not training:
        raise ValueError("Frozen M6 inference requires the chr22 TRAIN feature rows")
    prior_only_groups = _prior_only_groups(training, group_names)
    prior_rates = _train_priors(training, group_names)
    unseen_groups = {
        model_group(row["router_class"]) for row in feature_rows
    } - prior_rates.keys()
    prior_only_groups.update(unseen_groups)
    prior_rates.update({group: 0.0 for group in unseen_groups})

    output = []
    model_path = Path(model_dir)
    for row in feature_rows:
        group = model_group(row["router_class"])
        output.append(
            {
                "model": "class_only",
                "VariationID": row["VariationID"],
                "model_group": group,
                "probability": f"{prior_rates[group]:.12g}",
                "prediction": str(int(prior_rates[group] > 0.5)),
                "scored": str(
                    any(raw_score(row, predictor) is not None for predictor in PREDICTORS)
                ).lower(),
            }
        )

    for name, include_router, predictor_names in MODEL_CONFIGS:
        artifact_path = model_path / f"{name}.joblib"
        if not artifact_path.is_file():
            raise FileNotFoundError(f"Frozen M6 model is missing: {artifact_path}")
        artifact = joblib.load(artifact_path)
        if (
            artifact.get("seed") != seed
            or artifact.get("include_router") != include_router
            or artifact.get("predictor_names") != sorted(predictor_names)
        ):
            raise ValueError(f"Frozen M6 model does not match expected setup: {artifact_path}")
        features = _features(
            feature_rows,
            predictor_names,
            include_router,
            artifact.get("router_categories"),
        ).reindex(columns=artifact["feature_columns"])
        probabilities: dict[int, float] = {}
        non_prior = [
            index
            for index, row in enumerate(feature_rows)
            if model_group(row["router_class"]) not in prior_only_groups
        ]
        if non_prior:
            raw_probabilities = artifact["estimator"].predict_proba(
                features.iloc[non_prior]
            )[:, 1]
            calibrated = artifact["isotonic"].predict(raw_probabilities)
            probabilities = {
                index: float(value) for index, value in zip(non_prior, calibrated)
            }
        threshold = artifact["threshold"]
        for index, row in enumerate(feature_rows):
            group = model_group(row["router_class"])
            probability = (
                prior_rates[group]
                if group in prior_only_groups
                else probabilities[index]
            )
            has_score = any(
                _number(row.get(f"cal_{predictor.name}")) is not None
                for predictor in PREDICTORS
                if predictor.name in predictor_names
            )
            prediction = (
                int(probability > 0.5)
                if group in prior_only_groups
                else int(threshold is not None and probability >= threshold)
            )
            output.append(
                {
                    "model": name,
                    "VariationID": row["VariationID"],
                    "model_group": group,
                    "probability": f"{probability:.12g}",
                    "prediction": str(prediction),
                    "scored": str(has_score).lower(),
                }
            )
    return output
