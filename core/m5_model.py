"""Train-only score harmonisation, calibration, and baseline evaluation."""

from __future__ import annotations

import hashlib
import math
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from typing import Iterable

import numpy as np
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import roc_auc_score


@dataclass(frozen=True)
class Predictor:
    name: str
    sources: tuple[str, ...]
    direction: str
    ensemble: bool = True


PREDICTORS = (
    Predictor("sift", ("dbnsfp_sift_score",), "lower"),
    Predictor("polyphen2_hdiv", ("dbnsfp_polyphen2_hdiv_score",), "higher"),
    Predictor("polyphen2_hvar", ("dbnsfp_polyphen2_hvar_score",), "higher"),
    Predictor("revel", ("dbnsfp_revel_score",), "higher"),
    Predictor("clinpred", ("dbnsfp_clinpred_score",), "higher"),
    Predictor("dbnsfp_cadd_raw", ("dbnsfp_cadd_raw",), "higher", False),
    Predictor("dbnsfp_cadd_phred", ("dbnsfp_cadd_phred",), "higher", False),
    Predictor("cadd_raw", ("cadd_raw",), "higher", False),
    Predictor("cadd", ("cadd_phred", "dbnsfp_cadd_phred"), "higher"),
    Predictor("dann", ("dbnsfp_dann_score",), "higher"),
    Predictor("fathmm_mkl", ("dbnsfp_fathmm_mkl_coding_score",), "higher"),
    Predictor("alphamissense", ("am_pathogenicity",), "higher"),
    Predictor("dbscsnv_ada", ("dbscsnv_ada_score",), "higher"),
    Predictor("dbscsnv_rf", ("dbscsnv_rf_score",), "higher"),
)
CALIBRATED_FEATURE_COLUMNS = tuple(f"cal_{item.name}" for item in PREDICTORS)
MODEL_ONLY_OTHER = {"structural", "inframe_indel", "intergenic", "unclassified"}
MIN_CALIBRATION_RECORDS = 100
MIN_PATHOGENIC_RECORDS = 30
CLINVAR_DEPENDENT_PREDICTORS = {"clinpred", "alphamissense"}


def model_group(router_class: str) -> str:
    return "other" if router_class in MODEL_ONLY_OTHER else router_class


def _number(value: str | None) -> float | None:
    if value is None or value.strip() in {"", ".", "NA"}:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


def raw_score(row: dict[str, str], predictor: Predictor) -> float | None:
    for column in predictor.sources:
        value = _number(row.get(column))
        if value is not None:
            return value
    return None


def _directed(value: float, direction: str) -> float:
    return -value if direction == "lower" else value


def _rank_transform(value: float, direction: str, training_values: list[float]) -> float:
    directed = _directed(value, direction)
    left = bisect_left(training_values, directed)
    right = bisect_right(training_values, directed)
    rank = (left + right - 1) / 2
    if len(training_values) < 2:
        return 0.5
    return min(1.0, max(0.0, rank / (len(training_values) - 1)))


def _auc(labels: list[int], scores: list[float | None]) -> float | None:
    if len(set(labels)) < 2:
        return None
    if not any(score is None for score in scores):
        return float(roc_auc_score(labels, scores))

    positive = sum(label == 1 for label in labels)
    negative = sum(label == 0 for label in labels)
    scored = [
        (label, score)
        for label, score in zip(labels, scores)
        if score is not None
    ]
    scored_positive = sum(label == 1 for label, _score in scored)
    scored_negative = sum(label == 0 for label, _score in scored)
    scored_pairs = scored_positive * scored_negative
    scored_auc = (
        float(
            roc_auc_score(
                [label for label, _score in scored],
                [score for _label, score in scored],
            )
        )
        if scored_pairs
        else 0.5
    )
    total_pairs = positive * negative
    return (
        scored_auc * scored_pairs + 0.5 * (total_pairs - scored_pairs)
    ) / total_pairs


def _mcc(labels: list[int], predictions: list[int]) -> float:
    tp = sum(y == 1 and p == 1 for y, p in zip(labels, predictions))
    tn = sum(y == 0 and p == 0 for y, p in zip(labels, predictions))
    fp = sum(y == 0 and p == 1 for y, p in zip(labels, predictions))
    fn = sum(y == 1 and p == 0 for y, p in zip(labels, predictions))
    denominator = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return 0.0 if denominator == 0 else (tp * tn - fp * fn) / denominator


def _best_threshold(scores: list[float], labels: list[int]) -> float | None:
    if not scores:
        return None
    candidates = [-math.inf, *sorted(set(scores)), math.inf]
    best_threshold = candidates[0]
    best_mcc = -math.inf
    for threshold in candidates:
        predictions = [int(score >= threshold) for score in scores]
        score_mcc = _mcc(labels, predictions)
        if score_mcc > best_mcc or (
            score_mcc == best_mcc and threshold > best_threshold
        ):
            best_mcc = score_mcc
            best_threshold = threshold
    return best_threshold


def _stable_seed(seed: int, key: str) -> int:
    digest = hashlib.sha256(key.encode("utf-8")).digest()
    return (seed + int.from_bytes(digest[:4], "big")) % (2**32)


def _bootstrap_intervals(
    labels: list[int],
    scores: list[float],
    predictions: list[int],
    seed: int,
    replicates: int,
) -> dict[str, str]:
    if not labels:
        return {"accuracy": "NA", "mcc": "NA", "auc": "NA"}
    labels_array = np.asarray(labels, dtype=np.int8)
    scores_array = np.asarray(scores, dtype=object)
    predictions_array = np.asarray(predictions, dtype=np.int8)
    class_indices = [
        np.flatnonzero(labels_array == label)
        for label in (0, 1)
    ]
    rng = np.random.default_rng(seed)
    estimates: dict[str, list[float]] = {
        "accuracy": [],
        "mcc": [],
        "auc": [],
    }
    for _ in range(replicates):
        if all(len(indices) for indices in class_indices):
            selected = np.concatenate(
                [
                    rng.choice(indices, size=len(indices), replace=True)
                    for indices in class_indices
                ]
            )
        else:
            selected = rng.choice(len(labels_array), size=len(labels_array), replace=True)
        sample_labels = labels_array[selected].tolist()
        sample_scores = scores_array[selected].tolist()
        sample_predictions = predictions_array[selected].tolist()
        estimates["accuracy"].append(
            sum(y == prediction for y, prediction in zip(sample_labels, sample_predictions))
            / len(sample_labels)
        )
        estimates["mcc"].append(_mcc(sample_labels, sample_predictions))
        auc = _auc(sample_labels, sample_scores)
        if auc is not None:
            estimates["auc"].append(auc)

    intervals = {}
    for metric, values in estimates.items():
        if not values:
            intervals[metric] = "NA"
            continue
        values.sort()
        low = values[int(0.025 * (len(values) - 1))]
        high = values[int(0.975 * (len(values) - 1))]
        intervals[metric] = f"{low:.4f}-{high:.4f}"
    return intervals


def _fit_group_calibrators(
    rows: list[dict[str, str]],
    group_names: list[str],
    prior_only_groups: set[str],
) -> tuple[
    dict[tuple[str, str], IsotonicRegression],
    dict[str, list[float]],
    list[dict[str, str]],
]:
    training = [row for row in rows if row["split"] == "train"]
    rank_values: dict[str, list[float]] = {}
    for predictor in PREDICTORS:
        values = [
            _directed(score, predictor.direction)
            for row in training
            if (score := raw_score(row, predictor)) is not None
        ]
        rank_values[predictor.name] = sorted(values)

    calibrators: dict[tuple[str, str], IsotonicRegression] = {}
    status_rows: list[dict[str, str]] = []
    for group in group_names:
        group_training = [
            row
            for row in training
            if row["label_broad"] in {"0", "1"}
            and model_group(row["router_class"]) == group
        ]
        for predictor in PREDICTORS:
            scored = [
                (row, raw_score(row, predictor))
                for row in group_training
            ]
            scored = [(row, score) for row, score in scored if score is not None]
            count = len(scored)
            status = "fit"
            if group in prior_only_groups:
                status = "prior_only"
            elif count < MIN_CALIBRATION_RECORDS:
                status = "skipped_lt100"
            else:
                training_values = rank_values[predictor.name]
                x_values = [
                    _rank_transform(score, predictor.direction, training_values)
                    for _row, score in scored
                ]
                y_values = [int(row["label_broad"]) for row, _score in scored]
                calibrator = IsotonicRegression(
                    y_min=0.0,
                    y_max=1.0,
                    out_of_bounds="clip",
                    increasing=True,
                )
                calibrator.fit(x_values, y_values)
                calibrators[(group, predictor.name)] = calibrator
            status_rows.append(
                {
                    "model_group": group,
                    "predictor": predictor.name,
                    "labelled_train_scored": str(count),
                    "status": status,
                }
            )

    return calibrators, rank_values, status_rows


def _calibrated_value(
    row: dict[str, str],
    predictor: Predictor,
    rank_values: dict[str, list[float]],
    calibrators: dict[tuple[str, str], IsotonicRegression],
) -> float | None:
    group = model_group(row["router_class"])
    model = calibrators.get((group, predictor.name))
    score = raw_score(row, predictor)
    training_values = rank_values[predictor.name]
    if model is None or score is None or not training_values:
        return None
    ranked = _rank_transform(score, predictor.direction, training_values)
    return float(model.predict([ranked])[0])


def apply_frozen_calibration(
    rows: list[dict[str, str]],
    training_feature_rows: list[dict[str, str]],
) -> None:
    training = [row for row in training_feature_rows if row["split"] == "train"]
    rank_values = {
        predictor.name: sorted(
            _directed(score, predictor.direction)
            for row in training
            if (score := raw_score(row, predictor)) is not None
        )
        for predictor in PREDICTORS
    }
    maps: dict[tuple[str, str], tuple[list[float], list[float]]] = {}
    for row in training:
        group = model_group(row["router_class"])
        for predictor in PREDICTORS:
            score = raw_score(row, predictor)
            calibrated = _number(row.get(f"cal_{predictor.name}"))
            if score is None or calibrated is None:
                continue
            values = rank_values[predictor.name]
            if not values:
                continue
            rank = _rank_transform(score, predictor.direction, values)
            xs, ys = maps.setdefault((group, predictor.name), ([], []))
            xs.append(rank)
            ys.append(calibrated)

    for key, (xs, ys) in maps.items():
        pairs = sorted(zip(xs, ys))
        unique_xs: list[float] = []
        unique_ys: list[float] = []
        for x_value, y_value in pairs:
            if unique_xs and x_value == unique_xs[-1]:
                if not math.isclose(y_value, unique_ys[-1], abs_tol=1e-12):
                    raise ValueError(f"Conflicting frozen calibration values for {key}")
                continue
            unique_xs.append(x_value)
            unique_ys.append(y_value)
        maps[key] = (unique_xs, unique_ys)

    for row in rows:
        group = model_group(row["router_class"])
        for predictor in PREDICTORS:
            row[f"cal_{predictor.name}"] = ""
            score = raw_score(row, predictor)
            mapping = maps.get((group, predictor.name))
            values = rank_values[predictor.name]
            if score is None or mapping is None or not values:
                continue
            rank = _rank_transform(score, predictor.direction, values)
            xs, ys = mapping
            row[f"cal_{predictor.name}"] = f"{float(np.interp(rank, xs, ys)):.12g}"


def _train_priors(
    rows: list[dict[str, str]], group_names: list[str]
) -> dict[str, float]:
    result = {}
    for group in group_names:
        labels = [
            int(row["label_broad"])
            for row in rows
            if row["split"] == "train"
            and row["label_broad"] in {"0", "1"}
            and model_group(row["router_class"]) == group
        ]
        result[group] = sum(labels) / len(labels) if labels else 0.0
    return result


def _prior_only_groups(
    rows: list[dict[str, str]], group_names: list[str]
) -> set[str]:
    return {
        group
        for group in group_names
        if sum(
            row["label_broad"] == "1"
            for row in rows
            if row["split"] == "train"
            and row["label_broad"] in {"0", "1"}
            and model_group(row["router_class"]) == group
        )
        < MIN_PATHOGENIC_RECORDS
    }


def _ensemble_score(
    row: dict[str, str],
    predictor_names: set[str],
    weights: dict[tuple[str, str], float],
    prior_rates: dict[str, float],
    prior_only_groups: set[str],
) -> float | None:
    group = model_group(row["router_class"])
    if group in prior_only_groups:
        return prior_rates[group]
    values = []
    for predictor in PREDICTORS:
        if predictor.name not in predictor_names:
            continue
        value = _number(row.get(f"cal_{predictor.name}"))
        if value is not None:
            values.append(
                (value, weights.get((group, predictor.name), 0.0))
            )
    if not values:
        return None
    weight_total = sum(weight for _value, weight in values)
    if weight_total == 0:
        return sum(value for value, _weight in values) / len(values)
    return sum(value * weight for value, weight in values) / weight_total


def _any_score(row: dict[str, str]) -> bool:
    return any(raw_score(row, predictor) is not None for predictor in PREDICTORS)


def _fit_ensemble_weights(
    rows: list[dict[str, str]],
    group_names: list[str],
    predictor_names: set[str],
    prior_only_groups: set[str],
) -> tuple[dict[tuple[str, str], float], list[dict[str, str]]]:
    weights: dict[tuple[str, str], float] = {}
    rows_out: list[dict[str, str]] = []
    for group in group_names:
        if group in prior_only_groups:
            continue
        for predictor in PREDICTORS:
            if predictor.name not in predictor_names:
                continue
            selected = [
                row
                for row in rows
                if row["split"] == "train"
                and row["label_broad"] in {"0", "1"}
                and model_group(row["router_class"]) == group
                and _number(row.get(f"cal_{predictor.name}")) is not None
            ]
            labels = [int(row["label_broad"]) for row in selected]
            scores = [float(row[f"cal_{predictor.name}"]) for row in selected]
            auc = _auc(labels, scores)
            raw_weight = max(0.0, (auc if auc is not None else 0.5) - 0.5)
            weights[(group, predictor.name)] = raw_weight
            rows_out.append(
                {
                    "model_group": group,
                    "predictor": predictor.name,
                    "labelled_train_scored": str(len(selected)),
                    "train_auc": "NA" if auc is None else f"{auc:.6f}",
                    "weight": f"{raw_weight:.8f}",
                }
            )
    return weights, rows_out


def _test_metrics(
    rows: list[dict[str, str]],
    model_name: str,
    group_name: str,
    view: str,
    coverage_fn,
    prediction_fn,
    score_fn,
    seed: int,
    replicates: int,
) -> dict[str, str]:
    labelled = [
        row
        for row in rows
        if row["split"] == "test" and row["label_broad"] in {"0", "1"}
        and (group_name == "total" or model_group(row["router_class"]) == group_name)
    ]
    scored = [row for row in labelled if coverage_fn(row)]
    selected = scored if view == "scored_only" else labelled
    labels = [int(row["label_broad"]) for row in selected]
    scores = [score_fn(row) for row in selected]
    predictions = [prediction_fn(row) for row in selected]
    intervals = _bootstrap_intervals(
        labels,
        scores,
        predictions,
        _stable_seed(seed, f"{model_name}:{group_name}:{view}"),
        replicates,
    )
    coverage_pct = (100 * len(scored) / len(labelled)) if labelled else 0.0
    accuracy = (
        sum(y == prediction for y, prediction in zip(labels, predictions)) / len(labels)
        if labels
        else None
    )
    mcc = _mcc(labels, predictions) if labels else None
    auc = _auc(labels, scores)
    return {
        "baseline": model_name,
        "model_group": group_name,
        "view": view,
        "test_labelled_records": str(len(labelled)),
        "evaluated_records": str(len(selected)),
        "scored_records": str(len(scored)),
        "unscored_records": str(len(labelled) - len(scored)),
        "coverage_pct": f"{coverage_pct:.4f}",
        "accuracy": "NA" if accuracy is None else f"{accuracy:.4f}",
        "accuracy_ci95": intervals["accuracy"],
        "mcc": "NA" if mcc is None else f"{mcc:.4f}",
        "mcc_ci95": intervals["mcc"],
        "auc": "NA" if auc is None else f"{auc:.4f}",
        "auc_ci95": intervals["auc"],
    }


def fit_and_evaluate(
    feature_rows: list[dict[str, str]],
    router_class_order: Iterable[str] = (),
    seed: int = 20250308,
    bootstrap_replicates: int = 1000,
    evaluate_test: bool = True,
) -> dict[str, object]:
    """Fit on train only; optionally defer held-out evaluation until all models fit."""
    rows = [dict(row) for row in feature_rows]
    group_names = list(
        dict.fromkeys(model_group(name) for name in router_class_order if name)
    )
    for row in rows:
        if row["router_class"]:
            group = model_group(row["router_class"])
            if group not in group_names:
                group_names.append(group)

    prior_only_groups = _prior_only_groups(rows, group_names)
    calibrators, rank_values, calibration_status = _fit_group_calibrators(
        rows, group_names, prior_only_groups
    )
    for row in rows:
        for predictor in PREDICTORS:
            row[f"cal_{predictor.name}"] = ""
            if row["split"] == "train":
                value = _calibrated_value(row, predictor, rank_values, calibrators)
                if value is not None:
                    row[f"cal_{predictor.name}"] = f"{value:.12g}"

    prior_rates = _train_priors(rows, group_names)
    cadd = next(item for item in PREDICTORS if item.name == "cadd")
    thresholds: dict[tuple[str, str], float | None] = {}
    for group in group_names:
        if group in prior_only_groups:
            continue
        training_group = [
            row
            for row in rows
            if row["split"] == "train"
            and row["label_broad"] in {"0", "1"}
            and model_group(row["router_class"]) == group
        ]
        cadd_rows = [
            (row, raw_score(row, cadd))
            for row in training_group
        ]
        cadd_rows = [(row, score) for row, score in cadd_rows if score is not None]
        thresholds[("cadd_phred", group)] = _best_threshold(
            [score for _row, score in cadd_rows],
            [int(row["label_broad"]) for row, _score in cadd_rows],
        )

    all_predictors = {
        item.name for item in PREDICTORS if item.ensemble
    }
    no_clinvar_predictors = all_predictors - CLINVAR_DEPENDENT_PREDICTORS
    ensemble_predictors = {
        "weighted_all": all_predictors,
        "weighted_no_clinvar": no_clinvar_predictors,
    }
    ensemble_weights: dict[str, dict[tuple[str, str], float]] = {}
    weight_rows: list[dict[str, str]] = []
    for name, predictor_names in ensemble_predictors.items():
        weights, details = _fit_ensemble_weights(
            rows, group_names, predictor_names, prior_only_groups
        )
        ensemble_weights[name] = weights
        weight_rows.extend({"ensemble": name, **detail} for detail in details)
        for group in group_names:
            if group in prior_only_groups:
                continue
            train_scores = []
            train_labels = []
            for row in rows:
                if (
                    row["split"] == "train"
                    and row["label_broad"] in {"0", "1"}
                    and model_group(row["router_class"]) == group
                ):
                    score = _ensemble_score(
                        row, predictor_names, weights, prior_rates, prior_only_groups
                    )
                    if score is not None:
                        train_scores.append(score)
                        train_labels.append(int(row["label_broad"]))
            thresholds[(name, group)] = _best_threshold(train_scores, train_labels)

    for row in rows:
        if row["split"] == "train":
            continue
        for predictor in PREDICTORS:
            value = _calibrated_value(row, predictor, rank_values, calibrators)
            if value is not None:
                row[f"cal_{predictor.name}"] = f"{value:.12g}"

    def cadd_value(row: dict[str, str]) -> float | None:
        group = model_group(row["router_class"])
        if group in prior_only_groups:
            return prior_rates[group]
        return raw_score(row, cadd)

    def cadd_prediction(row: dict[str, str]) -> int:
        value = cadd_value(row)
        group = model_group(row["router_class"])
        if group in prior_only_groups:
            return int(value is not None and value > 0.5)
        threshold = thresholds[("cadd_phred", group)]
        return int(value is not None and threshold is not None and value >= threshold)

    def cadd_coverage(row: dict[str, str]) -> bool:
        return raw_score(row, cadd) is not None

    prediction_specs = {
        "class_only": (
            _any_score,
            lambda row: int(prior_rates.get(model_group(row["router_class"]), 0.0) > 0.5),
            lambda row: prior_rates.get(model_group(row["router_class"]), 0.0),
        ),
        "cadd_phred": (cadd_coverage, cadd_prediction, cadd_value),
    }
    for name, predictor_names in ensemble_predictors.items():
        weights = ensemble_weights[name]

        def score_function(row, selected=predictor_names, fitted_weights=weights):
            return _ensemble_score(
                row, selected, fitted_weights, prior_rates, prior_only_groups
            )

        def prediction_function(row, model=name, scorer=score_function):
            value = scorer(row)
            group = model_group(row["router_class"])
            if group in prior_only_groups:
                return int(value is not None and value > 0.5)
            threshold = thresholds[(model, model_group(row["router_class"]))]
            return int(
                value is not None and threshold is not None and value >= threshold
            )

        def coverage_function(row, selected=predictor_names):
            if model_group(row["router_class"]) in prior_only_groups:
                return any(
                    raw_score(row, predictor) is not None
                    for predictor in PREDICTORS
                    if predictor.name in selected
                )
            return any(
                _number(row.get(f"cal_{predictor.name}")) is not None
                for predictor in PREDICTORS
                if predictor.name in selected
            )

        prediction_specs[name] = (
            coverage_function,
            prediction_function,
            score_function,
        )

    evaluation_groups = [
        *(group for group in group_names if group not in prior_only_groups),
        "total",
    ]
    prediction_rows = []
    labelled_test_rows = [
        row
        for row in rows
        if row["split"] == "test" and row["label_broad"] in {"0", "1"}
    ]
    for baseline, (coverage_fn, prediction_fn, score_fn) in prediction_specs.items():
        for row in labelled_test_rows:
            score = score_fn(row)
            prediction_rows.append(
                {
                    "baseline": baseline,
                    "VariationID": row["VariationID"],
                    "label": int(row["label_broad"]),
                    "model_group": model_group(row["router_class"]),
                    "score": score,
                    "prediction": prediction_fn(row),
                    "scored": coverage_fn(row),
                }
            )
    metric_rows = []
    for baseline, (coverage_fn, prediction_fn, score_fn) in prediction_specs.items():
        for group in evaluation_groups:
            for view in ("scored_only", "all_labelled"):
                metric_rows.append(
                    _test_metrics(
                        rows,
                        baseline,
                        group,
                        view,
                        coverage_fn,
                        prediction_fn,
                        score_fn,
                        seed,
                        bootstrap_replicates,
                    )
                )

    train_rows = [
        row for row in rows
        if row["split"] == "train" and row["label_broad"] in {"0", "1"}
    ]
    test_rows = [
        row for row in rows
        if row["split"] == "test" and row["label_broad"] in {"0", "1"}
    ]
    id_bounds = {
        "train_min": min((int(row["VariationID"]) for row in train_rows), default=None),
        "train_max": max((int(row["VariationID"]) for row in train_rows), default=None),
        "test_min": min((int(row["VariationID"]) for row in test_rows), default=None),
        "test_max": max((int(row["VariationID"]) for row in test_rows), default=None),
    }
    split_groups = []
    for split in ("train", "test"):
        for group in [*group_names, "total"]:
            members = [
                row
                for row in rows
                if row["split"] == split
                and row["label_broad"] in {"0", "1"}
                and (group == "total" or model_group(row["router_class"]) == group)
            ]
            pathogenic = sum(row["label_broad"] == "1" for row in members)
            benign = sum(row["label_broad"] == "0" for row in members)
            split_groups.append(
                {
                    "split": split,
                    "model_group": group,
                    "labelled_records": str(len(members)),
                    "pathogenic": str(pathogenic),
                    "benign": str(benign),
                }
            )

    direction_rows = [
        {
            "predictor": predictor.name,
            "input_columns": ",".join(predictor.sources),
            "direction": "lower_is_more_damaging" if predictor.direction == "lower"
            else "higher_is_more_damaging",
            "harmonisation": "train_only_empirical_midrank_0_1",
            "calibrated_column": f"cal_{predictor.name}",
            "ensemble_all": "included" if predictor.ensemble else "duplicate_method_channel",
            "ensemble_no_clinvar": (
                "excluded"
                if predictor.name in CLINVAR_DEPENDENT_PREDICTORS
                else "included"
                if predictor.ensemble
                else "duplicate_method_channel"
            ),
        }
        for predictor in PREDICTORS
    ]

    if not evaluate_test:
        return {
            "feature_rows": rows,
            "train_labelled": sum(
                row["split"] == "train" and row["label_broad"] in {"0", "1"}
                for row in rows
            ),
            "calibration_status": calibration_status,
            "weight_rows": weight_rows,
            "direction_rows": direction_rows,
            "group_names": group_names,
            "prior_only_groups": sorted(prior_only_groups),
            "prior_rates": prior_rates,
            "thresholds": {
                f"{baseline}:{group}": (
                    "NA" if value is None else "-inf" if value == -math.inf
                    else "inf" if value == math.inf else f"{value:.12g}"
                )
                for (baseline, group), value in thresholds.items()
            },
        }

    return {
        "feature_rows": rows,
        "metric_rows": metric_rows,
        "prediction_rows": prediction_rows,
        "calibration_status": calibration_status,
        "weight_rows": weight_rows,
        "split_groups": split_groups,
        "direction_rows": direction_rows,
        "group_names": group_names,
        "prior_only_groups": sorted(prior_only_groups),
        "prior_rates": prior_rates,
        "id_bounds": id_bounds,
        "train_labelled": len(train_rows),
        "test_labelled": len(test_rows),
        "seed": seed,
        "bootstrap_replicates": bootstrap_replicates,
        "thresholds": {
            f"{baseline}:{group}": (
                "NA" if value is None else "-inf" if value == -math.inf
                else "inf" if value == math.inf else f"{value:.12g}"
            )
            for (baseline, group), value in thresholds.items()
        },
    }
