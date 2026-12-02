from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import lightgbm
import sklearn

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.m5_model import (  # noqa: E402
    PREDICTORS,
    _auc,
    _bootstrap_intervals,
    _mcc,
    _stable_seed,
    fit_and_evaluate,
    model_group,
    raw_score,
)
from core.m6_model import (  # noqa: E402
    MODEL_CONFIGS,
    PARAM_GRID,
    fit_m6_models,
    predict_frozen_models,
)
from tools.m5.run import _write_report as _write_m5_report  # noqa: E402
from tools.m5.run import _write_tsv  # noqa: E402


SEED = 20250308
BOOTSTRAP_REPLICATES = 1000
METRIC_COLUMNS = (
    "model",
    "view",
    "test_labelled_records",
    "evaluated_records",
    "scored_records",
    "unscored_records",
    "coverage_pct",
    "accuracy",
    "accuracy_ci95",
    "mcc",
    "mcc_ci95",
    "auc",
    "auc_ci95",
)
METHOD_NAMES = {
    "class_only": "Class-only baseline",
    "cadd_phred": "CADD_phred baseline",
    "weighted_all": "Task 9 weighted all",
    "weighted_no_clinvar": "Task 9 weighted no ClinVar",
    "m6_with_router": "M6 (i) with router",
    "m6_without_router": "M6 (ii) without router",
    "m6_without_clinvar": "M6 (iii) without ClinVar predictors",
}
M6_PREDICTION_COLUMNS = (
    "model",
    "VariationID",
    "model_group",
    "probability",
    "prediction",
    "scored",
)
UPLIFT_MODELS = (
    "weighted_all",
    "weighted_no_clinvar",
    "m6_with_router",
    "m6_without_router",
    "m6_without_clinvar",
)


def _read_rows(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"Feature table has no header: {path}")
        return list(reader)


def _fmt(value: float | None) -> str:
    return "NA" if value is None or not math.isfinite(value) else f"{value:.4f}"


def _metric_values(records: list[dict[str, object]], seed: int) -> dict[str, str]:
    labels = [int(record["label"]) for record in records]
    scores = [record["score"] for record in records]
    predictions = [int(record["prediction"]) for record in records]
    intervals = _bootstrap_intervals(
        labels, scores, predictions, seed, BOOTSTRAP_REPLICATES
    )
    accuracy = (
        sum(label == prediction for label, prediction in zip(labels, predictions))
        / len(labels)
        if labels
        else None
    )
    mcc = _mcc(labels, predictions) if labels else None
    auc = _auc(labels, scores)
    return {
        "accuracy": _fmt(accuracy),
        "accuracy_ci95": intervals["accuracy"],
        "mcc": _fmt(mcc),
        "mcc_ci95": intervals["mcc"],
        "auc": _fmt(auc),
        "auc_ci95": intervals["auc"],
    }


def _overall_rows(
    predictions: dict[str, list[dict[str, object]]],
) -> list[dict[str, str]]:
    result = []
    test_count = len(predictions["class_only"])
    for model, records in predictions.items():
        for view in ("scored_only", "all_labelled"):
            selected = (
                [record for record in records if record["scored"]]
                if view == "scored_only"
                else records
            )
            metrics = _metric_values(
                selected, _stable_seed(SEED, f"m9:{model}:overall:{view}")
            )
            scored_count = sum(bool(record["scored"]) for record in records)
            result.append(
                {
                    "model": METHOD_NAMES[model],
                    "view": view,
                    "test_labelled_records": str(test_count),
                    "evaluated_records": str(len(selected)),
                    "scored_records": str(scored_count),
                    "unscored_records": str(test_count - scored_count),
                    "coverage_pct": f"{100 * scored_count / test_count:.4f}"
                    if test_count
                    else "NA",
                    **metrics,
                }
            )
    return result


def _group_rows(
    predictions: dict[str, list[dict[str, object]]],
    group_names: list[str],
    prior_only_groups: set[str],
) -> list[dict[str, str]]:
    result = []
    for group in group_names:
        group_records = [
            record
            for record in predictions["class_only"]
            if record["model_group"] == group
        ]
        pathogenic = sum(int(record["label"]) == 1 for record in group_records)
        benign = len(group_records) - pathogenic
        minority = min(pathogenic, benign)
        reason = (
            "prior-only; counts only"
            if group in prior_only_groups
            else "n too small"
            if minority < 20
            else ""
        )
        for model, records in predictions.items():
            selected_group = [
                record for record in records if record["model_group"] == group
            ]
            selected = [record for record in selected_group if record["scored"]]
            row = {
                "model": METHOD_NAMES[model],
                "model_group": group,
                "pathogenic": str(pathogenic),
                "benign": str(benign),
                "minority_label_records": str(minority),
                "scored_records": str(len(selected)),
                "unscored_records": str(len(selected_group) - len(selected)),
                "status": reason or "scored-only",
                "accuracy": "",
                "accuracy_ci95": "",
                "mcc": "",
                "mcc_ci95": "",
                "auc": "",
                "auc_ci95": "",
            }
            if not reason:
                row.update(
                    _metric_values(
                        selected,
                        _stable_seed(SEED, f"m9:{model}:{group}:scored_only"),
                    )
                )
            result.append(row)
    return result


def _paired_delta(
    candidate: list[dict[str, object]],
    baseline: list[dict[str, object]],
    view: str,
    seed: int,
) -> dict[str, str]:
    baseline_by_id = {str(record["VariationID"]): record for record in baseline}
    if view == "scored_only":
        selected = [record for record in candidate if record["scored"]]
    else:
        selected = candidate
    comparisons = [
        (record, baseline_by_id[str(record["VariationID"])])
        for record in selected
    ]
    labels = [int(candidate_record["label"]) for candidate_record, _ in comparisons]
    candidate_scores = [
        candidate_record["score"] for candidate_record, _ in comparisons
    ]
    baseline_scores = [baseline_record["score"] for _, baseline_record in comparisons]
    candidate_predictions = [
        int(candidate_record["prediction"]) for candidate_record, _ in comparisons
    ]
    baseline_predictions = [
        int(baseline_record["prediction"]) for _, baseline_record in comparisons
    ]
    point_mcc = (
        _mcc(labels, candidate_predictions) - _mcc(labels, baseline_predictions)
        if labels
        else None
    )
    candidate_auc = _auc(labels, candidate_scores)
    baseline_auc = _auc(labels, baseline_scores)
    point_auc = (
        candidate_auc - baseline_auc
        if candidate_auc is not None and baseline_auc is not None
        else None
    )
    class_indices = [
        [index for index, label in enumerate(labels) if label == target]
        for target in (0, 1)
    ]
    rng_seed = seed
    import numpy as np

    rng = np.random.default_rng(rng_seed)
    mcc_deltas = []
    auc_deltas = []
    for _ in range(BOOTSTRAP_REPLICATES):
        if all(class_indices):
            selected_indices = np.concatenate(
                [
                    rng.choice(indices, size=len(indices), replace=True)
                    for indices in class_indices
                ]
            ).tolist()
        elif labels:
            selected_indices = rng.choice(
                len(labels), size=len(labels), replace=True
            ).tolist()
        else:
            continue
        sample_labels = [labels[index] for index in selected_indices]
        mcc_deltas.append(
            _mcc(
                sample_labels,
                [candidate_predictions[index] for index in selected_indices],
            )
            - _mcc(
                sample_labels,
                [baseline_predictions[index] for index in selected_indices],
            )
        )
        auc_candidate = _auc(
            sample_labels,
            [candidate_scores[index] for index in selected_indices],
        )
        auc_baseline = _auc(
            sample_labels,
            [baseline_scores[index] for index in selected_indices],
        )
        if auc_candidate is not None and auc_baseline is not None:
            auc_deltas.append(auc_candidate - auc_baseline)

    def interval(values: list[float]) -> str:
        if not values:
            return "NA"
        values.sort()
        low = values[int(0.025 * (len(values) - 1))]
        high = values[int(0.975 * (len(values) - 1))]
        return (
            f"[{low:.4f}, {high:.4f}]"
            if low < 0 or high < 0
            else f"{low:.4f}-{high:.4f}"
        )

    return {
        "delta_mcc": _fmt(point_mcc),
        "delta_mcc_ci95": interval(mcc_deltas),
        "delta_auc": _fmt(point_auc),
        "delta_auc_ci95": interval(auc_deltas),
    }


def _uplift_rows(
    predictions: dict[str, list[dict[str, object]]],
) -> list[dict[str, str]]:
    baseline = predictions["class_only"]
    result = []
    for model in UPLIFT_MODELS:
        for view in ("scored_only", "all_labelled"):
            result.append(
                {
                    "model": METHOD_NAMES[model],
                    "view": view,
                    **_paired_delta(
                        predictions[model],
                        baseline,
                        view,
                        _stable_seed(SEED, f"m9:delta:{model}:{view}"),
                    ),
                }
            )
    return result


def _cadd_debug(
    rows: list[dict[str, str]], prior_only_groups: set[str]
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    cadd = next(item for item in PREDICTORS if item.name == "cadd")
    test = [
        row
        for row in rows
        if row["split"] == "test" and row["label_broad"] in {"0", "1"}
    ]
    scored = [(row, raw_score(row, cadd)) for row in test]
    scored = [(row, score) for row, score in scored if score is not None]
    all_labels = [int(row["label_broad"]) for row in test]
    all_scores = [
        raw_score(row, cadd)
        for row in test
    ]
    score_rows = []
    for view, selected_labels, selected_scores in (
        (
            "scored_only",
            [int(row["label_broad"]) for row, _score in scored],
            [score for _row, score in scored],
        ),
        ("all_labelled", all_labels, all_scores),
    ):
        auc = _auc(selected_labels, selected_scores)
        intervals = _bootstrap_intervals(
            selected_labels,
            selected_scores,
            [0] * len(selected_labels),
            _stable_seed(SEED, f"m9:cadd_debug:total:{view}"),
            BOOTSTRAP_REPLICATES,
        )
        score_rows.append(
            {
                "view": view,
                "test_labelled_records": str(len(test)),
                "scored_records": str(len(scored)),
                "unscored_records": str(len(test) - len(scored)),
                "auc": _fmt(auc),
                "auc_ci95": intervals["auc"],
            }
        )

    group_names = list(dict.fromkeys(model_group(row["router_class"]) for row in test))
    group_rows = []
    for group in group_names:
        group_test = [row for row in test if model_group(row["router_class"]) == group]
        group_scored = [
            (row, raw_score(row, cadd))
            for row in group_test
            if raw_score(row, cadd) is not None
        ]
        pathogenic = sum(row["label_broad"] == "1" for row in group_test)
        benign = len(group_test) - pathogenic
        minority = min(pathogenic, benign)
        status = (
            "prior-only; counts only"
            if group in prior_only_groups
            else "n too small"
            if minority < 20
            else "scored-only"
        )
        auc_text = ""
        ci_text = ""
        if status == "scored-only":
            group_labels = [int(row["label_broad"]) for row, _score in group_scored]
            group_scores = [score for _row, score in group_scored]
            auc_text = _fmt(_auc(group_labels, group_scores))
            ci_text = _bootstrap_intervals(
                group_labels,
                group_scores,
                [0] * len(group_labels),
                _stable_seed(SEED, f"m9:cadd_debug:{group}:scored_only"),
                BOOTSTRAP_REPLICATES,
            )["auc"]
        group_rows.append(
            {
                "model_group": group,
                "pathogenic": str(pathogenic),
                "benign": str(benign),
                "scored_records": str(len(group_scored)),
                "unscored_records": str(len(group_test) - len(group_scored)),
                "status": status,
                "auc": auc_text,
                "auc_ci95": ci_text,
            }
        )
    return score_rows, group_rows


def _report(
    path: Path,
    m5_result: dict[str, object],
    m6_result: dict[str, object],
    predictions: dict[str, list[dict[str, object]]],
    overall_rows: list[dict[str, str]],
    group_rows: list[dict[str, str]],
    uplift_rows: list[dict[str, str]],
    cadd_rows: list[dict[str, str]],
    cadd_group_rows: list[dict[str, str]],
) -> None:
    test_rows = m6_result["test_rows"]
    labels = [int(row["label_broad"]) for row in test_rows]
    class_predictions = [
        int(record["prediction"]) for record in predictions["class_only"]
    ]
    tp = sum(label == 1 and prediction == 1 for label, prediction in zip(labels, class_predictions))
    fp = sum(label == 0 and prediction == 1 for label, prediction in zip(labels, class_predictions))
    fn = sum(label == 1 and prediction == 0 for label, prediction in zip(labels, class_predictions))
    tn = sum(label == 0 and prediction == 0 for label, prediction in zip(labels, class_predictions))
    class_ci = _bootstrap_intervals(
        labels,
        [record["score"] for record in predictions["class_only"]],
        class_predictions,
        _stable_seed(SEED, "m9:class_only:confusion"),
        BOOTSTRAP_REPLICATES,
    )
    model_rows = []
    importance_tables = []
    for name, _include_router, _predictors in MODEL_CONFIGS:
        model = m6_result["models"][name]
        params = ", ".join(
            f"{key}={value}" for key, value in sorted(model["params"].items())
        )
        model_rows.append(
            {
                "model": METHOD_NAMES[name],
                "selected_parameters": params,
                "train_cv_auc": f"{model['cv_auc']:.6f}",
                "oof_train_auc": f"{model['oof_auc']:.6f}",
                "oof_train_mcc": model["oof_threshold_mcc"],
                "train_threshold": (
                    "NA"
                    if model["threshold"] is None
                    else f"{float(model['threshold']):.12g}"
                ),
                "model_file": str(Path(model["artifact_path"]).relative_to(REPO_ROOT)),
            }
        )
        sorted_importance = sorted(
            model["importance_rows"],
            key=lambda row: float(row["gain"]),
            reverse=True,
        )
        importance_tables.append(
            f"### {METHOD_NAMES[name]}\n\n"
            + "\n".join(
                [
                    "| Feature | Gain |",
                    "| --- | ---: |",
                    *[
                        f"| {row['feature']} | {row['gain']} |"
                        for row in sorted_importance
                    ],
                ]
            )
        )

    split_groups = m5_result["split_groups"]
    group_counts = [
        row
        for row in split_groups
        if row["split"] == "train"
    ]
    group_table = [
        "| Model group | Train labelled | Train pathogenic | Train benign | Prior-only |",
        "| --- | ---: | ---: | ---: | --- |",
    ]
    prior_only = set(m6_result["prior_only_groups"])
    for row in group_counts:
        if row["model_group"] == "total":
            continue
        group_table.append(
            f"| {row['model_group']} | {row['labelled_records']} | {row['pathogenic']} | "
            f"{row['benign']} | {'yes' if row['model_group'] in prior_only else 'no'} |"
        )

    parameter_grid = "; ".join(
        f"{key}={values}" for key, values in PARAM_GRID.items()
    )
    lines = [
        "# Task 10: Evaluation definition and M6 LightGBM fusion",
        "",
        "## Split and prior-only groups",
        "",
        f"- Seed: {SEED}",
        f"- Test labelled records: {len(test_rows)}",
        f"- Bootstrap: {BOOTSTRAP_REPLICATES} stratified resamples; 95% percentile intervals.",
        "- All score calibration, M5 thresholds/weights, LightGBM CV, OOF calibration, and M6 thresholds "
        "use TRAIN only. All three M6 models and Task 9 baselines were fitted before held-out evaluation.",
        "- A modeling group with fewer than 30 TRAIN pathogenic records is prior-only: use its TRAIN "
        "pathogenic rate; do not fit predictor calibrators, ensemble weights, or thresholds for that group.",
        "",
        *group_table,
        "",
        "## CADD_phred AUC diagnostic",
        "",
        f"- Direction: {next(item.direction for item in PREDICTORS if item.name == 'cadd')} "
        "(higher = pathogenic).",
        "- In the all-labelled AUC, an unscored record contributes 0.5 to each positive-negative pair "
        "involving it; it is not assigned an artificial low score. Scored records tied with each other "
        "also contribute 0.5, matching standard ROC AUC tie handling. The all-labelled prediction view "
        "still reports those records as not covered; missing score-based binary predictions are benign.",
        "- The diagnostic uses raw CADD_phred (CADD output, falling back to dbNSFP CADD_phred), pooled "
        "across groups for the overall estimate. Per-group estimates are shown only when the group is "
        "not prior-only and has at least 20 minority-label test records.",
        "",
        "| View | Test labelled | Scored | Unscored | AUC | 95% CI |",
        "| --- | ---: | ---: | ---: | ---: | --- |",
        *[
            f"| {row['view']} | {row['test_labelled_records']} | {row['scored_records']} | "
            f"{row['unscored_records']} | {row['auc']} | {row['auc_ci95']} |"
            for row in cadd_rows
        ],
        "",
        "### CADD_phred scored-only AUC by modeling group",
        "",
        "| Model group | Pathogenic | Benign | Scored | Unscored | Status | AUC | 95% CI |",
        "| --- | ---: | ---: | ---: | ---: | --- | ---: | --- |",
        *[
            f"| {row['model_group']} | {row['pathogenic']} | {row['benign']} | "
            f"{row['scored_records']} | {row['unscored_records']} | {row['status']} | "
            f"{row['auc']} | {row['auc_ci95']} |"
            for row in cadd_group_rows
        ],
        "",
        "The earlier all-labelled AUC of 0.4765 was caused by assigning every unscored CADD record "
        "the score -1, below every observed score. It was not caused by reversed direction, score ties, "
        "or pooling groups. The corrected all-labelled estimate treats missing-vs-scored pairs as "
        "uninformative, rather than as confidently benign.",
        "",
        "## Class-only baseline confusion matrix",
        "",
        "Predictions use each model group's TRAIN pathogenic rate, with a binary cutoff strictly above 0.5 "
        "(ties are benign). Counts below use every labelled test record.",
        "",
        "| TP | FP | FN | TN | MCC | MCC 95% CI |",
        "| ---: | ---: | ---: | ---: | ---: | --- |",
        f"| {tp} | {fp} | {fn} | {tn} | "
        f"{_fmt(_mcc(labels, class_predictions))} | {class_ci['mcc']} |",
        "",
        "## M6 training and versions",
        "",
        f"- lightgbm: {lightgbm.__version__}",
        f"- scikit-learn: {sklearn.__version__}",
        f"- Fixed parameter grid: {parameter_grid}",
        "- Five-fold shuffled stratified CV uses TRAIN only, ROC AUC for parameter selection, "
        "class_weight=balanced, and deterministic single-thread LightGBM. Final probability calibration "
        "and MCC threshold selection use the same TRAIN out-of-fold predictions.",
        "- Features are the calibrated score columns plus one missing-score flag per predictor; absent "
        "scores remain NaN. Router group is categorical in M6 (i) and (iii).",
        "- M6 (i) includes router group as a categorical feature; M6 (ii) omits that feature; "
        "M6 (iii) includes router group and omits ClinPred and AlphaMissense.",
        "- ClinPred documentation states it used ClinVar labels for training "
        "([ClinPred, PubMed 30220433](https://pubmed.ncbi.nlm.nih.gov/30220433/)). "
        "AlphaMissense documentation states released scores were calibrated against a ClinVar "
        "validation set ([AlphaMissense, Science](https://www.science.org/doi/10.1126/science.adg7492)).",
        "",
        "| Model | Selected parameters | Train CV AUC | OOF train AUC | OOF train MCC | OOF threshold | Saved model |",
        "| --- | --- | ---: | ---: | ---: | ---: | --- |",
        *[
            f"| {row['model']} | {row['selected_parameters']} | {row['train_cv_auc']} | "
            f"{row['oof_train_auc']} | {row['oof_train_mcc']} | {row['train_threshold']} | "
            f"`{row['model_file']}` |"
            for row in model_rows
        ],
        "",
        "## Overall held-out test metrics",
        "",
        "The class-only baseline is listed beside every model. `scored_only` uses that model's covered "
        "records; `all_labelled` includes every labelled test record and reports predictor coverage "
        "separately. Every metric includes a 95% bootstrap CI.",
        "",
        "| Model | View | Test labelled | Evaluated | Scored | Unscored | Coverage % | Accuracy | Accuracy 95% CI | MCC | MCC 95% CI | AUC | AUC 95% CI |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | ---: | --- |",
        *[
            "| " + " | ".join(row[column] for column in METRIC_COLUMNS) + " |"
            for row in overall_rows
        ],
        "",
        "## Within-group scored-only test metrics",
        "",
        "Groups with fewer than 20 minority-label test records are labelled `n too small`; their counts "
        "are shown without AUC or MCC. Prior-only groups are counts-only regardless of test counts.",
        "",
        "| Model | Model group | Pathogenic | Benign | Minority-label records | Scored | Unscored | Status | Accuracy | Accuracy 95% CI | MCC | MCC 95% CI | AUC | AUC 95% CI |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | ---: | --- | ---: | --- |",
        *[
            "| "
            + " | ".join(
                row[column]
                for column in (
                    "model",
                    "model_group",
                    "pathogenic",
                    "benign",
                    "minority_label_records",
                    "scored_records",
                    "unscored_records",
                    "status",
                    "accuracy",
                    "accuracy_ci95",
                    "mcc",
                    "mcc_ci95",
                    "auc",
                    "auc_ci95",
                )
            )
            + " |"
            for row in group_rows
        ],
        "",
        "## Uplift over class-only baseline",
        "",
        "Deltas are paired on the same test records, with a stratified bootstrap CI. Scored-only deltas "
        "use each candidate model's covered subset; all-labelled deltas use all labels.",
        "",
        "| Model | View | Delta MCC | Delta MCC 95% CI | Delta AUC | Delta AUC 95% CI |",
        "| --- | --- | ---: | --- | ---: | --- |",
        *[
            f"| {row['model']} | {row['view']} | {row['delta_mcc']} | "
            f"{row['delta_mcc_ci95']} | {row['delta_auc']} | {row['delta_auc_ci95']} |"
            for row in uplift_rows
        ],
        "",
        "## Test-set predictor coverage",
        "",
        "| Model | Scored records | Unscored records | Coverage % |",
        "| --- | ---: | ---: | ---: |",
        *[
            f"| {row['model']} | {row['scored_records']} | {row['unscored_records']} | "
            f"{row['coverage_pct']} |"
            for row in overall_rows
            if row["view"] == "all_labelled"
        ],
        "",
        "## M6 feature importance (LightGBM gain)",
        "",
        *importance_tables,
        "",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def run(inputs, out_dir, params):
    feature_rows = _read_rows(inputs["m5_features"])
    model_dir = REPO_ROOT / "models"
    cached_metrics_path = REPO_ROOT / "reports" / "phase3_m9_metrics.md"
    if params["global_cfg"].get("external_validation", False):
        reference_path = (
            REPO_ROOT
            / params["global_cfg"].get("output_dir", "data/outputs")
            / "features"
            / "22"
            / "features.tsv"
        )
        if not reference_path.is_file():
            raise FileNotFoundError(f"Frozen chr22 features not found: {reference_path}")
        predictions = predict_frozen_models(
            feature_rows,
            _read_rows(reference_path),
            model_dir=model_dir,
            seed=SEED,
        )
        prediction_path = Path(out_dir) / "m6_predictions.tsv"
        _write_tsv(prediction_path, M6_PREDICTION_COLUMNS, predictions)
        metrics_path = Path(out_dir) / "m6_metrics.tsv"
        _write_tsv(metrics_path, METRIC_COLUMNS, [])
        print("reused frozen chr22 M6 artifacts; no chr21 labels were read")
        return {
            "m6_metrics": str(metrics_path),
            "m6_predictions": str(prediction_path),
        }
    model_paths = [model_dir / f"{name}.joblib" for name, _, _ in MODEL_CONFIGS]
    reuse_existing = all(path.is_file() for path in model_paths) and cached_metrics_path.is_file()
    if reuse_existing:
        print("Reusing existing M6 model artifacts; training skipped.")
    else:
        print("Complete M6 model cache not found; fitting models on TRAIN.")
    m6_result = fit_m6_models(
        feature_rows,
        model_dir=model_dir,
        seed=SEED,
        reuse_existing=reuse_existing,
        cached_metrics_path=cached_metrics_path if reuse_existing else None,
    )

    router_class_order = list(
        dict.fromkeys(
            model_group(row["router_class"])
            for row in feature_rows
            if row["router_class"]
        )
    )
    m5_result = fit_and_evaluate(
        feature_rows,
        router_class_order=router_class_order,
        seed=SEED,
        bootstrap_replicates=BOOTSTRAP_REPLICATES,
    )
    _write_m5_report(REPO_ROOT / "reports" / "phase3_m5_baselines.md", m5_result)

    predictions: dict[str, list[dict[str, object]]] = {}
    for baseline in (
        "class_only",
        "cadd_phred",
        "weighted_all",
        "weighted_no_clinvar",
    ):
        predictions[baseline] = [
            {
                "VariationID": row["VariationID"],
                "label": row["label"],
                "model_group": row["model_group"],
                "score": row["score"],
                "prediction": row["prediction"],
                "scored": row["scored"],
            }
            for row in m5_result["prediction_rows"]
            if row["baseline"] == baseline
        ]
    for name, rows in m6_result["predictions"].items():
        predictions[name] = [
            {
                "VariationID": row["VariationID"],
                "label": row["label"],
                "model_group": row["model_group"],
                "score": row["probability"],
                "prediction": row["prediction"],
                "scored": row["scored"],
            }
            for row in rows
        ]

    group_names = list(
        dict.fromkeys(model_group(row["router_class"]) for row in feature_rows if row["router_class"])
    )
    prior_only_groups = set(m6_result["prior_only_groups"])
    overall_rows = _overall_rows(predictions)
    group_rows = _group_rows(predictions, group_names, prior_only_groups)
    uplift_rows = _uplift_rows(predictions)
    cadd_rows, cadd_group_rows = _cadd_debug(feature_rows, prior_only_groups)

    report_path = REPO_ROOT / "reports" / "phase3_m9_metrics.md"
    _report(
        report_path,
        m5_result,
        m6_result,
        predictions,
        overall_rows,
        group_rows,
        uplift_rows,
        cadd_rows,
        cadd_group_rows,
    )
    metrics_path = Path(out_dir) / "m6_metrics.tsv"
    _write_tsv(metrics_path, METRIC_COLUMNS, overall_rows)
    prediction_rows = [
        {
            "model": name,
            "VariationID": row["VariationID"],
            "model_group": row["model_group"],
            "probability": f"{row['probability']:.12g}",
            "prediction": str(row["prediction"]),
            "scored": str(row["scored"]).lower(),
        }
        for name, rows in m6_result["predictions"].items()
        for row in rows
    ]
    prediction_path = Path(out_dir) / "m6_predictions.tsv"
    _write_tsv(prediction_path, M6_PREDICTION_COLUMNS, prediction_rows)
    action = "reused and evaluated" if reuse_existing else "trained"
    print(
        f"{action} 3 M6 variants with seed {SEED}; "
        f"train rows={m6_result['train_labelled']}"
    )
    artifact_action = "reused existing" if reuse_existing else "saved"
    print(f"{artifact_action} M6 models under {model_dir}")
    print(f"wrote {report_path} and {metrics_path}")
    return {
        "m6_metrics": str(metrics_path),
        "m6_predictions": str(prediction_path),
    }
