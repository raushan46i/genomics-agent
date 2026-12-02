from __future__ import annotations

import csv
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.m5_model import apply_frozen_calibration, fit_and_evaluate  # noqa: E402
from core.router_logic import load_table  # noqa: E402
from scripts.build_features import FEATURE_COLUMNS, _read_tsv, build_feature_rows  # noqa: E402


METRIC_COLUMNS = (
    "baseline",
    "model_group",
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
DIRECTION_COLUMNS = (
    "predictor",
    "input_columns",
    "direction",
    "harmonisation",
    "calibrated_column",
    "ensemble_all",
    "ensemble_no_clinvar",
)
STATUS_COLUMNS = (
    "model_group",
    "predictor",
    "labelled_train_scored",
    "status",
)
WEIGHT_COLUMNS = (
    "ensemble",
    "model_group",
    "predictor",
    "labelled_train_scored",
    "train_auc",
    "weight",
)
SPLIT_GROUP_COLUMNS = (
    "split",
    "model_group",
    "labelled_records",
    "pathogenic",
    "benign",
)


def _write_tsv(
    path: Path,
    columns: tuple[str, ...],
    rows: list[dict[str, str]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def _markdown_table(columns: tuple[str, ...], rows: list[dict[str, str]]) -> list[str]:
    result = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join("---" for _ in columns) + " |",
    ]
    for row in rows:
        result.append("| " + " | ".join(row.get(column, "") for column in columns) + " |")
    return result


def _write_report(path: Path, result: dict[str, object]) -> None:
    bounds = result["id_bounds"]
    thresholds = [
        {
            "baseline": key.split(":", 1)[0],
            "model_group": key.split(":", 1)[1],
            "threshold": value,
        }
        for key, value in result["thresholds"].items()
    ]
    thresholds.sort(key=lambda row: (row["baseline"], row["model_group"]))
    lines = [
        "# M5 calibration and baseline evaluation",
        "",
        "## Split and model groups",
        "",
        f"- Train labelled records: {result['train_labelled']}",
        f"- Test labelled records: {result['test_labelled']}",
        f"- Train VariationID range: {bounds['train_min']}-{bounds['train_max']}",
        f"- Test VariationID range: {bounds['test_min']}-{bounds['test_max']}",
        f"- Boundary midpoint: {(bounds['train_max'] + bounds['test_min']) / 2:,.1f} "
        f"(between train max {bounds['train_max']} and test min {bounds['test_min']})",
        "- Train contains the oldest 70% of broad-labelled, scorable IDs; test contains the newest 30%.",
        "- For modelling only, structural, inframe_indel, intergenic, and unclassified are merged into `other`.",
        f"- Prior-only groups (<30 train pathogenic records): {', '.join(result['prior_only_groups']) or 'none'}.",
        "",
        *_markdown_table(SPLIT_GROUP_COLUMNS, result["split_groups"]),
        "",
        "## Train-only score harmonisation and calibration",
        "",
        "Each score is converted to an empirical midrank on [0, 1] using training-split score values only. "
        "SIFT is negated before ranking because lower values indicate greater deleteriousness. "
        "An isotonic model is fitted per predictor and model group on broad-labelled training records with "
        "that score; prior-only groups skip calibration, and other groups with fewer than 100 scored records "
        "receive blank calibrated values.",
        "",
        "Every numeric CADD field is harmonised and calibrated. The ensemble uses one canonical CADD "
        "channel, CADD_phred (standalone CADD, falling back to dbNSFP CADD_phred); the separate CADD raw "
        "and dbNSFP CADD raw/phred calibrated columns are not added as duplicate ensemble weights.",
        "",
        "Calibration status (`skipped_lt100` means no model was fitted):",
        "",
        *_markdown_table(STATUS_COLUMNS, result["calibration_status"]),
        "",
        "Train-derived ensemble weights use `max(train AUC - 0.5, 0)` per predictor and group. "
        "If all available weights are zero, available predictors receive equal weights. "
        "CADD and ensemble decision thresholds are selected per model group on training data to maximise MCC; "
        "MCC ties select the largest threshold (the more benign decision). Prior-only groups use their train "
        "pathogenic rate and have no predictor weights or fitted thresholds.",
        "",
        "### Train-derived thresholds",
        "",
        *_markdown_table(("baseline", "model_group", "threshold"), thresholds),
        "",
        "### Train-derived predictor weights",
        "",
        *_markdown_table(WEIGHT_COLUMNS, result["weight_rows"]),
        "",
        "The feature table contains each fitted calibrated score in its `cal_*` column. "
        "For all-labelled evaluation, missing score-based predictions are assigned benign (0), while each "
        "positive-negative pair involving an unscored AUC value contributes 0.5 (no ranking information). "
        "Scored score ties also receive 0.5 as in standard ROC AUC. Scored-only metrics use the covered subset. "
        "Class-only probabilities are the group train pathogenic rates, thresholded at 0.5 (ties benign); "
        "coverage is the share with at least one usable predictor score.",
        "",
        "## ClinVar-dependent predictor exclusion",
        "",
        "The no-ClinVar ensemble excludes ClinPred because its paper states ClinVar was used as training data "
        "([ClinPred, PubMed 30220433](https://pubmed.ncbi.nlm.nih.gov/30220433/)). It also excludes "
        "AlphaMissense conservatively: the model paper says released scores were calibrated using a ClinVar "
        "validation set; this is calibration leakage rather than direct model training "
        "([AlphaMissense, Science](https://www.science.org/doi/10.1126/science.adg7492)). "
        "The full ensemble includes both.",
        "",
        "## Test-set baselines",
        "",
        f"Test metrics were evaluated once after all train-only fitting. Confidence intervals are 95% "
        f"percentile intervals from {result['bootstrap_replicates']} deterministic stratified bootstrap "
        f"resamples (seed {result['seed']}). Coverage is `scored_records / test_labelled_records`; "
        "the scored-only view calculates metrics only on covered records, while all-labelled includes every "
        "test label and treats missing score-based predictions as benign.",
        "",
        *_markdown_table(METRIC_COLUMNS, result["metric_rows"]),
        "",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def _path_from_config(value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else REPO_ROOT / path


def run(inputs, out_dir, params):
    global_cfg = params["global_cfg"]
    external = global_cfg.get("external_validation", False)
    labels_path = None if external else _path_from_config(global_cfg["labels"])
    rows, _stats = build_feature_rows(
        vcf_path=inputs["normalised_vcf"],
        router_path=inputs["routed_tsv"],
        dbnsfp_path=inputs["dbnsfp_scores"],
        cadd_path=inputs["cadd_table"],
        alphamissense_path=inputs["alphamissense_table"],
        dbscsnv_path=inputs["dbscsnv_table"],
        labels_path=labels_path,
    )
    if external:
        reference_path = (
            _path_from_config(global_cfg["output_dir"])
            / "features"
            / "22"
            / "features.tsv"
        )
        if not reference_path.is_file():
            raise FileNotFoundError(
                f"Frozen chr22 M5 feature table not found: {reference_path}"
            )
        apply_frozen_calibration(rows, list(_read_tsv(reference_path)))
        output_dir = Path(out_dir)
        feature_output = output_dir / "calibrated_features.tsv"
        _write_tsv(feature_output, FEATURE_COLUMNS, rows)
        canonical_features = (
            _path_from_config(global_cfg.get("output_dir", "data/outputs"))
            / "features"
            / str(params["chrom"])
            / "features.tsv"
        )
        _write_tsv(canonical_features, FEATURE_COLUMNS, rows)
        print(f"applied cached chr22 M5 transforms to {len(rows)} external rows")
        return {"m5_features": str(feature_output)}
    routing_path = _path_from_config(global_cfg.get("routing_table", "config/routing.yaml"))
    classes, fallback = load_table(routing_path)
    class_order = [item["name"] for item in classes] + [fallback]
    result = fit_and_evaluate(
        rows, router_class_order=class_order, evaluate_test=False
    )

    output_dir = Path(out_dir)
    feature_output = output_dir / "calibrated_features.tsv"
    _write_tsv(feature_output, FEATURE_COLUMNS, result["feature_rows"])

    configured_output = _path_from_config(
        global_cfg.get("output_dir", "data/outputs")
    )
    canonical_features = configured_output / "features" / str(params["chrom"]) / "features.tsv"
    _write_tsv(canonical_features, FEATURE_COLUMNS, result["feature_rows"])

    reports_dir = REPO_ROOT / "reports"
    _write_tsv(
        reports_dir / "m5_directions.tsv",
        DIRECTION_COLUMNS,
        result["direction_rows"],
    )

    print(f"fitted M5 train-only transforms for {result['train_labelled']} labelled records")
    print(f"wrote calibrated feature table: {canonical_features}")
    print(f"wrote directions: {reports_dir / 'm5_directions.tsv'}")
    return {"m5_features": str(feature_output)}
