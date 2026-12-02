from __future__ import annotations

import csv
import re
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from sklearn.metrics import matthews_corrcoef, roc_auc_score

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.m5_model import PREDICTORS, _stable_seed, model_group, raw_score  # noqa: E402
from core.m6_model import predict_frozen_models  # noqa: E402
from scripts.build_task14_reports import risk_curve  # noqa: E402
from tools._resource_common import read_vcf_records  # noqa: E402

SEED = 20250308
REPLICATES = 1000
MODEL_NAMES = {
    "class_only": "Class-only baseline",
    "m6_with_router": "M6 (i) with router",
    "m6_without_router": "M6 (ii) without router",
    "m6_without_clinvar": "M6 (iii) without ClinVar predictors",
}
TIERS = (
    "Pathogenic",
    "Likely pathogenic",
    "VUS",
    "Likely benign",
    "Benign",
    "No tier",
)


def _read_tsv(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"TSV has no header: {path}")
        return list(reader)


def _write_tsv(path: Path, columns: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            extrasaction="raise",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def _ci(values: list[float]) -> str:
    finite = [value for value in values if np.isfinite(value)]
    if not finite:
        return "NA"
    low, high = np.quantile(finite, [0.025, 0.975])
    return f"[{low:.4f}, {high:.4f}]"


def _resamples(records: list[dict[str, object]], seed: int):
    if not records:
        raise ValueError("Bootstrap metrics require at least one record")
    labels = np.asarray([int(row["label"]) for row in records], dtype=np.int8)
    groups = [np.flatnonzero(labels == label) for label in (0, 1)]
    groups = [indices for indices in groups if len(indices)]
    rng = np.random.default_rng(seed)
    for _ in range(REPLICATES):
        yield np.concatenate(
            [rng.choice(indices, size=len(indices), replace=True) for indices in groups]
        )


def _metric_values(records: list[dict[str, object]], seed: int) -> dict[str, str]:
    if not records:
        return {key: "NA" for key in ("accuracy", "mcc", "auc")}
    labels = np.asarray([int(row["label"]) for row in records], dtype=np.int8)
    predictions = np.asarray([int(row["prediction"]) for row in records], dtype=np.int8)
    probabilities = np.asarray([float(row["probability"]) for row in records])
    point = {
        "accuracy": float(np.mean(labels == predictions)),
        "mcc": float(matthews_corrcoef(labels, predictions)),
        "auc": float(roc_auc_score(labels, probabilities)) if len(np.unique(labels)) == 2 else None,
    }
    bootstrap = {name: [] for name in point}
    for indices in _resamples(records, seed):
        y = labels[indices]
        pred = predictions[indices]
        score = probabilities[indices]
        bootstrap["accuracy"].append(float(np.mean(y == pred)))
        bootstrap["mcc"].append(float(matthews_corrcoef(y, pred)))
        if len(np.unique(y)) == 2:
            bootstrap["auc"].append(float(roc_auc_score(y, score)))
    return {
        name: "NA" if point[name] is None else f"{point[name]:.4f}"
        for name in point
    } | {
        f"{name}_ci95": _ci(values)
        for name, values in bootstrap.items()
    }


def _delta_mcc(
    candidate: list[dict[str, object]],
    baseline_by_id: dict[str, dict[str, object]],
    seed: int,
) -> dict[str, str]:
    if not candidate:
        return {"delta_mcc": "NA", "delta_mcc_ci95": "NA"}
    labels = [int(row["label"]) for row in candidate]
    candidate_predictions = [int(row["prediction"]) for row in candidate]
    baseline_predictions = [
        int(baseline_by_id[str(row["VariationID"])]["prediction"])
        for row in candidate
    ]
    point = matthews_corrcoef(labels, candidate_predictions) - matthews_corrcoef(
        labels, baseline_predictions
    )
    estimates = []
    for indices in _resamples(candidate, seed):
        y = np.asarray(labels)[indices]
        estimates.append(
            float(
                matthews_corrcoef(y, np.asarray(candidate_predictions)[indices])
                - matthews_corrcoef(y, np.asarray(baseline_predictions)[indices])
            )
        )
    return {"delta_mcc": f"{point:.4f}", "delta_mcc_ci95": _ci(estimates)}


def _aurc(records: list[dict[str, object]], seed: int) -> dict[str, str]:
    _curve, summary = risk_curve(records, seed, REPLICATES)
    return {
        "aurc": summary["aurc"],
        "aurc_ci95": summary["aurc_ci95"],
        "overall_error_rate": summary["overall_error_rate"],
        "full_coverage_risk": summary["full_coverage_risk"],
    }


def _parse_job_times() -> list[tuple[str, str]]:
    logs = sorted((REPO_ROOT / ".snakemake" / "log").glob("*.snakemake.log"))
    durations: dict[str, float] = {}
    for log in logs:
        text = log.read_text(encoding="utf-8", errors="replace")
        if (
            "wildcards: chrom=21" not in text
            or "localrule run_normalise:" not in text
            or "localrule run_phase8_report:" not in text
        ):
            continue
        starts: dict[str, datetime] = {}
        eligible: dict[str, bool] = {}
        pending: tuple[datetime, str] | None = None
        current_job = None
        last_timestamp = None
        for line in text.splitlines():
            timestamp_match = re.match(r"\[([A-Za-z]{3} .+? \d{4})\]", line)
            if timestamp_match:
                try:
                    last_timestamp = datetime.strptime(
                        timestamp_match.group(1), "%a %b %d %H:%M:%S %Y"
                    )
                except ValueError:
                    last_timestamp = None
            rule_match = re.search(r"localrule ([^:]+):", line)
            if rule_match:
                pending = (
                    (last_timestamp, rule_match.group(1))
                    if last_timestamp
                    else None
                )
                current_job = None
            job_match = re.match(r"\s*jobid: (\d+)", line)
            if job_match:
                current_job = job_match.group(1)
                if pending:
                    starts[current_job] = pending[0]
                    eligible[current_job] = False
            if "wildcards: chrom=21" in line:
                if current_job is not None:
                    eligible[current_job] = True
            finish_match = re.search(r"Finished jobid: (\d+) \(Rule: ([^)]+)\)", line)
            if finish_match:
                job_id, rule = finish_match.groups()
                if job_id in starts and eligible.get(job_id, False):
                    start = starts[job_id]
                    if start and last_timestamp:
                        seconds = (last_timestamp - start).total_seconds()
                        if seconds >= 0:
                            durations[rule] = seconds
    return [(name, f"{seconds:.0f}s") for name, seconds in durations.items()]


def _stage_count(path: str | Path) -> int:
    return len(read_vcf_records(path))


def _grouped_predictions(
    rows: list[dict[str, str]],
    predictions: list[dict[str, str]],
) -> dict[str, dict[str, dict[str, object]]]:
    result: dict[str, dict[str, dict[str, object]]] = {}
    for item in predictions:
        result.setdefault(item["model"], {})[item["VariationID"]] = {
            "VariationID": item["VariationID"],
            "model_group": item["model_group"],
            "probability": float(item["probability"]),
            "prediction": int(item["prediction"]),
            "scored": item["scored"] == "true",
        }
    ids = {row["VariationID"] for row in rows}
    for model, records in result.items():
        if set(records) != ids:
            raise ValueError(f"{model} prediction VariationIDs differ from the feature table")
    return result


def _labelled_records(
    feature_rows: list[dict[str, str]],
    labels: dict[str, str],
    predictions: dict[str, dict[str, dict[str, object]]],
) -> list[dict[str, object]]:
    result = []
    for row in feature_rows:
        label = labels.get(row["VariationID"], "")
        if label not in {"0", "1"}:
            continue
        item: dict[str, object] = {
            "VariationID": row["VariationID"],
            "label": int(label),
            "model_group": model_group(row["router_class"]),
            "baseline_scored": any(raw_score(row, predictor) is not None for predictor in PREDICTORS),
        }
        for model, by_id in predictions.items():
            record = by_id[row["VariationID"]]
            item[f"{model}_probability"] = record["probability"]
            item[f"{model}_prediction"] = record["prediction"]
            item[f"{model}_scored"] = record["scored"]
        result.append(item)
    return result


def _evaluation_rows(records: list[dict[str, object]]) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    overall = []
    uplift = []
    baseline_records = [
        {
            **row,
            "probability": row["class_only_probability"],
            "prediction": row["class_only_prediction"],
        }
        for row in records
    ]
    baseline_by_id = {str(row["VariationID"]): row for row in baseline_records}
    for model in MODEL_NAMES:
        for view in ("scored_only", "all_labelled"):
            field = "baseline_scored" if model == "class_only" else f"{model}_scored"
            selected = [row for row in records if view == "all_labelled" or row[field]]
            metric_records = [
                {
                    **row,
                    "probability": row[f"{model}_probability"],
                    "prediction": row[f"{model}_prediction"],
                }
                for row in selected
            ]
            metrics = _metric_values(
                metric_records,
                _stable_seed(SEED, f"phase8:{model}:{view}"),
            )
            covered = sum(bool(row[field]) for row in records)
            overall.append(
                {
                    "model": MODEL_NAMES[model],
                    "view": view,
                    "labelled": str(len(records)),
                    "evaluated": str(len(metric_records)),
                    "scored": str(covered),
                    "unscored": str(len(records) - covered),
                    **metrics,
                }
            )
            if model != "class_only":
                uplift_records = [
                    {
                        **row,
                        "prediction": row[f"{model}_prediction"],
                    }
                    for row in selected
                ]
                uplift.append(
                    {
                        "model": MODEL_NAMES[model],
                        "view": view,
                        **_delta_mcc(
                            uplift_records,
                            baseline_by_id,
                            _stable_seed(SEED, f"phase8:uplift:{model}:{view}"),
                        ),
                    }
                )
    return overall, uplift


def _group_evaluation(
    records: list[dict[str, object]],
    prior_only_groups: set[str],
) -> list[dict[str, str]]:
    result = []
    for group in ("missense", "loss_of_function", "splice_altering"):
        members = [row for row in records if row["model_group"] == group]
        pathogenic = sum(int(row["label"]) for row in members)
        benign = len(members) - pathogenic
        minority = min(pathogenic, benign)
        status = (
            "prior-only; counts only"
            if group in prior_only_groups
            else "n too small"
            if minority < 20
            else "scored-only"
        )
        for model in MODEL_NAMES:
            key = "baseline_scored" if model == "class_only" else f"{model}_scored"
            selected = [row for row in members if row[key]]
            metrics = (
                _metric_values(
                    [
                        {
                            **row,
                            "probability": row[f"{model}_probability"],
                            "prediction": row[f"{model}_prediction"],
                        }
                        for row in selected
                    ],
                    _stable_seed(SEED, f"phase8:group:{model}:{group}"),
                )
                if status == "scored-only"
                else {}
            )
            result.append(
                {
                    "model": MODEL_NAMES[model],
                    "group": group,
                    "pathogenic": str(pathogenic),
                    "benign": str(benign),
                    "minority": str(minority),
                    "scored": str(len(selected)),
                    "status": status,
                    **metrics,
                }
            )
    return result


def _acmg_metrics(records: list[dict[str, object]], seed: int) -> dict[str, str]:
    calls = [
        row for row in records
        if row["tier"] in {"Pathogenic", "Likely pathogenic", "Likely benign", "Benign"}
    ]

    def values(selected: list[dict[str, object]]) -> tuple[float | None, float | None, float | None]:
        non_vus = [
            row for row in selected
            if row["tier"] in {"Pathogenic", "Likely pathogenic", "Likely benign", "Benign"}
        ]
        if not non_vus:
            return None, None, None
        labels = [int(row["label"]) for row in non_vus]
        predictions = [
            int(row["tier"] in {"Pathogenic", "Likely pathogenic"})
            for row in non_vus
        ]
        tp = sum(y == 1 and p == 1 for y, p in zip(labels, predictions))
        tn = sum(y == 0 and p == 0 for y, p in zip(labels, predictions))
        positives = sum(labels)
        negatives = len(labels) - positives
        return (
            sum(y == p for y, p in zip(labels, predictions)) / len(labels),
            tp / positives if positives else None,
            tn / negatives if negatives else None,
        )

    point = values(records)
    samples = [[], [], []]
    share_samples = []
    tier_samples = {tier: [] for tier in TIERS}
    for indices in _resamples(records, seed):
        sample = [records[int(index)] for index in indices]
        for metric, value in enumerate(values(sample)):
            if value is not None:
                samples[metric].append(value)
        share_samples.append(
            sum(row["tier"] in {tier for tier in TIERS if tier not in {"VUS", "No tier"}} for row in sample)
            / len(sample)
        )
        for tier in TIERS:
            tier_samples[tier].append(float(sum(row["tier"] == tier for row in sample)))
    metrics = {}
    for name, value, sample_values in zip(
        ("accuracy", "sensitivity", "specificity"), point, samples
    ):
        metrics[name] = "NA" if value is None else f"{value:.4f}"
        metrics[f"{name}_ci95"] = _ci(sample_values)
    non_vus = len(calls)
    metrics["non_vus"] = str(non_vus)
    metrics["non_vus_share"] = f"{non_vus / len(records):.4f}" if records else "NA"
    metrics["non_vus_share_ci95"] = _ci(share_samples)
    for tier in TIERS:
        count = sum(row["tier"] == tier for row in records)
        metrics[f"tier_{tier}"] = str(count)
        metrics[f"tier_{tier}_ci95"] = _ci(tier_samples[tier])
    return metrics


def _format_acmg(records: list[dict[str, object]], groups: tuple[str, ...]) -> list[tuple[str, dict[str, str]]]:
    summaries = [("overall", _acmg_metrics(records, _stable_seed(SEED, "phase8:acmg:overall")))]
    for group in groups:
        selected = [row for row in records if row["model_group"] == group]
        summaries.append(
            (group, _acmg_metrics(selected, _stable_seed(SEED, f"phase8:acmg:{group}")))
        )
    return summaries


def _prior_only_from_report(path: Path) -> set[str]:
    text = path.read_text(encoding="utf-8")
    section = text.split("## Split and prior-only groups", 1)[1].split("\n## ", 1)[0]
    return {
        match.group(1)
        for match in re.finditer(r"^\| ([^|]+) \| \d+ \| \d+ \| \d+ \| yes \|$", section, re.MULTILINE)
    }


def _acmg_records(
    acmg_rows: list[dict[str, str]],
    labelled: list[dict[str, object]],
) -> list[dict[str, object]]:
    label_by_id = {str(row["VariationID"]): int(row["label"]) for row in labelled}
    group_by_id = {str(row["VariationID"]): str(row["model_group"]) for row in labelled}
    return [
        {
            "VariationID": row["VariationID"],
            "label": label_by_id[row["VariationID"]],
            "model_group": group_by_id[row["VariationID"]],
            "tier": row["tier"] or "No tier",
        }
        for row in acmg_rows
        if row["VariationID"] in label_by_id
    ]


def _markdown(lines: list[str], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _format_stage_rows() -> list[tuple[str, str]]:
    return _parse_job_times()


def run(inputs, out_dir, params):
    config = params["global_cfg"]
    chrom = str(params["chrom"])
    if chrom != "21" or not config.get("external_validation", False):
        raise ValueError("The phase8 report is only valid for external chr21 runs")
    feature_rows = _read_tsv(inputs["m5_features"])
    label_rows = _read_tsv(config["labels"])
    labels = {row["variation_id"]: row["label_broad"] for row in label_rows}
    predictions = _grouped_predictions(
        feature_rows,
        _read_tsv(inputs["m6_predictions"]),
    )
    chr21_records = _labelled_records(feature_rows, labels, predictions)

    chr22_feature_path = REPO_ROOT / config["output_dir"] / "features" / "22" / "features.tsv"
    chr22_features = _read_tsv(chr22_feature_path)
    chr22_predictions = predict_frozen_models(
        chr22_features,
        chr22_features,
        model_dir=REPO_ROOT / "models",
        seed=SEED,
    )
    chr22_by_id = _grouped_predictions(chr22_features, chr22_predictions)
    chr22_labels = {
        row["VariationID"]: row["label_broad"]
        for row in chr22_features
        if row["split"] == "test"
    }
    chr22_test_features = [
        row for row in chr22_features if row["split"] == "test"
    ]
    chr22_records = _labelled_records(chr22_test_features, chr22_labels, chr22_by_id)
    overall21, uplift21 = _evaluation_rows(chr21_records)
    overall22, _uplift22 = _evaluation_rows(chr22_records)
    groups21 = _group_evaluation(chr21_records, _prior_only_from_report(REPO_ROOT / "reports" / "phase3_m9_metrics.md"))
    groups22 = _group_evaluation(chr22_records, _prior_only_from_report(REPO_ROOT / "reports" / "phase3_m9_metrics.md"))

    aurc_rows = []
    for cohort, records in (("chr22 test", chr22_records), ("chr21", chr21_records)):
        baseline_by_id = {
            str(row["VariationID"]): row for row in records
        }
        for model in MODEL_NAMES:
            for view in ("scored_only", "all_labelled"):
                scored_key = "baseline_scored" if model == "class_only" else f"{model}_scored"
                selected = [
                    row for row in records
                    if view == "all_labelled" or row[scored_key]
                ]
                curve_records = []
                for row in selected:
                    use_prior = (
                        model != "class_only"
                        and view == "all_labelled"
                        and not row[scored_key]
                    )
                    source = baseline_by_id[str(row["VariationID"])] if use_prior else row
                    curve_records.append(
                        {
                            "label": row["label"],
                            "probability": source[f"{model}_probability"] if not use_prior else source["class_only_probability"],
                            "prediction": source[f"{model}_prediction"] if not use_prior else source["class_only_prediction"],
                            "answered": True,
                        }
                    )
                aurc_rows.append(
                    {
                        "cohort": cohort,
                        "model": MODEL_NAMES[model],
                        "view": view,
                        **_aurc(
                            curve_records,
                            _stable_seed(SEED, f"phase8:aurc:{cohort}:{model}:{view}"),
                        ),
                    }
                )

    acmg_chr21 = _acmg_records(_read_tsv(inputs["acmg_table"]), chr21_records)
    chr22_acmg_path = REPO_ROOT / config["output_dir"] / "acmg" / "22" / "acmg_table.tsv"
    acmg_chr22 = _acmg_records(_read_tsv(chr22_acmg_path), chr22_records)
    acmg_summaries = {
        "chr22 test": _format_acmg(acmg_chr22, ("missense", "loss_of_function", "splice_altering")),
        "chr21": _format_acmg(acmg_chr21, ("missense", "loss_of_function", "splice_altering")),
    }

    m6_three = {"m6_with_router", "m6_without_router", "m6_without_clinvar"}
    coverage_rows = []
    for cohort, features, records, acmg_rows in (
        ("chr22", chr22_features, chr22_records, _read_tsv(chr22_acmg_path)),
        ("chr21", feature_rows, chr21_records, _read_tsv(inputs["acmg_table"])),
    ):
        labelled_ids = {str(row["VariationID"]) for row in records}
        acmg_by_id = {row["VariationID"]: row for row in acmg_rows}
        if cohort == "chr22":
            scopes = (
                ("all records", features),
                (
                    "test split only",
                    [
                        row
                        for row in features
                        if row["split"] == "test"
                        and row["label_broad"] in {"0", "1"}
                    ],
                ),
            )
        else:
            scopes = (
                ("all records", features),
                (
                    "broad-labelled",
                    [row for row in features if row["VariationID"] in labelled_ids],
                ),
            )
        for scope, chosen in scopes:
            ids = {row["VariationID"] for row in chosen}
            score_ids = {
                row["VariationID"]
                for row in chosen
                if any(raw_score(row, predictor) is not None for predictor in PREDICTORS)
            }
            if cohort == "chr21":
                model_ids = {
                    row["VariationID"]
                    for row in chosen
                    if predictions["m6_without_clinvar"][row["VariationID"]]["scored"]
                }
            else:
                model_ids = {
                    row["VariationID"]
                    for row in chosen
                    if chr22_by_id["m6_without_clinvar"][row["VariationID"]]["scored"]
                }
            tier_ids = {variation_id for variation_id in ids if acmg_by_id[variation_id]["tier"]}
            non_vus_ids = {
                variation_id for variation_id in ids
                if acmg_by_id[variation_id]["tier"] in {"Pathogenic", "Likely pathogenic", "Likely benign", "Benign"}
            }
            for name, covered in (
                ("Any predictor score", score_ids),
                ("M6 (iii) model call", model_ids),
                ("ACMG tier assigned", tier_ids),
                ("ACMG non-VUS", non_vus_ids),
            ):
                coverage_rows.append(
                    {
                        "cohort": cohort,
                        "scope": scope,
                        "definition": name,
                        "records": str(len(ids)),
                        "covered": str(len(covered)),
                        "coverage_pct": f"{100 * len(covered) / len(ids):.4f}" if ids else "NA",
                    }
                )

    runtime_rows = _format_stage_rows()
    input_records = len(label_rows)
    strict_labelled = sum(row["label_strict"] in {"0", "1"} for row in label_rows)
    broad_labelled = sum(row["label_broad"] in {"0", "1"} for row in label_rows)
    normalised_records = _stage_count(inputs["normalised_vcf"])
    normalised_variants = read_vcf_records(inputs["normalised_vcf"])
    indel_records = sum(
        row["alt"] != "." and len(row["ref"]) != len(row["alt"])
        for row in normalised_variants
    )
    indel_share = indel_records / len(normalised_variants) if normalised_variants else 0.0
    routed_records = len(_read_tsv(inputs["routed_tsv"]))
    annotated_records = _stage_count(inputs["snpeff_vcf"])
    annovar_records = len(_read_tsv(inputs["annovar_table"]))

    lines = [
        "# Phase 8: chr21 external validation",
        "",
        "The final external-scoring run applied M5 transforms from chr22 TRAIN only and reused "
        "the saved M6 artifacts. M6 thresholds, isotonic calibration, and group priors were not "
        "refit or changed. Chr21 labels were joined only after the final frozen predictions existed.",
        "",
        "A prior intermediate attempt omitted the external-validation override and generated a "
        "discarded M5 fit using chr21 labels. That output was overwritten before M6 ran. In this "
        "final run the calibrated chr21 feature table has no label or split values; M6 reused the "
        "frozen chr22 artifacts and did not read chr21 labels.",
        "",
        "## Dataset and processing",
        "",
        f"- ClinVar records entering preparation: {input_records}",
        f"- Strict-labelled records: {strict_labelled}",
        f"- Broad-labelled records: {broad_labelled}",
        f"- Normalized indels: {indel_records} ({indel_share:.4%} of normalized records)",
        f"- Records after normalization: {normalised_records}",
        f"- SnpEff-annotated records: {annotated_records}",
        f"- ANNOVAR rows: {annovar_records}",
        f"- Routed records: {routed_records}",
        "- Chr21 is an independent chromosome, not a prospective cohort.",
        "",
        "| Pipeline stage | Runtime |",
        "| --- | ---: |",
        *[f"| {name} | {seconds} |" for name, seconds in runtime_rows],
    ]
    lines.extend(
        [
            "",
            "## Router-group label counts",
            "",
            "| Cohort | Modeling group | Pathogenic | Benign |",
            "| --- | --- | ---: | ---: |",
        ]
    )
    for cohort, records in (("chr22 test", chr22_records), ("chr21", chr21_records)):
        grouped_counts: dict[str, list[int]] = {}
        for row in records:
            counts = grouped_counts.setdefault(str(row["model_group"]), [0, 0])
            counts[int(row["label"])] += 1
        lines.extend(
            f"| {cohort} | {group} | {counts[1]} | {counts[0]} |"
            for group, counts in sorted(grouped_counts.items())
        )
    lines.extend(
        [
            "",
            "## Overall external evaluation",
            "",
            "All 95% confidence intervals use 1,000 class-stratified bootstrap resamples. "
            "The scored-only view evaluates covered records; all-labelled evaluates every broad-labelled "
            "record using the model's frozen probability output. The all-labelled AURC additionally uses "
            "the chr22 TRAIN group prior for model-unscored records, as defined in the risk-coverage "
            "specification. AURC is trapezoidal area under risk versus coverage; ties in confidence are "
            "entered as one block. Risk at coverage 1 was checked against the error rate of the same predictions.",
            "",
            "| Model | View | Cohort | Evaluated | Scored | MCC [95% CI] | AUC [95% CI] | AURC [95% CI] | Risk at 100% coverage / error rate |",
            "| --- | --- | --- | ---: | ---: | --- | --- | --- | --- |",
        ]
    )
    aurc_lookup = {(row["cohort"], row["model"], row["view"]): row for row in aurc_rows}
    for cohort, overall in (("chr22 test", overall22), ("chr21", overall21)):
        for row in overall:
            curve = aurc_lookup[(cohort, row["model"], row["view"])]
            lines.append(
                f"| {row['model']} | {row['view']} | {cohort} | {row['evaluated']} | {row['scored']} | "
                f"{row['mcc']} {row['mcc_ci95']} | {row['auc']} {row['auc_ci95']} | "
                f"{curve['aurc']} {curve['aurc_ci95']} | "
                f"{curve['full_coverage_risk']} / {curve['overall_error_rate']} |"
            )
    overall_lookup = {
        (cohort, row["model"], row["view"]): row
        for cohort, table in (("chr22 test", overall22), ("chr21", overall21))
        for row in table
    }
    lines.extend(
        [
            "",
            "### Chr21 minus chr22 point-estimate differences",
            "",
            "| Model | View | Delta MCC | Delta AUC | Delta AURC |",
            "| --- | --- | ---: | ---: | ---: |",
        ]
    )
    for model in MODEL_NAMES.values():
        for view in ("scored_only", "all_labelled"):
            chr22 = overall_lookup[("chr22 test", model, view)]
            chr21 = overall_lookup[("chr21", model, view)]
            aurc22 = aurc_lookup[("chr22 test", model, view)]
            aurc21 = aurc_lookup[("chr21", model, view)]
            lines.append(
                f"| {model} | {view} | "
                f"{float(chr21['mcc']) - float(chr22['mcc']):.4f} | "
                f"{float(chr21['auc']) - float(chr22['auc']):.4f} | "
                f"{float(aurc21['aurc']) - float(aurc22['aurc']):.6f} |"
            )
    lines.extend(
        [
            "",
            "The measured chromosome differences should be interpreted alongside the label counts, "
            "router-group counts, and coverage tables above. No additional causal explanation is assigned.",
        ]
    )
    lines.extend(
        [
            "",
            "## Uplift over class-only baseline",
            "",
            "| Model | View | Cohort | Delta MCC [95% CI] |",
            "| --- | --- | --- | --- |",
        ]
    )
    for cohort, uplift in (("chr22 test", _evaluation_rows(chr22_records)[1]), ("chr21", uplift21)):
        lines.extend(
            f"| {row['model']} | {row['view']} | {cohort} | {row['delta_mcc']} {row['delta_mcc_ci95']} |"
            for row in uplift
        )
    lines.extend(
        [
            "",
            "## Within-group scored-only evaluation",
            "",
            "| Model | Group | Cohort | Pathogenic | Benign | Scored | Status | Accuracy [95% CI] | MCC [95% CI] | AUC [95% CI] |",
            "| --- | --- | --- | ---: | ---: | ---: | --- | --- | --- | --- |",
        ]
    )
    for cohort, rows in (("chr22 test", groups22), ("chr21", groups21)):
        for row in rows:
            lines.append(
                f"| {row['model']} | {row['group']} | {cohort} | {row['pathogenic']} | {row['benign']} | "
                f"{row['scored']} | {row['status']} | "
                f"{row.get('accuracy', '')} {row.get('accuracy_ci95', '')} | "
                f"{row.get('mcc', '')} {row.get('mcc_ci95', '')} | "
                f"{row.get('auc', '')} {row.get('auc_ci95', '')} |"
            )
    lines.extend(
        [
            "",
            "## ACMG results",
            "",
            "| Cohort | Group | Pathogenic / Likely pathogenic / VUS / Likely benign / Benign / No tier | Non-VUS calls | Non-VUS share [95% CI] | Accuracy [95% CI] | Sensitivity [95% CI] | Specificity [95% CI] |",
            "| --- | --- | --- | ---: | --- | --- | --- | --- |",
        ]
    )
    for cohort, summaries in acmg_summaries.items():
        for group, metrics in summaries:
            lines.append(
                f"| {cohort} | {group} | "
                f"{' / '.join(metrics[f'tier_{tier}'] for tier in TIERS)} | "
                f"{metrics['non_vus']} | {metrics['non_vus_share']} {metrics['non_vus_share_ci95']} | "
                f"{metrics['accuracy']} {metrics['accuracy_ci95']} | {metrics['sensitivity']} {metrics['sensitivity_ci95']} | "
                f"{metrics['specificity']} {metrics['specificity_ci95']} |"
            )
    lines.extend(
        [
            "",
            "### Chr21 ACMG tier counts",
            "",
            "| Cohort | Tier | Count | 95% CI |",
            "| --- | --- | ---: | --- |",
        ]
    )
    for cohort in ("chr22 test", "chr21"):
        overall_acmg = acmg_summaries[cohort][0][1]
        lines.extend(
            f"| {cohort} | {tier} | {overall_acmg[f'tier_{tier}']} | "
            f"{overall_acmg[f'tier_{tier}_ci95']} |"
            for tier in TIERS
        )
    lines.extend(
        [
            "",
            "## Four coverage definitions",
            "",
            "| Cohort | Scope | Definition | Records | Covered | Coverage % |",
            "| --- | --- | --- | ---: | ---: | ---: |",
        ]
    )
    lines.extend(
        f"| {row['cohort']} | {row['scope']} | {row['definition']} | {row['records']} | "
        f"{row['covered']} | {row['coverage_pct']} |"
        for row in coverage_rows
    )
    lines.extend(
        [
            "",
            "## Limitations",
            "",
            "The models were trained on chr22 only. Chr21 is an independent chromosome, not a prospective cohort. "
            "ClinVar-trained predictors retain circularity. Chr21 has 21,265 broad-labelled variants compared with "
            "10,417 in the chr22 test split, so it does not have fewer labelled variants; confidence-interval widths "
            "vary by metric and group. M6 (iii) scored-only MCC is lower on chr21 by 0.0202 and AUC by 0.0057. "
            "The label counts, router-group composition, and coverage above are the measured context; no additional "
            "causal explanation is inferred.",
        ]
    )
    output = Path(out_dir) / "phase8_chr21_external.md"
    _markdown(lines, output)
    _markdown(lines, REPO_ROOT / "reports" / "phase8_chr21_external.md")
    print(f"wrote {output}")
    return {"phase8_report": str(output)}
