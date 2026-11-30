from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"TSV has no header: {path}")
        return list(reader)


def _markdown_table(text: str, heading: str) -> list[dict[str, str]]:
    if heading not in text:
        raise ValueError(f"Report section not found: {heading}")
    section = text.split(heading, 1)[1]
    lines = []
    started = False
    for line in section.splitlines():
        if line.strip().startswith("|"):
            started = True
            lines.append(line.strip())
        elif started:
            break
    if len(lines) < 2:
        raise ValueError(f"Markdown table not found under {heading}")
    headers = [cell.strip() for cell in lines[0].strip("|").split("|")]
    rows = []
    for line in lines[1:]:
        values = [cell.strip() for cell in line.strip("|").split("|")]
        if values and all(set(value) <= {"-", ":"} for value in values):
            continue
        if len(values) != len(headers):
            raise ValueError(f"Malformed Markdown table under {heading}: {line}")
        rows.append(dict(zip(headers, values)))
    return rows


def _required_row(rows: list[dict[str, str]], **match: str) -> dict[str, str]:
    for row in rows:
        if all(row.get(key) == value for key, value in match.items()):
            return row
    raise ValueError(f"Report row not found: {match}")


def _percent(count: int, total: int) -> str:
    return f"{100 * count / total:.4f}" if total else "NA"


def _coverage_rows(
    acmg_rows: list[dict[str, str]],
    acmg_config: dict,
) -> list[dict[str, str]]:
    total = len(acmg_rows)
    non_vus = {
        acmg_config["tier_names"][key]
        for key in ("pathogenic", "likely_pathogenic", "likely_benign", "benign")
    }
    counts = (
        (
            "Any predictor score",
            sum(row["predictor_score_available"] == "1" for row in acmg_rows),
        ),
        (
            "M6 model call",
            sum(bool(row["M6_without_ClinVar_probability"]) for row in acmg_rows),
        ),
        ("ACMG tier assigned, including VUS", sum(bool(row["tier"]) for row in acmg_rows)),
        ("ACMG non-VUS", sum(row["tier"] in non_vus for row in acmg_rows)),
    )
    return [
        {
            "definition": label,
            "records": f"{count} / {total}",
            "percent": _percent(count, total),
        }
        for label, count in counts
    ]


def build_evaluation_summary(
    config: dict,
    chrom: str,
    acmg_rows: list[dict[str, str]],
    feature_rows: list[dict[str, str]],
    output_path: Path | None = None,
) -> Path:
    m9_text = (REPO_ROOT / "reports" / "phase3_m9_metrics.md").read_text(
        encoding="utf-8"
    )
    phase4_text = (REPO_ROOT / "reports" / "phase4_acmg.md").read_text(
        encoding="utf-8"
    )
    overall_rows = _markdown_table(m9_text, "## Overall held-out test metrics")
    uplift_rows = _markdown_table(m9_text, "## Uplift over class-only baseline")
    group_rows = _markdown_table(m9_text, "## Within-group scored-only test metrics")
    phase4_rows = _markdown_table(
        phase4_text, "## Evidence-based coverage and classification"
    )
    class_only = _required_row(
        overall_rows, Model="Class-only baseline", View="all_labelled"
    )
    m6_no_clinvar = [
        row
        for row in overall_rows
        if row["Model"] == "M6 (iii) without ClinVar predictors"
    ]
    selected_group_rows = [
        row
        for row in group_rows
        if row["Model group"] in {"missense", "splice_altering"}
        and row["Model"]
        in {"Class-only baseline", "M6 (iii) without ClinVar predictors"}
    ]
    if not m6_no_clinvar or not selected_group_rows:
        raise ValueError("Required M9 rows for the evaluation summary are missing")

    baseline_acmg = _required_row(phase4_rows, Method="Class-only baseline")
    acmg_metrics = _required_row(phase4_rows, Method="ACMG")
    non_vus = re.search(
        r"Non-VUS share:\s*(\d+)\s*/\s*(\d+)\s*=\s*([\d.]+)%\s*"
        r"\(95% CI\s*([^)]+)\)",
        phase4_text,
    )
    if not non_vus:
        raise ValueError("Phase 4 non-VUS coverage result is missing")

    coverage = _coverage_rows(acmg_rows, config["acmg"])
    router_counts: dict[str, list[dict[str, str]]] = {}
    for row in feature_rows:
        group = row["router_class"] or "unclassified"
        router_counts.setdefault(group, []).append(row)
    test_total = sum(row["split"] == "test" for row in feature_rows)
    coverage_table = [
        "| Definition | Records | Percent of all records |",
        "| --- | ---: | ---: |",
        *[
            f"| {row['definition']} | {row['records']} | {row['percent']}% |"
            for row in coverage
        ],
    ]
    class_only_table = [
        "| View | Accuracy (95% CI) | MCC (95% CI) | AUC (95% CI) |",
        "| --- | --- | --- | --- |",
        f"| All labelled | {class_only['Accuracy']} ({class_only['Accuracy 95% CI']}) | "
        f"{class_only['MCC']} ({class_only['MCC 95% CI']}) | "
        f"{class_only['AUC']} ({class_only['AUC 95% CI']}) |",
    ]
    uplift_table = [
        "| Model | View | Delta MCC (95% CI) | Delta AUC (95% CI) |",
        "| --- | --- | --- | --- |",
        *[
            f"| {row['Model']} | {row['View']} | "
            f"{row['Delta MCC']} ({row['Delta MCC 95% CI']}) | "
            f"{row['Delta AUC']} ({row['Delta AUC 95% CI']}) |"
            for row in uplift_rows
        ],
    ]
    group_table = [
        "| Model group | Model | Accuracy (95% CI) | MCC (95% CI) | AUC (95% CI) |",
        "| --- | --- | --- | --- | --- |",
        *[
            f"| {row['Model group']} | {row['Model']} | "
            f"{row['Accuracy']} ({row['Accuracy 95% CI']}) | "
            f"{row['MCC']} ({row['MCC 95% CI']}) | "
            f"{row['AUC']} ({row['AUC 95% CI']}) |"
            for row in selected_group_rows
        ],
    ]
    acmg_table = [
        "| Method | Non-VUS calls | Accuracy (95% CI) | Sensitivity (95% CI) | Specificity (95% CI) |",
        "| --- | ---: | --- | --- | --- |",
        *[
            f"| {row['Method']} | {row['Evaluated non-VUS calls']} | "
            f"{row['Accuracy']} ({row['Accuracy 95% CI']}) | "
            f"{row['Sensitivity']} ({row['Sensitivity 95% CI']}) | "
            f"{row['Specificity']} ({row['Specificity 95% CI']}) |"
            for row in (acmg_metrics, baseline_acmg)
        ],
    ]
    router_table = [
        "| Router class | All records | Test records |",
        "| --- | ---: | ---: |",
        *[
            f"| {group} | {len(rows)} | {sum(row['split'] == 'test' for row in rows)} |"
            for group, rows in sorted(router_counts.items())
        ],
    ]
    class_mcc = class_only["MCC"]
    lines = [
        "# Evaluation summary",
        "",
        f"Scope: chromosome {chrom}; test split size {test_total}.",
        "",
        "## Coverage definitions",
        "",
        *coverage_table,
        "",
        "## Class-only baseline",
        "",
        *class_only_table,
        "",
        "## Uplift over class-only baseline",
        "",
        *uplift_table,
        "",
        "## Within-group results",
        "",
        *group_table,
        "",
        "## ACMG evidence evaluation",
        "",
        f"Non-VUS evidence coverage: {non_vus.group(1)} / {non_vus.group(2)} = "
        f"{non_vus.group(3)}% (95% CI {non_vus.group(4)}).",
        "",
        *acmg_table,
        "",
        "## Router-class counts",
        "",
        *router_table,
        "",
        "## Limitations",
        "",
        f"- The class-only baseline test MCC is {class_mcc}; baseline performance is not "
        "evidence of variant-level discrimination.",
        "- ClinVar-trained predictors introduce circularity; interpret their contribution cautiously.",
        "- The VariationID time split is a proxy for temporal separation, not an independent prospective cohort.",
        "- Tiny and prior-only groups have limited metric support.",
        "- PVS1 is automatic and not gene-checked.",
        "- AF annotations are from older population sources.",
        "- Predictor annotations use dbNSFP 4.2a.",
        "",
    ]
    destination = output_path or REPO_ROOT / "reports" / "evaluation_summary.md"
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(lines), encoding="utf-8")
    return destination


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chrom", default="22")
    parser.add_argument("--config", type=Path, default=REPO_ROOT / "config.yaml")
    args = parser.parse_args()
    config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    output_dir = Path(config.get("output_dir", "data/outputs"))
    if not output_dir.is_absolute():
        output_dir = REPO_ROOT / output_dir
    acmg_path = output_dir / "acmg" / args.chrom / "acmg_table.tsv"
    features_path = output_dir / "m5" / args.chrom / "calibrated_features.tsv"
    build_evaluation_summary(
        config,
        args.chrom,
        _read_tsv(acmg_path),
        _read_tsv(features_path),
    )


if __name__ == "__main__":
    main()
