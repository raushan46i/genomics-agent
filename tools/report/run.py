from __future__ import annotations

import csv
import gzip
import html
import sys
from collections import Counter
from pathlib import Path
from string import Template
from urllib.parse import quote, unquote

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.m5_model import PREDICTORS, _number, model_group, raw_score  # noqa: E402
from scripts.build_evaluation_summary import (  # noqa: E402
    _markdown_table,
    build_evaluation_summary,
)
from tools._resource_common import write_tsv  # noqa: E402


INDEX_COLUMNS = ("VariationID", "filename", "priority", "tier", "flags", "confidence")
NON_VUS_KEYS = ("pathogenic", "likely_pathogenic", "likely_benign", "benign")


def _read_tsv(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"TSV has no header: {path}")
        return list(reader)


def _display(value: object) -> str:
    return html.escape(str(value) if value not in (None, "") else "Not available")


def _table(headers: list[str], rows: list[list[object]]) -> str:
    head = "".join(f"<th>{_display(header)}</th>" for header in headers)
    body = "".join(
        "<tr>" + "".join(f"<td>{_display(value)}</td>" for value in row) + "</tr>"
        for row in rows
    )
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def _section(title: str, content: str, intro: str = "") -> str:
    description = f"<p>{_display(intro)}</p>" if intro else ""
    return f"<section><h2>{_display(title)}</h2>{description}{content}</section>"


def _format_number(value: float | None) -> str:
    return "Not scored" if value is None else f"{value:.8g}"


def _read_genes(path: str | Path) -> dict[str, str]:
    vcf_path = Path(path)
    opener = gzip.open if vcf_path.suffix == ".gz" else open
    genes: dict[str, set[str]] = {}
    with opener(vcf_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed SnpEff VCF record: {line.rstrip()}")
            variation_id = fields[2]
            if not variation_id or variation_id == ".":
                continue
            info = {}
            for entry in fields[7].split(";"):
                key, separator, value = entry.partition("=")
                if separator:
                    info[key] = value
            for annotation in info.get("ANN", "").split(","):
                if not annotation:
                    continue
                parts = annotation.split("|")
                if len(parts) < 4:
                    raise ValueError(
                        f"Malformed SnpEff ANN for VariationID {variation_id}: {annotation}"
                    )
                gene = unquote(parts[3]).strip()
                if gene and gene != ".":
                    genes.setdefault(variation_id, set()).add(gene)
    return {
        variation_id: "; ".join(sorted(gene_names))
        for variation_id, gene_names in genes.items()
    }


def _variation_sort_key(variation_id: str) -> tuple[int, int | str]:
    return (0, int(variation_id)) if variation_id.isdigit() else (1, variation_id)


def select_variant_ids(
    acmg_rows: list[dict[str, str]],
    queue_rows: list[dict[str, str]],
    report_config: dict,
    acmg_config: dict,
) -> list[str]:
    records = {row["VariationID"]: row for row in acmg_rows}
    configured = [str(variation_id) for variation_id in report_config["variation_ids"]]
    if configured:
        missing = [variation_id for variation_id in configured if variation_id not in records]
        if missing:
            raise ValueError(f"Configured VariationIDs were not found: {', '.join(missing)}")
        return list(dict.fromkeys(configured))

    selected = [
        row["VariationID"]
        for row in queue_rows[: report_config["default_review_queue_limit"]]
    ]
    if report_config["include_one_example_per_tier"]:
        tier_order = [
            acmg_config["tier_names"][key]
            for key in ("pathogenic", "likely_pathogenic", "vus", "likely_benign", "benign")
        ]
        for tier in tier_order:
            if any(records[variation_id]["tier"] == tier for variation_id in selected):
                continue
            example = next(
                (
                    row["VariationID"]
                    for row in sorted(acmg_rows, key=lambda row: _variation_sort_key(row["VariationID"]))
                    if row["tier"] == tier
                ),
                None,
            )
            if example is not None:
                selected.append(example)
    return list(dict.fromkeys(selected))


def _evidence_items(row: dict[str, str]) -> list[tuple[str, str, str]]:
    items = []
    for encoded in row.get("evidence", "").split("|"):
        if not encoded:
            continue
        code, separator, remainder = encoded.partition(":")
        points, separator, reason = remainder.partition(":")
        if not separator:
            raise ValueError(f"Malformed ACMG evidence item: {encoded}")
        items.append((code, points, reason))
    return items


def render_variant_page(
    acmg_row: dict[str, str],
    feature_row: dict[str, str],
    gene: str,
    config: dict,
) -> str:
    report_config = config["report"]
    acmg_config = config["acmg"]
    details = [
        ["VariationID", acmg_row["VariationID"]],
        ["Chromosome", acmg_row["chrom"]],
        ["Position", acmg_row["pos"]],
        ["Reference", acmg_row["ref"]],
        ["Alternate", acmg_row["alt"]],
        ["Gene", gene or "Not annotated"],
        ["Router class", feature_row["router_class"]],
        ["Modeling group", model_group(feature_row["router_class"])],
        ["Tier", acmg_row["tier"] or "No tier"],
        ["Points", acmg_row["total_points"]],
        ["Flags", acmg_row["flags"]],
        ["Confidence", acmg_row["confidence"]],
    ]
    evidence_rows = []
    for code, points, reason in _evidence_items(acmg_row):
        sentence = report_config["evidence_sentences"].get(code)
        if sentence is None:
            raise ValueError(f"No deterministic report sentence configured for {code}")
        evidence_rows.append([code, points, reason, sentence])
    if not evidence_rows:
        evidence_rows.append(["None", "0", "No evidence code applied", "No ACMG evidence code was assigned."])

    predictor_rows = []
    for predictor in PREDICTORS:
        raw_value = raw_score(feature_row, predictor)
        calibrated = _number(feature_row.get(f"cal_{predictor.name}"))
        predictor_rows.append(
            [
                predictor.name,
                _format_number(raw_value),
                _format_number(calibrated),
            ]
        )
    af_rows = [
        [field, acmg_row.get(field) or "Not available"]
        for field in acmg_config["population_af_fields"]
    ]
    af_rows.append(["Highest available AF", acmg_row.get("AF_max") or "Not available"])

    sections = "".join(
        (
            _section("Variant and interpretation", _table(["Field", "Value"], details)),
            _section(
                "Applied evidence",
                _table(["Code", "Points", "Rule reason", "Deterministic explanation"], evidence_rows),
            ),
            _section(
                "Predictor scores",
                _table(["Predictor", "Raw score", "Calibrated score"], predictor_rows),
            ),
            _section("Population allele frequencies", _table(["Source", "AF"], af_rows)),
        )
    )
    template = Template(
        (REPO_ROOT / "tools" / "report" / "templates" / "variant.html").read_text(
            encoding="utf-8"
        )
    )
    return template.substitute(
        title=_display(f"Variant {acmg_row['VariationID']}"),
        sections=sections,
        disclaimer=_display(report_config["disclaimer"]),
    )


def _coverage_rows(
    acmg_rows: list[dict[str, str]],
    config: dict,
) -> list[list[object]]:
    total = len(acmg_rows)
    non_vus = {config["acmg"]["tier_names"][key] for key in NON_VUS_KEYS}
    definitions = (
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
        [
            label,
            f"{count} / {total}",
            f"{100 * count / total:.4f}%" if total else "NA",
        ]
        for label, count in definitions
    ]


def _metric_tables() -> tuple[list[list[object]], list[list[object]], list[list[object]], list[list[object]]]:
    m9_text = (REPO_ROOT / "reports" / "phase3_m9_metrics.md").read_text(
        encoding="utf-8"
    )
    phase4_text = (REPO_ROOT / "reports" / "phase4_acmg.md").read_text(
        encoding="utf-8"
    )
    overall = _markdown_table(m9_text, "## Overall held-out test metrics")
    uplift = _markdown_table(m9_text, "## Uplift over class-only baseline")
    groups = _markdown_table(m9_text, "## Within-group scored-only test metrics")
    phase4 = _markdown_table(
        phase4_text, "## Evidence-based coverage and classification"
    )
    overall_rows = [
        [
            row["Model"],
            row["View"],
            row["Accuracy"],
            row["Accuracy 95% CI"],
            row["MCC"],
            row["MCC 95% CI"],
            row["AUC"],
            row["AUC 95% CI"],
        ]
        for row in overall
        if row["Model"] == "Class-only baseline"
        or row["Model"].startswith("M6 ")
    ]
    uplift_rows = [
        [
            row["Model"],
            row["View"],
            row["Delta MCC"],
            row["Delta MCC 95% CI"],
            row["Delta AUC"],
            row["Delta AUC 95% CI"],
        ]
        for row in uplift
    ]
    group_rows = [
        [
            row["Model group"],
            row["Model"],
            row["Accuracy"],
            row["Accuracy 95% CI"],
            row["MCC"],
            row["MCC 95% CI"],
            row["AUC"],
            row["AUC 95% CI"],
        ]
        for row in groups
        if row["Model group"] in {"missense", "splice_altering"}
        and row["Model"]
        in {"Class-only baseline", "M6 (iii) without ClinVar predictors"}
    ]
    phase4_rows = [
        [
            row["Method"],
            row["Evaluated non-VUS calls"],
            row["Accuracy"],
            row["Accuracy 95% CI"],
            row["Sensitivity"],
            row["Sensitivity 95% CI"],
            row["Specificity"],
            row["Specificity 95% CI"],
        ]
        for row in phase4
    ]
    return overall_rows, uplift_rows, group_rows, phase4_rows


def _limitations_html(m9_text: str) -> str:
    rows = _markdown_table(m9_text, "## Overall held-out test metrics")
    baseline = next(
        row
        for row in rows
        if row["Model"] == "Class-only baseline" and row["View"] == "all_labelled"
    )
    items = [
        f"The class-only baseline MCC is {baseline['MCC']} ({baseline['MCC 95% CI']}).",
        "ClinVar-trained predictors introduce circularity.",
        "The VariationID time split is a proxy for temporal separation, not an independent prospective cohort.",
        "Tiny and prior-only groups have limited metric support.",
        "PVS1 is automatic and not gene-checked.",
        "Population AF sources are old.",
        "Predictor annotations use dbNSFP 4.2a.",
    ]
    return "<ul>" + "".join(f"<li>{_display(item)}</li>" for item in items) + "</ul>"


def render_cohort_report(
    acmg_rows: list[dict[str, str]],
    feature_rows: list[dict[str, str]],
    config: dict,
    chrom: str,
) -> str:
    acmg_config = config["acmg"]
    all_tiers = Counter(row["tier"] or "No tier" for row in acmg_rows)
    test_rows = [row for row in acmg_rows if row["split"] == "test"]
    test_tiers = Counter(row["tier"] or "No tier" for row in test_rows)
    tier_order = [
        acmg_config["tier_names"][key]
        for key in ("pathogenic", "likely_pathogenic", "vus", "likely_benign", "benign")
    ] + ["No tier"]
    all_tier_table = _table(
        ["Tier", "Records"],
        [[tier, all_tiers[tier]] for tier in tier_order],
    )
    test_tier_table = _table(
        ["Tier", "Test records"],
        [[tier, test_tiers[tier]] for tier in tier_order],
    )

    router_counts: dict[str, list[dict[str, str]]] = {}
    for row in feature_rows:
        router_counts.setdefault(row["router_class"] or "unclassified", []).append(row)
    router_table = _table(
        ["Router class", "All records", "Test records"],
        [
            [
                group,
                len(rows),
                sum(row["split"] == "test" for row in rows),
            ]
            for group, rows in sorted(router_counts.items())
        ],
    )
    coverage_table = _table(
        ["Coverage definition", "Records / denominator", "Percent"],
        _coverage_rows(acmg_rows, config),
    )

    overall, uplift, groups, phase4 = _metric_tables()
    overall_table = _table(
        [
            "Model",
            "View",
            "Accuracy",
            "Accuracy 95% CI",
            "MCC",
            "MCC 95% CI",
            "AUC",
            "AUC 95% CI",
        ],
        overall,
    )
    uplift_table = _table(
        ["Model", "View", "Delta MCC", "Delta MCC 95% CI", "Delta AUC", "Delta AUC 95% CI"],
        uplift,
    )
    group_table = _table(
        [
            "Model group",
            "Model",
            "Accuracy",
            "Accuracy 95% CI",
            "MCC",
            "MCC 95% CI",
            "AUC",
            "AUC 95% CI",
        ],
        groups,
    )
    acmg_table = _table(
        [
            "Method",
            "Evaluated non-VUS calls",
            "Accuracy",
            "Accuracy 95% CI",
            "Sensitivity",
            "Sensitivity 95% CI",
            "Specificity",
            "Specificity 95% CI",
        ],
        phase4,
    )
    phase4_text = (REPO_ROOT / "reports" / "phase4_acmg.md").read_text(
        encoding="utf-8"
    )
    non_vus_line = next(
        line.strip("- ").rstrip(".")
        for line in phase4_text.splitlines()
        if line.startswith("- Non-VUS share:")
    )
    m9_text = (REPO_ROOT / "reports" / "phase3_m9_metrics.md").read_text(
        encoding="utf-8"
    )
    sections = "".join(
        (
            _section(
                "All chr22 records",
                all_tier_table,
                "Includes training records, not for evaluation.",
            ),
            _section("Test split tier counts", test_tier_table),
            _section("Counts per router class", router_table),
            _section(
                "Coverage definitions",
                coverage_table,
                "Counts use all feature-table records as the denominator.",
            ),
            _section(
                "M9 overall test metrics",
                overall_table,
                "Values and 95% CIs are read from phase3_m9_metrics.md.",
            ),
            _section(
                "Uplift over class-only baseline",
                uplift_table,
                "Paired deltas and 95% CIs are read from phase3_m9_metrics.md.",
            ),
            _section(
                "Within-group missense and splice results",
                group_table,
                "Class-only and M6 (iii); values and 95% CIs are read from phase3_m9_metrics.md.",
            ),
            _section(
                "ACMG test metrics",
                _table(
                    [
                        "Method",
                        "Evaluated non-VUS calls",
                        "Accuracy",
                        "Accuracy 95% CI",
                        "Sensitivity",
                        "Sensitivity 95% CI",
                        "Specificity",
                        "Specificity 95% CI",
                    ],
                    phase4,
                ),
                f"Evidence-based coverage: {non_vus_line}. Metrics and 95% CIs are read from "
                "phase4_acmg.md.",
            ),
            _section("Limitations", _limitations_html(m9_text)),
        )
    )
    template = Template(
        (REPO_ROOT / "tools" / "report" / "templates" / "cohort.html").read_text(
            encoding="utf-8"
        )
    )
    return template.substitute(
        title=_display(f"Chromosome {chrom} cohort report"),
        sections=sections,
        disclaimer=_display(config["report"]["disclaimer"]),
    )


def run(inputs, out_dir, params):
    config = params["global_cfg"]
    chrom = str(params["chrom"])
    acmg_rows = _read_tsv(inputs["acmg_table"])
    feature_rows = _read_tsv(inputs["m5_features"])
    queue_rows = _read_tsv(inputs["review_queue"])
    acmg_by_id = {row["VariationID"]: row for row in acmg_rows}
    features_by_id = {row["VariationID"]: row for row in feature_rows}
    if len(acmg_by_id) != len(acmg_rows) or set(acmg_by_id) != set(features_by_id):
        raise ValueError("ACMG and feature tables must contain the same unique VariationIDs")
    genes = _read_genes(inputs["snpeff_vcf"])

    output_dir = Path(out_dir)
    variant_dir = output_dir / "variants"
    variant_dir.mkdir(parents=True, exist_ok=True)
    selected_ids = select_variant_ids(
        acmg_rows, queue_rows, config["report"], config["acmg"]
    )
    index_rows = []
    queue_by_id = {row["VariationID"]: row for row in queue_rows}
    for variation_id in selected_ids:
        acmg_row = acmg_by_id[variation_id]
        filename = f"{quote(variation_id, safe='')}.html"
        page = render_variant_page(
            acmg_row,
            features_by_id[variation_id],
            genes.get(variation_id, ""),
            config,
        )
        (variant_dir / filename).write_text(page, encoding="utf-8")
        queue_row = queue_by_id.get(variation_id, {})
        index_rows.append(
            {
                "VariationID": variation_id,
                "filename": filename,
                "priority": queue_row.get("priority", ""),
                "tier": acmg_row["tier"],
                "flags": acmg_row["flags"],
                "confidence": acmg_row["confidence"],
            }
        )
    write_tsv(output_dir / "variants" / "index.tsv", INDEX_COLUMNS, index_rows)

    cohort_html = render_cohort_report(acmg_rows, feature_rows, config, chrom)
    cohort_path = output_dir / "cohort.html"
    cohort_path.write_text(cohort_html, encoding="utf-8")
    (REPO_ROOT / "reports" / f"cohort_chr{chrom}.html").write_text(
        cohort_html, encoding="utf-8"
    )
    build_evaluation_summary(config, chrom, acmg_rows, feature_rows)
    print(
        f"report variants={len(index_rows)}; cohort={cohort_path}; "
        f"summary=reports/evaluation_summary.md"
    )
    return {
        "cohort_report": str(cohort_path),
        "variant_report_index": str(output_dir / "variants" / "index.tsv"),
    }
