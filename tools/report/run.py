from __future__ import annotations

import csv
import gzip
import html
import re
import sys
from collections import Counter
from pathlib import Path
from string import Template
from urllib.parse import quote, unquote

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.m5_model import PREDICTORS, _number, model_group, raw_score  # noqa: E402
from scripts.build_gnomad_comparison import build_report as build_gnomad_comparison  # noqa: E402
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


def _format_ci(value: str) -> str:
    value = value.strip()
    bracketed = re.fullmatch(r"\[\s*(-?\d+(?:\.\d+)?)\s*,\s*(-?\d+(?:\.\d+)?)\s*\]", value)
    if bracketed:
        return f"[{bracketed.group(1)}, {bracketed.group(2)}]"
    interval = re.fullmatch(r"(-?\d+(?:\.\d+)?)-(-?\d+(?:\.\d+)?)", value)
    if interval:
        return f"[{interval.group(1)}, {interval.group(2)}]"
    return value


def _format_ci_rows(rows: list[list[object]], ci_columns: set[int]) -> list[list[object]]:
    return [
        [
            _format_ci(str(value)) if index in ci_columns and value not in ("", "NA") else value
            for index, value in enumerate(row)
        ]
        for row in rows
    ]


def _markdown_tables(text: str, heading: str) -> list[list[dict[str, str]]]:
    if heading not in text:
        raise ValueError(f"Report section not found: {heading}")
    section = text.split(heading, 1)[1]
    tables: list[list[dict[str, str]]] = []
    current: list[str] = []
    for line in section.splitlines():
        if line.startswith("## "):
            break
        if line.strip().startswith("|"):
            current.append(line.strip())
        elif current:
            if len(current) >= 2:
                headers = [cell.strip() for cell in current[0].strip("|").split("|")]
                rows = []
                for table_line in current[1:]:
                    values = [cell.strip() for cell in table_line.strip("|").split("|")]
                    if all(set(value) <= {"-", ":"} for value in values):
                        continue
                    if len(values) != len(headers):
                        raise ValueError(f"Malformed Markdown table under {heading}: {table_line}")
                    rows.append(dict(zip(headers, values)))
                tables.append(rows)
            current = []
    if current and len(current) >= 2:
        headers = [cell.strip() for cell in current[0].strip("|").split("|")]
        rows = []
        for table_line in current[1:]:
            values = [cell.strip() for cell in table_line.strip("|").split("|")]
            if all(set(value) <= {"-", ":"} for value in values):
                continue
            if len(values) != len(headers):
                raise ValueError(f"Malformed Markdown table under {heading}: {table_line}")
            rows.append(dict(zip(headers, values)))
        tables.append(rows)
    if not tables:
        raise ValueError(f"Markdown tables not found under {heading}")
    return tables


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
    frequency_config = acmg_config["population_frequency"]
    clinvar_af_rows = [
        [field, acmg_row.get(field) or "Not available"]
        for field in frequency_config["clinvar_info_fields"]
    ]
    gnomad_af_rows = [
        [
            dataset,
            acmg_row.get(f"gnomad_{dataset}_found") or "0",
            acmg_row.get(f"gnomad_{dataset}_AF") or "Not available",
            acmg_row.get(f"gnomad_{dataset}_grpmax") or "Not available",
            acmg_row.get(f"gnomad_{dataset}_AF_grpmax") or "Not available",
            acmg_row.get(f"gnomad_{dataset}_nhomalt") or "Not available",
            acmg_row.get(f"gnomad_{dataset}_FILTER") or "Not available",
        ]
        for dataset in ("exomes", "genomes")
    ]
    selected_af_rows = [
        ["Selected source", acmg_row.get("population_AF_source") or "Not available"],
        ["Selected AF", acmg_row.get("AF_max") or "Not available"],
    ]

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
            _section(
                "gnomAD v4.1.1 population frequencies",
                _table(
                    [
                        "Dataset",
                        "Exact allele found",
                        "AF",
                        "grpmax",
                        "AF_grpmax",
                        "nhomalt",
                        "FILTER",
                    ],
                    gnomad_af_rows,
                ),
                "AF_grpmax is the release's highest-population AF field.",
            ),
            _section(
                "ClinVar INFO fallback frequencies",
                _table(["INFO field", "AF"], clinvar_af_rows),
            ),
            _section(
                "AF used for ACMG",
                _table(["Selection", "Value"], selected_af_rows),
            ),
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
    test_rows = [row for row in acmg_rows if row["split"] == "test"]
    non_vus = {config["acmg"]["tier_names"][key] for key in NON_VUS_KEYS}

    def format_count(rows: list[dict[str, str]], predicate) -> str:
        count = sum(predicate(row) for row in rows)
        return f"{count} / {len(rows)} ({100 * count / len(rows):.4f}%)" if rows else "0 / 0 (NA)"

    definitions = (
        ("Any predictor score", lambda row: row["predictor_score_available"] == "1"),
        ("M6 model call", lambda row: bool(row["M6_without_ClinVar_probability"])),
        ("ACMG tier assigned, including VUS", lambda row: bool(row["tier"])),
        ("ACMG non-VUS", lambda row: row["tier"] in non_vus),
    )
    return [
        [
            label,
            format_count(acmg_rows, predicate),
            format_count(test_rows, predicate),
        ]
        for label, predicate in definitions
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
        if row["Model"].startswith("M6 ")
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
    overall_rows = _format_ci_rows(overall_rows, {3, 5, 7})
    uplift_rows = _format_ci_rows(uplift_rows, {3, 5})
    group_rows = _format_ci_rows(group_rows, {3, 5, 7})
    phase4_rows = _format_ci_rows(phase4_rows, {3, 5, 7})
    return overall_rows, uplift_rows, group_rows, phase4_rows


def _find_row(rows: list[dict[str, str]], **match: str) -> dict[str, str]:
    for row in rows:
        if all(row.get(key) == value for key, value in match.items()):
            return row
    raise ValueError(f"Report row not found: {match}")


def _ci_bounds(value: str) -> tuple[float, float] | None:
    normalized = _format_ci(value)
    match = re.fullmatch(r"\[\s*(-?\d+(?:\.\d+)?)\s*,\s*(-?\d+(?:\.\d+)?)\s*\]", normalized)
    return (float(match.group(1)), float(match.group(2))) if match else None


def _acmg_context(phase4_text: str) -> tuple[str, str, str]:
    group_tables = _markdown_tables(phase4_text, "## Within-group non-VUS metrics")
    group_counts = group_tables[0]
    group_metrics = group_tables[1]
    lof = _find_row(group_metrics, **{"Model group": "loss_of_function"})
    missense_counts = _find_row(group_counts, **{"Model group": "missense"})
    splice_counts = _find_row(group_counts, **{"Model group": "splice_altering"})
    missense_metrics = _find_row(group_metrics, **{"Model group": "missense"})
    splice_metrics = _find_row(group_metrics, **{"Model group": "splice_altering"})
    tier_tables = _markdown_tables(phase4_text, "## Tier counts by modeling group")
    tier_rows = tier_tables[0]

    def pathogenic_tier_calls(group: str) -> int:
        return sum(
            int(row["Records"])
            for row in tier_rows
            if row["Model group"] == group
            and row["Tier"] in {"Pathogenic", "Likely pathogenic"}
        )

    def metrics_for(row: dict[str, str], prefix: str) -> str:
        return "; ".join(
            f"{metric}: {_format_ci(row[f'{prefix} {metric} (95% CI)'])}"
            for metric in ("accuracy", "sensitivity", "specificity")
        )

    missense_sensitivity = _format_ci(
        missense_metrics["ACMG sensitivity (95% CI)"]
    )
    splice_sensitivity = _format_ci(splice_metrics["ACMG sensitivity (95% CI)"])
    details = (
        f"Within loss_of_function, ACMG {metrics_for(lof, 'ACMG')}; "
        f"class-only {metrics_for(lof, 'Class-only')}. "
        f"Missense test counts were {missense_counts['Pathogenic']} pathogenic and "
        f"{missense_counts['Benign']} benign labels, with {pathogenic_tier_calls('missense')} "
        f"Pathogenic/Likely pathogenic ACMG calls and sensitivity {missense_sensitivity}. "
        f"Splice-altering counts were {splice_counts['Pathogenic']} pathogenic and "
        f"{splice_counts['Benign']} benign labels, with {pathogenic_tier_calls('splice_altering')} "
        f"Pathogenic/Likely pathogenic ACMG calls and sensitivity {splice_sensitivity}."
    )

    evidence_usage = re.search(
        r"PM2 was applied because .*?(?:all configured AF fields were absent|"
        r"No selected AF was available) for ([^\n]+)\.",
        phase4_text,
    )
    if not evidence_usage:
        raise ValueError("PM2 usage share is missing from phase4_acmg.md")
    queue = re.search(
        r"- Queue size: (\d+ / \d+ records \([\d.]+%\))\.",
        phase4_text,
    )
    if not queue:
        raise ValueError("Review queue size is missing from phase4_acmg.md")
    pm2_share = evidence_usage.group(1)
    queue_size = queue.group(1)
    return details, pm2_share, queue_size


def _limitations_html(m9_text: str, phase4_text: str) -> str:
    rows = _markdown_table(m9_text, "## Overall held-out test metrics")
    baseline = _find_row(rows, Model="Class-only baseline", View="all_labelled")
    weighted = _find_row(rows, Model="Task 9 weighted all", View="scored_only")
    m6 = _find_row(rows, Model="M6 (i) with router", View="scored_only")
    weighted_missense = _find_row(
        _markdown_table(m9_text, "## Within-group scored-only test metrics"),
        **{"Model group": "missense", "Model": "Task 9 weighted all"},
    )
    no_clinvar_missense = _find_row(
        _markdown_table(m9_text, "## Within-group scored-only test metrics"),
        **{"Model group": "missense", "Model": "Task 9 weighted no ClinVar"},
    )
    group_counts = _markdown_tables(
        phase4_text, "## Within-group non-VUS metrics"
    )[0]
    missense_counts = _find_row(group_counts, **{"Model group": "missense"})
    splice_counts = _find_row(group_counts, **{"Model group": "splice_altering"})
    bounds_overlap = all(
        (lambda a, b: a is not None and b is not None and max(a[0], b[0]) <= min(a[1], b[1]))(
            _ci_bounds(m6[f"{metric} 95% CI"]),
            _ci_bounds(weighted[f"{metric} 95% CI"]),
        )
        for metric in ("MCC", "AUC")
    )
    difference = {
        metric: float(weighted_missense[metric]) - float(no_clinvar_missense[metric])
        for metric in ("Accuracy", "MCC", "AUC")
    }
    items = [
        f"The class-only baseline MCC is {baseline['MCC']} "
        f"({_format_ci(baseline['MCC 95% CI'])}).",
        (
            "Scored-only M6 (i) and Task 9 weighted-all intervals overlap for MCC and AUC; "
            "they are not significantly different by the reported intervals, and the reports "
            "do not include a direct pairwise significance test."
            if bounds_overlap
            else "The scored-only M6 (i) and Task 9 weighted-all intervals do not overlap for both MCC and AUC."
        ),
        (
            "In the missense group, Task 9 weighted-all minus weighted-no-ClinVar differences "
            f"were accuracy {difference['Accuracy']:.4f}, MCC {difference['MCC']:.4f}, "
            f"and AUC {difference['AUC']:.4f}; the difference is consistent with circularity "
            "from ClinVar-dependent predictors, not a causal estimate."
        ),
        f"The test split contains {baseline['Test labelled']} labelled records; positive-label counts are "
        f"{missense_counts['Pathogenic']} for missense and {splice_counts['Pathogenic']} for splice-altering variants.",
        "ClinVar-trained predictors introduce circularity; the VariationID time split is a proxy for temporal separation, not an independent prospective cohort.",
        "Coverage is limited to chr22 and hg38; VEP, liftover, multi-chromosome runs, and the LLM agent are not built.",
        "Tiny and prior-only groups have limited metric support.",
        "PVS1 is automatic and not gene-checked; gnomAD absence means not observed and is not proof of rarity in every population; predictor annotations use dbNSFP 4.2a.",
    ]
    return "<ul>" + "".join(f"<li>{_display(item)}</li>" for item in items) + "</ul>"


def render_cohort_report(
    acmg_rows: list[dict[str, str]],
    feature_rows: list[dict[str, str]],
    config: dict,
    chrom: str,
    risk_coverage_svg: str = "",
    risk_coverage_tsv: str | Path | None = None,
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
        ["Coverage definition", "All records", "Test split only"],
        _coverage_rows(acmg_rows, config),
    )
    risk_coverage_section = ""
    if risk_coverage_svg and risk_coverage_tsv is not None:
        risk_rows = _read_tsv(risk_coverage_tsv)
        unique_curves = {}
        for row in risk_rows:
            unique_curves.setdefault(
                (row["model"], row["view"], row["subset"]), row
            )
        risk_table = _table(
            [
                "Model",
                "Curve definition",
                "Subset",
                "Model-native answers / test",
                "Model-native coverage",
                "AURC",
                "AURC 95% CI",
                "Risk at coverage 1",
            ],
            [
                [
                    row["model"],
                    row["view"].replace("_", "-"),
                    row["subset"],
                    f"{row['answered_records']} / {row['test_records']}",
                    f"{100 * float(row['native_coverage']):.4f}%",
                    row["aurc"],
                    row["aurc_ci95"],
                    row["full_coverage_risk"],
                ]
                for row in unique_curves.values()
            ],
        )
        risk_coverage_section = _section(
            "Test-set risk-coverage curves",
            "<figure><figcaption>Coverage is the share of test records answered, "
            "ranked from highest calibrated confidence. Risk is the error rate "
            "among answered records. Formula: AURC = sum_i [(c_i - c_{i-1}) * "
            "(r_i + r_{i-1}) / 2], with c_0 = r_0 = 0 and points grouped by tied "
            "confidence. Covered-set coverage is normalized within the records "
            "answered by the model. All-labelled coverage is normalized over every "
            "labelled test record; M6-unanswered records use router-group TRAIN "
            "prevalence. The class-only baseline answers all records, so its two "
            "views coincide.</figcaption>"
            + risk_coverage_svg
            + "</figure>"
            + risk_table,
            "M6 (iii) answers only covered non-prior-only records; the class-only "
            "baseline answers every labelled test record.",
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
    acmg_details, pm2_share, queue_size = _acmg_context(phase4_text)
    phase4_overall = _markdown_table(
        phase4_text, "## Evidence-based coverage and classification"
    )
    acmg_overall = _find_row(phase4_overall, Method="ACMG")
    class_only_overall = _find_row(phase4_overall, Method="Class-only baseline")
    acmg_comparison = (
        "ACMG is not consistently better than the class-only baseline: overall "
        f"sensitivity is {acmg_overall['Sensitivity']} "
        f"({_format_ci(acmg_overall['Sensitivity 95% CI'])}) versus "
        f"{class_only_overall['Sensitivity']} "
        f"({_format_ci(class_only_overall['Sensitivity 95% CI'])}), while specificity is "
        f"{acmg_overall['Specificity']} "
        f"({_format_ci(acmg_overall['Specificity 95% CI'])}) versus "
        f"{class_only_overall['Specificity']} "
        f"({_format_ci(class_only_overall['Specificity 95% CI'])})."
    )
    non_vus_line = next(
        line.strip("- ").rstrip(".")
        for line in phase4_text.splitlines()
        if line.startswith("- Non-VUS share:")
    )
    non_vus_line = re.sub(
        r"95% CI\s*\[([-\d.]+),\s*([-\d.]+)\]",
        r"95% CI [\1, \2]",
        non_vus_line,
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
                "Each cell gives covered records / records in that split (percent). "
                "For M6 model call and ACMG non-VUS, the all-records column includes "
                "training records (in-sample) and is not for evaluation.",
            ),
            risk_coverage_section,
            _section(
                "M9 overall test metrics",
                overall_table,
                "Values and 95% CIs are read from phase3_m9_metrics.md.",
            ),
            _section(
                "Uplift over class-only baseline",
                uplift_table,
                "Paired deltas and 95% CIs are read from phase3_m9_metrics.md. "
                "The weighted baselines are in that report; their negative all-labelled "
                "deltas result from counting unscored records as not covered.",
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
                )
                + f"<p>{_display(acmg_comparison)}</p>"
                + f"<p>{_display(acmg_details)}</p>"
                + f"<p>PM2 absent-AF usage: {_display(pm2_share)}.</p>"
                + f"<p>High-priority review queue: {_display(queue_size)}.</p>",
                f"Evidence-based coverage: {non_vus_line}. Metrics and 95% CIs are read from "
                "phase4_acmg.md.",
            ),
            _section("Limitations", _limitations_html(m9_text, phase4_text)),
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

    cohort_html = render_cohort_report(
        acmg_rows,
        feature_rows,
        config,
        chrom,
        risk_coverage_svg=Path(inputs["risk_coverage_svg"]).read_text(
            encoding="utf-8"
        ),
        risk_coverage_tsv=inputs["risk_coverage_tsv"],
    )
    cohort_path = output_dir / "cohort.html"
    cohort_path.write_text(cohort_html, encoding="utf-8")
    (REPO_ROOT / "reports" / f"cohort_chr{chrom}.html").write_text(
        cohort_html, encoding="utf-8"
    )
    build_evaluation_summary(config, chrom, acmg_rows, feature_rows)
    build_gnomad_comparison()
    print(
        f"report variants={len(index_rows)}; cohort={cohort_path}; "
        f"summary=reports/evaluation_summary.md"
    )
    return {
        "cohort_report": str(cohort_path),
        "variant_report_index": str(output_dir / "variants" / "index.tsv"),
    }
