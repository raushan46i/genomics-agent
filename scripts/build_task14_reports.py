from __future__ import annotations

import csv
import gzip
import hashlib
import html
import re
from collections import Counter, defaultdict
from pathlib import Path

import joblib
import numpy as np
import yaml

from core import registry
from core.m5_model import _number, model_group
from core.m6_model import _features


REPO_ROOT = Path(__file__).resolve().parents[1]
NONCODING_CLASSES = {"intronic", "intergenic", "utr_ncrna"}
RISK_COLUMNS = (
    "model",
    "view",
    "subset",
    "test_records",
    "answered_records",
    "native_coverage",
    "curve_population_records",
    "rank_group",
    "curve_coverage",
    "risk",
    "aurc",
    "aurc_ci95",
    "overall_error_rate",
    "full_coverage_risk",
)


def read_tsv(path: str | Path) -> list[dict[str, str]]:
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
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def _markdown_table(headers: list[str], rows: list[list[object]]) -> list[str]:
    result = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join("---" for _ in headers) + " |",
    ]
    result.extend("| " + " | ".join(str(value) for value in row) + " |" for row in rows)
    return result


def _read_markdown_table(text: str, heading: str) -> list[dict[str, str]]:
    if heading not in text:
        raise ValueError(f"Report section not found: {heading}")
    lines = []
    started = False
    for line in text.split(heading, 1)[1].splitlines():
        if line.startswith("|"):
            started = True
            lines.append(line.strip())
        elif started:
            break
    if len(lines) < 2:
        raise ValueError(f"Markdown table not found under {heading}")
    headers = [value.strip() for value in lines[0].strip("|").split("|")]
    rows = []
    for line in lines[1:]:
        values = [value.strip() for value in line.strip("|").split("|")]
        if all(set(value) <= {"-", ":"} for value in values):
            continue
        if len(values) != len(headers):
            raise ValueError(f"Malformed Markdown table under {heading}: {line}")
        rows.append(dict(zip(headers, values)))
    return rows


def _variant_type(row: dict[str, str]) -> str:
    ref, alt = row.get("ref", ""), row.get("alt", "")
    if not alt or alt == ".":
        return "no_alt"
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) != len(alt):
        return "indel"
    return "mnv"


def scope_eligible(
    row: dict[str, str],
    scope: dict,
    source_rows: dict[str, dict[str, str]] | None = None,
) -> bool:
    allowed_types = scope.get("variant_types", [])
    if allowed_types and _variant_type(row) not in allowed_types:
        return False
    router_classes = scope.get("router_classes", [])
    if router_classes and row.get("router_class", "") not in router_classes:
        return False
    source_dtype = scope.get("source_dtype")
    if source_dtype:
        source_row = (source_rows or {}).get(source_dtype, {}).get(
            row.get("VariationID", "")
        )
        if source_row is None:
            return False
        field = scope["eligibility_field"]
        if source_row.get(field, "") not in scope.get("eligible_values", []):
            return False
    return True


def _predictor_scopes() -> list[tuple[str, str, dict]]:
    tools = registry.load_all(REPO_ROOT / "tools")
    scopes = []
    for tool_name, meta in sorted(tools.items()):
        for predictor_name, scope in sorted(meta.get("scope", {}).get("predictors", {}).items()):
            scopes.append((tool_name, predictor_name, scope))
    return scopes


def _score_columns() -> list[str]:
    columns = []
    for _tool, _predictor, scope in _predictor_scopes():
        column = scope["feature_column"]
        if column not in columns:
            columns.append(column)
    return columns


def _is_scored(row: dict[str, str], columns: list[str]) -> bool:
    return any(_number(row.get(column)) is not None for column in columns)


def _class_only_scores(
    feature_rows: list[dict[str, str]],
    test_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    class_counts: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    for row in feature_rows:
        if row.get("split") == "train" and row.get("label_broad") in {"0", "1"}:
            class_counts[model_group(row["router_class"])][int(row["label_broad"])] += 1
    rates = {
        group: counts[1] / sum(counts) if sum(counts) else 0.0
        for group, counts in class_counts.items()
    }
    return [
        {
            "label": int(row["label_broad"]),
            "probability": rates.get(model_group(row["router_class"]), 0.0),
            "prediction": int(rates.get(model_group(row["router_class"]), 0.0) > 0.5),
            "answered": True,
        }
        for row in test_rows
    ]


def _m6_scores(
    feature_rows: list[dict[str, str]],
    test_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    artifact_path = REPO_ROOT / "models" / "m6_without_clinvar.joblib"
    if not artifact_path.is_file():
        raise FileNotFoundError(f"Saved M6 (iii) model not found: {artifact_path}")
    artifact = joblib.load(artifact_path)
    predictor_names = set(artifact["predictor_names"])
    router_categories = artifact["router_categories"]
    active_groups = set(router_categories)
    active_indices = [
        index
        for index, row in enumerate(test_rows)
        if model_group(row["router_class"]) in active_groups
    ]
    probabilities: dict[int, float] = {}
    if active_indices:
        active_rows = [test_rows[index] for index in active_indices]
        frame = _features(
            active_rows,
            predictor_names,
            artifact["include_router"],
            router_categories,
        )
        raw = artifact["estimator"].predict_proba(frame)[:, 1]
        calibrated = artifact["isotonic"].predict(raw)
        probabilities = {
            index: float(value) for index, value in zip(active_indices, calibrated)
        }

    answer_columns = [f"cal_{name}" for name in predictor_names]
    answer_rows = []
    for index, row in enumerate(test_rows):
        probability = probabilities.get(index)
        answered = (
            probability is not None
            and any(_number(row.get(column)) is not None for column in answer_columns)
        )
        threshold = artifact["threshold"]
        answer_rows.append(
            {
                "label": int(row["label_broad"]),
                "probability": probability,
                "prediction": (
                    int(probability >= threshold)
                    if answered and threshold is not None
                    else None
                ),
                "answered": bool(answered),
            }
        )
    return answer_rows


def _risk_blocks(records: list[dict[str, object]]) -> tuple[list[float], np.ndarray, np.ndarray]:
    if any(
        not record["answered"]
        or record["probability"] is None
        or record["prediction"] is None
        for record in records
    ):
        raise ValueError("Risk-coverage input must contain predictions for every record")
    confidence_groups: dict[float, list[int]] = defaultdict(list)
    for index, record in enumerate(records):
        probability = float(record["probability"])
        confidence_groups[max(probability, 1.0 - probability)].append(index)
    confidences = sorted(confidence_groups, reverse=True)
    labels = np.asarray([int(record["label"]) for record in records], dtype=np.int8)
    predictions = np.asarray(
        [int(record["prediction"]) for record in records], dtype=np.int8
    )
    block_ids = np.empty(len(records), dtype=np.int64)
    for block_id, confidence in enumerate(confidences):
        block_ids[confidence_groups[confidence]] = block_id
    errors = (labels != predictions).astype(np.int64)
    return confidences, block_ids, errors


def _curve_from_counts(
    block_counts: np.ndarray,
    block_errors: np.ndarray,
    test_records: int,
) -> tuple[list[tuple[int, float, float]], float]:
    cumulative = np.cumsum(block_counts)
    cumulative_errors = np.cumsum(block_errors)
    points = []
    previous_coverage = 0.0
    previous_risk = 0.0
    area = 0.0
    for rank_group, (count, error_count, total, errors) in enumerate(
        zip(block_counts, block_errors, cumulative, cumulative_errors), 1
    ):
        if count == 0:
            continue
        coverage = float(total) / test_records
        risk = float(errors) / total
        area += (coverage - previous_coverage) * (risk + previous_risk) / 2.0
        points.append((rank_group, coverage, risk))
        previous_coverage = coverage
        previous_risk = risk
    return points, area


def risk_curve(
    records: list[dict[str, object]],
    seed: int,
    replicates: int,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    if not records:
        raise ValueError("Risk-coverage curve requires at least one test record")
    confidences, block_ids, errors = _risk_blocks(records)
    test_records = len(records)
    block_counts = np.bincount(block_ids, minlength=len(confidences))
    block_errors = np.bincount(
        block_ids, weights=errors, minlength=len(confidences)
    ).astype(np.int64)
    points, aurc = _curve_from_counts(block_counts, block_errors, test_records)
    coverages = [coverage for _rank, coverage, _risk in points]
    overall_error_rate = float(errors.sum()) / test_records
    if any(right < left for left, right in zip(coverages, coverages[1:])):
        raise ValueError("Risk-coverage curve is not monotone in coverage")
    if not coverages or not np.isclose(coverages[-1], 1.0):
        raise ValueError("Risk-coverage curve does not end at coverage 1")
    if not np.isclose(points[-1][2], overall_error_rate):
        raise ValueError(
            "Risk at coverage 1 does not equal the overall prediction error rate"
        )

    labels = np.asarray([int(row["label"]) for row in records], dtype=np.int8)
    classes = [np.flatnonzero(labels == label) for label in (0, 1)]
    if any(len(indices) == 0 for indices in classes):
        raise ValueError("Risk-coverage bootstrap requires both test label classes")
    rng = np.random.default_rng(seed)
    bootstrap_aurc = []
    for _ in range(replicates):
        sample = np.concatenate(
            [rng.choice(indices, size=len(indices), replace=True) for indices in classes]
        )
        counts = np.bincount(
            block_ids[sample], minlength=len(confidences)
        )
        sampled_errors = np.bincount(
            block_ids[sample],
            weights=errors[sample],
            minlength=len(confidences),
        ).astype(np.int64)
        _sample_points, sample_area = _curve_from_counts(
            counts, sampled_errors, len(sample)
        )
        bootstrap_aurc.append(sample_area)
    low, high = np.quantile(bootstrap_aurc, [0.025, 0.975])
    summary = {
        "test_records": str(test_records),
        "answered_records": str(test_records),
        "native_coverage": "1.00000000",
        "curve_population_records": str(test_records),
        "aurc": f"{aurc:.8f}",
        "aurc_ci95": f"[{low:.8f}, {high:.8f}]",
        "overall_error_rate": f"{overall_error_rate:.8f}",
        "full_coverage_risk": f"{points[-1][2]:.8f}",
    }
    curve_rows = [
        {
            "rank_group": "0",
            "curve_coverage": "0.00000000",
            "risk": "0.00000000",
        }
    ]
    curve_rows.extend(
        {
            "rank_group": str(rank),
            "curve_coverage": f"{coverage:.8f}",
            "risk": f"{risk:.8f}",
        }
        for rank, coverage, risk in points
    )
    return curve_rows, summary


def _all_labelled_scores(
    model_predictions: list[dict[str, object]],
    class_prior_predictions: list[dict[str, object]],
) -> list[dict[str, object]]:
    if len(model_predictions) != len(class_prior_predictions):
        raise ValueError("Model and class-prior predictions must align")
    combined = []
    for model_row, prior_row in zip(model_predictions, class_prior_predictions):
        if model_row["label"] != prior_row["label"]:
            raise ValueError("Model and class-prior labels must align")
        if model_row["answered"]:
            combined.append(model_row)
        else:
            combined.append(
                {
                    **prior_row,
                    "label": model_row["label"],
                    "answered": True,
                }
            )
    return combined


def _bootstrap_seed(seed: int, key: str) -> int:
    digest = hashlib.sha256(key.encode("utf-8")).digest()
    return (seed + int.from_bytes(digest[:4], "big")) % (2**32)


def _make_risk_reports(
    feature_rows: list[dict[str, str]],
    config: dict,
    tsv_path: Path,
    svg_path: Path,
) -> dict[str, dict[str, str]]:
    test_rows = [
        row for row in feature_rows
        if row.get("split") == "test" and row.get("label_broad") in {"0", "1"}
    ]
    class_predictions = _class_only_scores(feature_rows, test_rows)
    m6_predictions = _m6_scores(feature_rows, test_rows)
    if len(class_predictions) != len(m6_predictions):
        raise ValueError("M6 and class-only predictions must align to the test rows")
    subsets = {
        "overall": list(range(len(test_rows))),
        "missense": [
            index for index, row in enumerate(test_rows)
            if row["router_class"] == "missense"
        ],
        "loss_of_function": [
            index for index, row in enumerate(test_rows)
            if row["router_class"] == "loss_of_function"
        ],
    }
    all_labelled_m6 = _all_labelled_scores(m6_predictions, class_predictions)
    base_seed = int(config["acmg"]["bootstrap"]["seed"])
    replicates = int(config["acmg"]["bootstrap"]["replicates"])
    table_rows = []
    summaries = {}
    plotted_curves = []
    for subset, indices in subsets.items():
        native_m6_coverage = sum(
            bool(m6_predictions[index]["answered"]) for index in indices
        )
        for model_name, view, predictions in (
            (
                "M6 (iii) without ClinVar predictors",
                "covered_set",
                m6_predictions,
            ),
            (
                "M6 (iii) without ClinVar predictors",
                "all_labelled",
                all_labelled_m6,
            ),
            ("Class-only baseline", "covered_set", class_predictions),
            ("Class-only baseline", "all_labelled", class_predictions),
        ):
            key = f"{model_name}|{subset}|{view}"
            selected = [predictions[index] for index in indices]
            records = (
                [row for row in selected if row["answered"]]
                if view == "covered_set" and model_name.startswith("M6 ")
                else selected
            )
            seed_key = (
                f"{model_name}|{subset}"
                if model_name == "Class-only baseline"
                else key
            )
            points, summary = risk_curve(
                records,
                _bootstrap_seed(base_seed, seed_key),
                replicates,
            )
            native_answered_records = (
                native_m6_coverage
                if model_name.startswith("M6 ")
                else len(indices)
            )
            summary.update(
                {
                    "model": model_name,
                    "view": view,
                    "subset": subset,
                    "test_records": str(len(indices)),
                    "answered_records": str(native_answered_records),
                    "native_coverage": (
                        f"{native_answered_records / len(indices):.8f}"
                    ),
                    "curve_population_records": str(len(records)),
                }
            )
            summaries[key] = summary
            for point in points:
                table_rows.append(
                    {
                        "model": model_name,
                        "subset": subset,
                        **summary,
                        **point,
                    }
                )
            plotted_curves.append({"key": key, "summary": summary, "points": points})
    _write_tsv(tsv_path, RISK_COLUMNS, table_rows)
    _write_svg(svg_path, plotted_curves)
    report_dir = REPO_ROOT / "reports"
    report_dir.mkdir(parents=True, exist_ok=True)
    report_tsv = report_dir / "risk_coverage.tsv"
    report_svg = report_dir / "risk_coverage.svg"
    _write_tsv(report_tsv, RISK_COLUMNS, table_rows)
    report_svg.write_text(svg_path.read_text(encoding="utf-8"), encoding="utf-8")
    return summaries


def _write_svg(path: Path, curves: list[dict[str, object]]) -> None:
    width, height = 1400, 740
    left, top, plot_width, plot_height = 85, 50, 1200, 530
    colors = (
        "#1f77b4", "#4c78a8", "#555555", "#888888",
        "#d62728", "#e45756", "#2ca02c", "#54a24b",
        "#9467bd", "#b279a2", "#ff9da6", "#9d755d",
    )

    def x_position(value: float) -> float:
        return left + value * plot_width

    def y_position(value: float) -> float:
        return top + (1.0 - value) * plot_height

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'role="img" aria-labelledby="risk-title risk-desc">',
        "<title id=\"risk-title\">Test split risk-coverage curves</title>",
        "<desc id=\"risk-desc\">Covered-set and all-labelled M6 model iii and "
        "class-only risk-coverage curves, overall, missense, and loss-of-function.</desc>",
        '<rect width="100%" height="100%" fill="white"/>',
    ]
    for tick in range(0, 11, 2):
        value = tick / 10
        y = y_position(value)
        parts.append(
            f'<line x1="{left}" y1="{y:.2f}" x2="{left + plot_width}" '
            f'y2="{y:.2f}" stroke="#dddddd"/>'
        )
        parts.append(
            f'<text x="{left - 12}" y="{y + 5:.2f}" text-anchor="end" '
            f'font-size="14">{value:.1f}</text>'
        )
        x = x_position(value)
        parts.append(
            f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" '
            f'y2="{top + plot_height}" stroke="#eeeeee"/>'
        )
        parts.append(
            f'<text x="{x:.2f}" y="{top + plot_height + 25}" '
            f'text-anchor="middle" font-size="14">{value:.1f}</text>'
        )
    parts.extend(
        (
            f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" '
            f'y2="{top + plot_height}" stroke="#222"/>',
            f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" '
            f'stroke="#222"/>',
            f'<text x="{left + plot_width / 2}" y="{height - 20}" '
            'text-anchor="middle" font-size="17">Coverage (fraction within the defined population)</text>',
            f'<text x="22" y="{top + plot_height / 2}" transform="rotate(-90 22 '
            f'{top + plot_height / 2})" text-anchor="middle" font-size="17">Risk (error rate)</text>',
        )
    )
    legend_y = top + plot_height + 68
    for index, curve in enumerate(curves):
        color = colors[index % len(colors)]
        summary = curve["summary"]
        model_label = (
            "M6 (iii)"
            if summary["model"].startswith("M6 ")
            else "Class-only"
        )
        view_label = (
            "covered-set" if summary["view"] == "covered_set" else "all-labelled"
        )
        label = f"{model_label} | {view_label} | {summary['subset']}"
        coordinates = " ".join(
            f"{x_position(float(point['curve_coverage'])):.2f},"
            f"{y_position(float(point['risk'])):.2f}"
            for point in curve["points"]
        )
        parts.append(
            f'<polyline points="{coordinates}" fill="none" stroke="{color}" '
            'stroke-width="2.1" stroke-linejoin="round"/>'
        )
        column = index // 3
        row = index % 3
        y = legend_y + row * 22
        x = left + column * 320
        parts.append(
            f'<line x1="{x}" y1="{y - 4}" x2="{x + 25}" y2="{y - 4}" '
            f'stroke="{color}" stroke-width="3"/>'
        )
        parts.append(
            f'<text x="{x + 32}" y="{y}" font-size="12">{html.escape(label)}</text>'
        )
    parts.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(parts) + "\n", encoding="utf-8")


def _read_raw_records(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with path.open("rb") as handle:
        prefix = handle.read(4)
    encoding = "utf-16" if prefix.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
    records = []
    with opener(path, "rt", encoding=encoding) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed ClinVar VCF record: {line.rstrip()}")
            info = {}
            for entry in fields[7].split(";"):
                key, separator, value = entry.partition("=")
                if separator:
                    info[key] = value
                elif key:
                    info[key] = ""
            records.append(
                {
                    "VariationID": fields[2],
                    "chrom": fields[0],
                    "pos": fields[1],
                    "ref": fields[3],
                    "alt": fields[4],
                    **info,
                }
            )
    return records


def _mc_terms(value: str) -> list[str]:
    terms = []
    for entry in value.split(","):
        entry = entry.strip()
        if entry:
            terms.append(entry.rsplit("|", 1)[-1])
    return terms


def _router_value(variation_id: str, feature_by_id: dict[str, dict[str, str]]) -> str:
    row = feature_by_id.get(variation_id)
    if row is None:
        return "not in feature table"
    return row.get("router_class", "") or "blank in feature table"


def _counts_for_field(
    records: list[dict[str, str]],
    strict_ids: set[str],
    field: str,
    feature_by_id: dict[str, dict[str, str]],
) -> tuple[Counter, Counter]:
    full = Counter()
    strict = Counter()
    for record in records:
        if field == "router_class":
            value = _router_value(record["VariationID"], feature_by_id)
        else:
            value = record.get(field, "") or "<missing>"
        full[value] += 1
        if record["VariationID"] in strict_ids:
            strict[value] += 1
    return strict, full


def _term_counts(
    records: list[dict[str, str]],
    strict_ids: set[str],
) -> tuple[Counter, Counter, Counter, Counter]:
    strict_first, full_first = Counter(), Counter()
    strict_any, full_any = Counter(), Counter()
    for record in records:
        terms = _mc_terms(record.get("MC", ""))
        first = terms[0] if terms else "<missing>"
        full_first[first] += 1
        full_any.update(set(terms))
        if record["VariationID"] in strict_ids:
            strict_first[first] += 1
            strict_any.update(set(terms))
    return strict_first, full_first, strict_any, full_any


def _pct(count: int, total: int) -> str:
    return f"{100 * count / total:.4f}%" if total else "NA"


def _format_count(count: int, total: int) -> str:
    return f"{count} ({_pct(count, total)})"


def _dataset_audit(
    raw_records: list[dict[str, str]],
    strict_ids: set[str],
    feature_by_id: dict[str, dict[str, str]],
    destination: Path,
) -> None:
    strict_total, full_total = len(strict_ids), len(raw_records)
    lines = [
        "# Dataset audit: strict labelled set and full ClinVar chr22",
        "",
        f"The strict set contains {strict_total} records with exact `Pathogenic` or "
        f"`Benign` labels. The full ClinVar chr22 file contains {full_total} records. "
        "The router class is joined from the feature table by VariationID; records "
        "without a feature-table row or router class are shown explicitly.",
        "",
        "## CLNVC, review status, CLNSIG, and router class",
        "",
    ]
    fields = (
        ("CLNVC", "CLNVC"),
        ("review status", "CLNREVSTAT"),
        ("CLNSIG", "CLNSIG"),
        ("router class", "router_class"),
    )
    for title, field in fields:
        strict_counts, full_counts = _counts_for_field(
            raw_records, strict_ids, field, feature_by_id
        )
        values = sorted(
            set(strict_counts) | set(full_counts),
            key=lambda value: (-full_counts[value], value),
        )
        rows = [
            [
                value,
                _format_count(strict_counts[value], strict_total),
                _format_count(full_counts[value], full_total),
            ]
            for value in values
        ]
        lines.extend(
            [
                f"### {title}",
                "",
                *_markdown_table(
                    ["Value", "Strict set count (share)", "Full file count (share)"],
                    rows,
                ),
                "",
            ]
        )
    strict_first, full_first, strict_any, full_any = _term_counts(
        raw_records, strict_ids
    )
    for title, strict_counts, full_counts, note in (
        (
            "ClinVar MC first consequence term",
            strict_first,
            full_first,
            "Each record contributes its first comma-separated MC consequence term.",
        ),
        (
            "ClinVar MC any consequence term",
            strict_any,
            full_any,
            "A record can contribute to multiple terms, so these counts overlap.",
        ),
    ):
        values = sorted(
            set(strict_counts) | set(full_counts),
            key=lambda value: (-full_counts[value], value),
        )
        rows = [
            [
                value,
                _format_count(strict_counts[value], strict_total),
                _format_count(full_counts[value], full_total),
            ]
            for value in values
        ]
        lines.extend(
            [
                f"### {title}",
                "",
                note,
                "",
                *_markdown_table(
                    ["Term", "Strict set count (share)", "Full file count (share)"],
                    rows,
                ),
                "",
            ]
        )

    strict_router = Counter(
        _router_value(record["VariationID"], feature_by_id)
        for record in raw_records
        if record["VariationID"] in strict_ids
    )
    strict_any_term = {
        record["VariationID"]: set(_mc_terms(record.get("MC", "")))
        for record in raw_records
        if record["VariationID"] in strict_ids
    }
    intronic_terms = sum(
        "intron_variant" in terms for terms in strict_any_term.values()
    )
    intergenic_terms = sum(
        bool({"intergenic_region", "intergenic_variant"} & terms)
        for terms in strict_any_term.values()
    )
    ncrna_intronic = sum(
        bool(
            {"non_coding_transcript_variant", "non_coding_transcript_exon_variant"}
            & terms
        )
        and "intron_variant" in terms
        for terms in strict_any_term.values()
    )
    missense_terms = sum(
        "missense_variant" in terms for terms in strict_any_term.values()
    )
    exonic_terms = sum(
        "exonic_variant" in terms for terms in strict_any_term.values()
    )
    synopsis_rows = [
        [
            "Intronic",
            "57.1%",
            f"{strict_router['intronic']} ({_pct(strict_router['intronic'], strict_total)})",
            f"{intronic_terms} ({_pct(intronic_terms, strict_total)}) with MC `intron_variant`",
            "No",
        ],
        [
            "Intergenic",
            "27.3%",
            f"{strict_router['intergenic']} ({_pct(strict_router['intergenic'], strict_total)})",
            f"{intergenic_terms} ({_pct(intergenic_terms, strict_total)}) with MC intergenic terms",
            "No",
        ],
        [
            "ncRNA-intronic",
            "11.9%",
            f"{strict_router['utr_ncrna']} ({_pct(strict_router['utr_ncrna'], strict_total)}) in router `utr_ncrna`",
            f"{ncrna_intronic} ({_pct(ncrna_intronic, strict_total)}) with both MC non-coding and intronic terms",
            "No",
        ],
        [
            "Exonic",
            "2.58%",
            "No single router class represents exonic region status",
            f"{exonic_terms} ({_pct(exonic_terms, strict_total)}) with literal MC `exonic_variant`",
            "No direct match; MC does not directly encode an exonic region category",
        ],
        [
            "Missense",
            "about 99 of 8,755",
            f"{strict_router['missense']} ({_pct(strict_router['missense'], strict_total)}) router missense",
            f"{missense_terms} ({_pct(missense_terms, strict_total)}) with MC `missense_variant`",
            "No",
        ],
    ]
    lines.extend(
        [
            "## Synopsis claims compared with the strict set",
            "",
            *_markdown_table(
                [
                    "Synopsis claim",
                    "Synopsis value",
                    "Router-class measurement",
                    "ClinVar MC measurement",
                    "Reproduces?",
                ],
                synopsis_rows,
            ),
            "",
            f"The strict count in the source files is {strict_total}, whereas the "
            "synopsis missense denominator is 8,755; the observed difference is 3 "
            "records. The measurements above do not reproduce the stated proportions. "
            "No cause is inferred from this comparison. The MC field has consequence "
            "terms rather than a direct exonic-region category, so its literal "
            "`exonic_variant` count is reported separately from router coding classes.",
            "",
        ]
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(lines), encoding="utf-8")


def _applicable_coverage(
    feature_rows: list[dict[str, str]],
    strict_ids: set[str],
    dbscsnv_rows: list[dict[str, str]],
    destination: Path,
) -> list[dict[str, str]]:
    feature_by_id = {row["VariationID"]: row for row in feature_rows}
    sources = {
        "dbscsnv_table": {
            row["VariationID"]: row for row in dbscsnv_rows
        }
    }
    strict_rows = [
        feature_by_id[variation_id]
        for variation_id in sorted(strict_ids)
        if variation_id in feature_by_id
    ]
    records = []
    for tool_name, predictor_name, scope in _predictor_scopes():
        column = scope["feature_column"]
        eligible_rows = [
            row for row in strict_rows if scope_eligible(row, scope, sources)
        ]
        scored_all = sum(_number(feature_by_id.get(variation_id, {}).get(column)) is not None
                         for variation_id in strict_ids)
        scored_eligible = sum(
            _number(row.get(column)) is not None for row in eligible_rows
        )
        records.append(
            {
                "tool": tool_name,
                "predictor": predictor_name,
                "scope": scope["label"],
                "scored_all": f"{scored_all} / {len(strict_ids)}",
                "scored_all_pct": _pct(scored_all, len(strict_ids)),
                "eligible": str(len(eligible_rows)),
                "scored_eligible": f"{scored_eligible} / {len(eligible_rows)}",
                "scored_eligible_pct": _pct(scored_eligible, len(eligible_rows)),
                "scores_outside_eligibility": str(scored_all - scored_eligible),
            }
        )
    lines = [
        "# Applicable-denominator predictor coverage",
        "",
        f"Strict-labelled records: {len(strict_ids)}. The all-record column counts "
        "strict-set records with a numeric feature value. Eligibility is evaluated "
        "from the predictor scope in each tool's `tool.yaml`; records absent from "
        "the feature table are not counted as eligible. dbscSNV eligibility uses "
        "the tool's matched-resource indicator, because its lookup resource defines "
        "the splice-site SNV domain.",
        "",
        *_markdown_table(
            [
                "Tool",
                "Predictor field",
                "Declared scope",
                "Scored / strict set",
                "Strict-set score share",
                "Eligible records",
                "Scored / eligible",
                "Eligible score share",
                "Scored outside scope",
            ],
            [
                [
                    row["tool"],
                    row["predictor"],
                    row["scope"],
                    row["scored_all"],
                    row["scored_all_pct"],
                    row["eligible"],
                    row["scored_eligible"],
                    row["scored_eligible_pct"],
                    row["scores_outside_eligibility"],
                ]
                for row in records
            ],
        ),
        "",
        "A non-zero `Scored outside scope` count is retained as a data-quality "
        "signal rather than silently removed from the all-record numerator.",
        "",
    ]
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(lines), encoding="utf-8")
    return records


def _target_table(
    feature_rows: list[dict[str, str]],
    strict_ids: set[str],
    config: dict,
    risk_summaries: dict[str, dict[str, str]],
    destination: Path,
) -> None:
    synopsis_path = REPO_ROOT / "docs" / "synopsis_table_8_1.md"
    synopsis_text = synopsis_path.read_text(encoding="utf-8")
    source_rows = _read_markdown_table(synopsis_text, "## Table 8.1")
    m9_text = (REPO_ROOT / "reports" / "phase3_m9_metrics.md").read_text(
        encoding="utf-8"
    )
    overall = _read_markdown_table(m9_text, "## Overall held-out test metrics")
    group_rows = _read_markdown_table(
        m9_text, "## Within-group scored-only test metrics"
    )
    model_rows = [
        row for row in overall
        if row["View"] == "scored_only" and row["Model"].startswith("M6 ")
    ]
    best_mcc = max(model_rows, key=lambda row: float(row["MCC"]))
    best_auc = max(model_rows, key=lambda row: float(row["AUC"]))
    class_baseline = next(
        row for row in overall
        if row["Model"] == "Class-only baseline" and row["View"] == "scored_only"
    )
    cadd_row = next(
        row for row in overall
        if row["Model"] == "CADD_phred baseline" and row["View"] == "scored_only"
    )
    cadd_groups = [
        row for row in group_rows
        if row["Model"] == "CADD_phred baseline" and row["Accuracy"]
    ]
    score_columns = _score_columns()
    feature_by_id = {row["VariationID"]: row for row in feature_rows}
    scorable_rows = [
        row for row in feature_rows if row.get("alt") not in {"", "."}
    ]
    all_scored = sum(_is_scored(row, score_columns) for row in scorable_rows)
    strict_scored = sum(
        variation_id in feature_by_id
        and _is_scored(feature_by_id[variation_id], score_columns)
        for variation_id in strict_ids
    )
    router_config = yaml.safe_load(
        (REPO_ROOT / config.get("routing_table", "config/routing.yaml")).read_text(
            encoding="utf-8"
        )
    )
    router_classes = [entry["name"] for entry in router_config["classes"]]
    scored_classes = {
        group
        for group in router_classes
        if any(
            row["router_class"] == group and _is_scored(row, score_columns)
            for row in feature_rows
        )
    }
    noncoding_rows = [
        row for row in feature_rows
        if row.get("router_class") in NONCODING_CLASSES
    ]
    noncoding_scored_all = sum(_is_scored(row, score_columns) for row in noncoding_rows)
    strict_noncoding = [
        row for row in noncoding_rows if row["VariationID"] in strict_ids
    ]
    noncoding_scored_strict = sum(
        _is_scored(row, score_columns) for row in strict_noncoding
    )
    acmg_rows = read_tsv(
        Path(config.get("output_dir", "data/outputs"))
        / "acmg"
        / str(config["chromosomes"][0])
        / "acmg_table.tsv"
    )
    vus = {row["VariationID"] for row in acmg_rows if row["tier"] == "VUS"}
    test_ids = {
        row["VariationID"] for row in acmg_rows if row["split"] == "test"
    }
    vus_all_share = len(vus) / len(acmg_rows)
    vus_test_share = len(vus & test_ids) / len(test_ids)
    m6_covered_summary = risk_summaries.get(
        "M6 (iii) without ClinVar predictors|overall|covered_set"
    )
    m6_all_labelled_summary = risk_summaries.get(
        "M6 (iii) without ClinVar predictors|overall|all_labelled"
    )
    class_covered_summary = risk_summaries.get(
        "Class-only baseline|overall|covered_set"
    )
    class_all_labelled_summary = risk_summaries.get(
        "Class-only baseline|overall|all_labelled"
    )
    curve_exists = (
        all(
            summary is not None
            for summary in (
                m6_covered_summary,
                m6_all_labelled_summary,
                class_covered_summary,
                class_all_labelled_summary,
            )
        )
        and (REPO_ROOT / "reports" / "risk_coverage.svg").is_file()
        and (REPO_ROOT / "reports" / "risk_coverage.tsv").is_file()
    )

    def row_source(metric: str) -> dict[str, str]:
        match = next((row for row in source_rows if row["Metric"] == metric), None)
        if match is None:
            raise ValueError(f"Synopsis metric not found: {metric}")
        return match

    values: dict[str, tuple[str, str, str]] = {}
    all_target = row_source("Variants receiving >= 1 score")
    all_pct = 100 * all_scored / len(scorable_rows) if scorable_rows else 0.0
    strict_pct = 100 * strict_scored / len(strict_ids) if strict_ids else 0.0
    requested_pct = float(re.search(r"([\d.]+)%", all_target["Project-II target"]).group(1))
    if all_pct >= requested_pct and strict_pct >= requested_pct:
        status = "met"
    elif all_pct >= requested_pct or strict_pct >= requested_pct:
        status = "partly met"
    else:
        status = "not met"
    values["Variants receiving >= 1 score"] = (
        f"All scorable: {all_scored} / {len(scorable_rows)} ({all_pct:.4f}%); "
        f"strict set: {strict_scored} / {len(strict_ids)} ({strict_pct:.4f}%).",
        status,
        "Both denominators are shown; the strict set includes labelled records with no feature-table row.",
    )

    target_classes = int(re.search(r"(\d+)\s+of\s+\d+", row_source("Variant classes scored")["Project-II target"]).group(1))
    class_value = f"{len(scored_classes)} / {len(router_classes)} named router classes scored."
    missing_classes = sorted(set(router_classes) - scored_classes)
    values["Variant classes scored"] = (
        class_value + " Unscored: " + (", ".join(missing_classes) or "none") + ".",
        "met" if len(scored_classes) >= target_classes else "partly met" if scored_classes else "not met",
        "The fallback `unclassified` category is excluded; the nine named classes come from config/routing.yaml.",
    )

    best_accuracy_value = (
        f"CADD_phred scored-only accuracy {cadd_row['Accuracy']} "
        f"(n={cadd_row['Evaluated']}) "
        f"(95% CI [{cadd_row['Accuracy 95% CI'].replace('-', ', ', 1)}]); "
        f"{len(cadd_groups)} eligible class rows include accuracy CIs."
    )
    values["Best single-tool accuracy"] = (
        best_accuracy_value,
        "met" if cadd_groups and all(row["Accuracy 95% CI"] for row in cadd_groups) else "not met",
        "CADD_phred is the single-predictor baseline reported with held-out per-class metrics.",
    )

    mcc_target = row_source("Best MCC")["Project-II target"]
    mcc_threshold = float(re.search(r">\s*([\d.]+)", mcc_target).group(1))
    best_mcc_value = float(best_mcc["MCC"])
    m6_iii_scored_mcc = next(
        row for row in overall
        if row["Model"] == "M6 (iii) without ClinVar predictors"
        and row["View"] == "scored_only"
    )
    m6_iii_all_mcc = next(
        row for row in overall
        if row["Model"] == "M6 (iii) without ClinVar predictors"
        and row["View"] == "all_labelled"
    )
    class_all_mcc = next(
        row for row in overall
        if row["Model"] == "Class-only baseline"
        and row["View"] == "all_labelled"
    )
    values["Best MCC"] = (
        f"Best scored-only M6: {best_mcc['Model']} MCC {best_mcc['MCC']} "
        f"(95% CI [{best_mcc['MCC 95% CI'].replace('-', ', ', 1)}]); "
        f"M6 (iii) scored-only MCC {m6_iii_scored_mcc['MCC']} "
        f"(95% CI [{m6_iii_scored_mcc['MCC 95% CI'].replace('-', ', ', 1)}]), "
        f"all-labelled MCC {m6_iii_all_mcc['MCC']} "
        f"(95% CI [{m6_iii_all_mcc['MCC 95% CI'].replace('-', ', ', 1)}]); "
        f"class-only scored-only MCC {class_baseline['MCC']} "
        f"(95% CI [{class_baseline['MCC 95% CI'].replace('-', ', ', 1)}]), "
        f"all-labelled MCC {class_all_mcc['MCC']} "
        f"(95% CI [{class_all_mcc['MCC 95% CI'].replace('-', ', ', 1)}]).",
        "met" if best_mcc_value > mcc_threshold else "not met",
        "M6 scored-only and all-labelled values are shown separately; all-labelled includes prior-only predictions.",
    )

    auc_target = row_source("Best ROC-AUC")["Project-II target"]
    auc_threshold = float(re.search(r">\s*([\d.]+)", auc_target).group(1))
    best_auc_value = float(best_auc["AUC"])
    values["Best ROC-AUC"] = (
        f"{best_auc['Model']} scored-only ROC-AUC {best_auc['AUC']} "
        f"(95% CI [{best_auc['AUC 95% CI'].replace('-', ', ', 1)}]).",
        "met" if best_auc_value > auc_threshold else "not met",
        "Highest scored-only M6 ROC-AUC in the held-out overall table.",
    )

    noncoding_target = int(
        re.search(r">\s*([\d,]+)", row_source("Non-coding variants scored")["Project-II target"])
        .group(1)
        .replace(",", "")
    )
    noncoding_value = (
        f"Strict set: {noncoding_scored_strict} / {len(strict_noncoding)}; "
        f"all feature-table records: {noncoding_scored_all} / {len(noncoding_rows)}."
    )
    if noncoding_scored_all > noncoding_target:
        noncoding_status = (
            "met"
            if noncoding_scored_strict > noncoding_target
            else "partly met"
        )
    else:
        noncoding_status = "not met"
    values["Non-coding variants scored"] = (
        noncoding_value,
        noncoding_status,
        "Non-coding is defined from router classes intronic, intergenic, and utr_ncrna; the strict-set and all-record definitions are shown separately.",
    )

    metric_tables = (
        _read_markdown_table(m9_text, "## Overall held-out test metrics"),
        _read_markdown_table(m9_text, "## Within-group scored-only test metrics"),
    )
    all_metric_rows = [row for table in metric_tables for row in table]
    cies_complete = all(
        all(row.get(f"{metric} 95% CI", "") for metric in ("Accuracy", "MCC", "AUC"))
        for row in all_metric_rows
        if row.get("Accuracy") and row.get("MCC") and row.get("AUC")
    )
    values["Confidence intervals reported"] = (
        "95% bootstrap CIs are present for all M9 overall metric estimates and all evaluated within-group metric rows; count-only groups have no metric estimate.",
        "met" if cies_complete else "not met",
        "Group rows marked prior-only or n too small are counts-only, as specified by the evaluation rule.",
    )
    values["Coverage-accuracy curve"] = (
        (
            f"M6 (iii) covered-set AURC {m6_covered_summary['aurc']} "
            f"(95% CI {m6_covered_summary['aurc_ci95']}); all-labelled AURC "
            f"{m6_all_labelled_summary['aurc']} "
            f"(95% CI {m6_all_labelled_summary['aurc_ci95']}). "
            f"Native M6 coverage: {m6_all_labelled_summary['answered_records']} / "
            f"{m6_all_labelled_summary['test_records']} "
            f"({float(m6_all_labelled_summary['native_coverage']):.4%}). "
            f"Class-only covered-set AURC {class_covered_summary['aurc']} "
            f"(95% CI {class_covered_summary['aurc_ci95']}); all-labelled AURC "
            f"{class_all_labelled_summary['aurc']} "
            f"(95% CI {class_all_labelled_summary['aurc_ci95']})."
            if curve_exists
            else "Risk-coverage curve or AURC output is missing."
        ),
        "met" if curve_exists else "not met",
        "Covered-set coverage is normalized within records answered by the model; all-labelled fills M6-unanswered records with router-group TRAIN prevalence.",
    )
    values["Uncertain-significance calls"] = (
        f"VUS share: all records {100 * vus_all_share:.4f}%; "
        f"test split {100 * vus_test_share:.4f}%.",
        "met" if vus_all_share < 0.5 and vus_test_share < 0.5
        else "partly met" if (vus_all_share < 0.5) != (vus_test_share < 0.5)
        else "not met",
        "The synopsis status rule defines this comparison using ACMG VUS tier shares.",
    )
    values["Explainable per-variant report"] = (
        "Deterministic per-variant HTML pages and evidence-code templates are implemented; no cited natural-language agent layer is present.",
        "partly met",
        "The synopsis requires cited natural-language text for a full met status; this task makes no LLM call.",
    )

    rows = []
    for source_row in source_rows:
        measured, status, note = values[source_row["Metric"]]
        rows.append(
            [
                source_row["Metric"],
                source_row["Project-I result (baseline)"],
                source_row["Project-II target"],
                measured,
                status,
                note,
            ]
        )
    lines = [
        "# Synopsis Table 8.1: target status using measured Project-II results",
        "",
        "Project-I baseline and Project-II targets are transcribed from "
        "[the saved synopsis table](../docs/synopsis_table_8_1.md). Measured values "
        "are read from the generated feature data and existing M9 report. Statuses "
        "follow the supplied rules; no target values were used to fit or tune models.",
        "",
        *_markdown_table(
            [
                "Metric",
                "Project-I result (baseline)",
                "Project-II target",
                "Measured value (with CI where available)",
                "Status",
                "Note",
            ],
            rows,
        ),
        "",
    ]
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(lines), encoding="utf-8")


def build_task14_reports(
    config: dict,
    feature_rows: list[dict[str, str]],
    feature_path: Path,
    raw_vcf: Path,
    labels_path: Path,
    snpeff_vcf: Path,
    dbscsnv_rows: list[dict[str, str]],
    tsv_path: Path,
    svg_path: Path,
) -> None:
    labels = read_tsv(labels_path)
    strict_ids = {
        row["variation_id"]
        for row in labels
        if row.get("label_strict") in {"0", "1"}
    }
    if not strict_ids:
        raise ValueError(f"No strict-labelled records found in {labels_path}")
    feature_by_id = {row["VariationID"]: row for row in feature_rows}
    if len(feature_by_id) != len(feature_rows):
        raise ValueError(f"Duplicate VariationID in feature table: {feature_path}")
    if not snpeff_vcf.is_file():
        raise FileNotFoundError(f"SnpEff VCF is missing: {snpeff_vcf}")
    risk_summaries = _make_risk_reports(feature_rows, config, tsv_path, svg_path)
    raw_records = _read_raw_records(raw_vcf)
    raw_ids = [record["VariationID"] for record in raw_records]
    if len(raw_ids) != len(set(raw_ids)):
        raise ValueError(f"Duplicate VariationID in ClinVar VCF: {raw_vcf}")
    if not strict_ids <= set(raw_ids):
        raise ValueError("Strict-labelled IDs are not all present in the raw ClinVar VCF")
    report_dir = REPO_ROOT / "reports"
    _dataset_audit(
        raw_records,
        strict_ids,
        feature_by_id,
        report_dir / "dataset_audit.md",
    )
    _applicable_coverage(
        feature_rows,
        strict_ids,
        dbscsnv_rows,
        report_dir / "phase5_applicable_coverage.md",
    )
    _target_table(
        feature_rows,
        strict_ids,
        config,
        risk_summaries,
        report_dir / "synopsis_targets_table.md",
    )
