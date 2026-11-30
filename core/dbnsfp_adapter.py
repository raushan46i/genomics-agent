"""Extract dbNSFP-derived scores from an ANNOVAR multianno table."""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path
from typing import Iterable


SCORE_FIELDS = (
    ("SIFT", "SIFT_score", "numeric", "lower_is_more_deleterious", "score"),
    ("SIFT", "SIFT_pred", "categorical", "categorical", "prediction"),
    ("PolyPhen-2", "Polyphen2_HDIV_score", "numeric", "higher_is_more_deleterious", "score"),
    ("PolyPhen-2", "Polyphen2_HDIV_pred", "categorical", "categorical", "prediction"),
    ("PolyPhen-2", "Polyphen2_HVAR_score", "numeric", "higher_is_more_deleterious", "score"),
    ("PolyPhen-2", "Polyphen2_HVAR_pred", "categorical", "categorical", "prediction"),
    ("REVEL", "REVEL_score", "numeric", "higher_is_more_deleterious", "score"),
    ("ClinPred", "ClinPred_score", "numeric", "higher_is_more_deleterious", "score"),
    ("CADD", "CADD_raw", "numeric", "higher_is_more_deleterious", "score"),
    ("CADD", "CADD_phred", "numeric", "higher_is_more_deleterious", "phred"),
    ("DANN", "DANN_score", "numeric", "higher_is_more_deleterious", "score"),
    (
        "FATHMM-MKL",
        "fathmm-MKL_coding_score",
        "numeric",
        "higher_is_more_deleterious",
        "score",
    ),
    ("FATHMM-MKL", "fathmm-MKL_coding_pred", "categorical", "categorical", "prediction"),
)

SCORE_COLUMNS = (
    "variant_id",
    "VariationID",
    "chrom",
    "pos",
    "ref",
    "alt",
    "class",
    "predictor",
    "predictor_version",
    "build",
    "score_name",
    "score_value",
    "score_unit",
    "score_direction",
    "raw_value",
    "prediction",
    "source_resource",
    "resource_version",
    "available",
    "missing_reason",
)

COVERAGE_COLUMNS = (
    "predictor",
    "score_name",
    "class",
    "total_variants",
    "available_variants",
    "missing_variants",
    "coverage_percent",
)

MISSING_TOKENS = {"", ".", "NA"}


def variant_id(chrom: str, pos: str, ref: str, alt: str) -> str:
    return f"{chrom}:{pos}:{ref}:{alt}"


def _numeric_value(raw: str) -> str | None:
    try:
        value = float(raw)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(value):
        return None
    return format(value, ".15g")


def _class_by_variation_id(path: str | Path | None) -> dict[str, str]:
    if path is None:
        return {}
    with open(path, newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if rows.fieldnames is None:
            raise ValueError(f"Router output has no header: {path}")
        missing = {"VariationID", "class"} - set(rows.fieldnames)
        if missing:
            raise ValueError(
                f"Router output is missing ID join columns: {', '.join(sorted(missing))}"
            )
        result: dict[str, str] = {}
        for row in rows:
            variation_id = row["VariationID"]
            if not variation_id or variation_id == ".":
                raise ValueError(f"Router row has no VariationID: {row}")
            result[variation_id] = row["class"]
        return result


def _read_annotation_rows(path: str | Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"ANNOVAR table has no header: {path}")
        required = {"Chr", "Start", "Ref", "Alt", "VariationID"}
        missing = sorted(required - set(reader.fieldnames))
        if missing:
            raise ValueError(f"ANNOVAR table is missing join columns: {', '.join(missing)}")
        return reader.fieldnames, list(reader)


def extract_scores(
    annovar_path: str | Path,
    routed_path: str | Path | None = None,
    source_resource: str = "ANNOVAR multianno output",
    resource_version: str = "hg38_dbnsfp42a",
    build: str = "hg38",
) -> list[dict[str, str]]:
    """Return deterministic long-form score rows, including unavailable values."""
    fields, annotations = _read_annotation_rows(annovar_path)
    classes = _class_by_variation_id(routed_path)
    rows: list[dict[str, str]] = []

    for annotation in annotations:
        chrom = annotation["Chr"]
        pos = annotation["Start"]
        ref = annotation["Ref"]
        alt = annotation["Alt"]
        clinvar_id = annotation["VariationID"]
        if not clinvar_id or clinvar_id == ".":
            raise ValueError(f"ANNOVAR row has no VariationID: {annotation}")
        key = variant_id(chrom, pos, ref, alt)
        if routed_path is not None and clinvar_id not in classes:
            raise ValueError(f"No router class found for VariationID {clinvar_id}")
        for predictor, field, field_type, direction, unit in SCORE_FIELDS:
            raw = annotation.get(field) if field in fields else None
            row = {
                "variant_id": key,
                "VariationID": clinvar_id,
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "class": classes.get(clinvar_id, ""),
                "predictor": predictor,
                "predictor_version": "42a",
                "build": build,
                "score_name": field,
                "score_value": "",
                "score_unit": unit,
                "score_direction": direction,
                "raw_value": "" if raw is None else raw,
                "prediction": "",
                "source_resource": source_resource,
                "resource_version": resource_version,
                "available": "false",
                "missing_reason": "",
            }
            if raw is None:
                row["missing_reason"] = "missing_source_column"
            elif raw in MISSING_TOKENS:
                row["missing_reason"] = "missing_value"
            elif field_type == "numeric":
                numeric = _numeric_value(raw)
                if numeric is None:
                    row["missing_reason"] = "invalid_numeric_value"
                else:
                    row["score_value"] = numeric
                    row["available"] = "true"
            else:
                row["prediction"] = raw
                row["available"] = "true"
            rows.append(row)
    return rows


def coverage_report(score_rows: Iterable[dict[str, str]]) -> list[dict[str, str]]:
    """Summarize overall and router-class coverage for score rows."""
    grouped: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    available: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    for row in score_rows:
        group = (row["predictor"], row["score_name"], row["class"] or "unknown")
        grouped[group].add(row["variant_id"])
        if row["available"] == "true":
            available[group].add(row["variant_id"])

    overall: dict[tuple[str, str], set[str]] = defaultdict(set)
    overall_available: dict[tuple[str, str], set[str]] = defaultdict(set)
    for (predictor, score_name, _class), ids in grouped.items():
        overall[(predictor, score_name)].update(ids)
        overall_available[(predictor, score_name)].update(
            available[(predictor, score_name, _class)]
        )

    result = []
    for (predictor, score_name), ids in overall.items():
        result.append(_coverage_row(predictor, score_name, "all", ids, overall_available[(predictor, score_name)]))
    for group in sorted(grouped):
        predictor, score_name, class_name = group
        result.append(_coverage_row(predictor, score_name, class_name, grouped[group], available[group]))
    return result


def _coverage_row(
    predictor: str,
    score_name: str,
    class_name: str,
    total_ids: set[str],
    available_ids: set[str],
) -> dict[str, str]:
    total = len(total_ids)
    count = len(available_ids)
    percent = 0.0 if total == 0 else count * 100.0 / total
    return {
        "predictor": predictor,
        "score_name": score_name,
        "class": class_name,
        "total_variants": str(total),
        "available_variants": str(count),
        "missing_variants": str(total - count),
        "coverage_percent": format(percent, ".6g"),
    }


def write_tsv(path: str | Path, columns: Iterable[str], rows: Iterable[dict[str, str]]) -> None:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
