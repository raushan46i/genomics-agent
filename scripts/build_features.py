from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Iterable

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.dbnsfp_adapter import SCORE_FIELDS  # noqa: E402
from core.m5_model import CALIBRATED_FEATURE_COLUMNS  # noqa: E402
from core.router_logic import load_table  # noqa: E402
from tools._resource_common import read_vcf_records  # noqa: E402


DBNSFP_SCORE_NAMES = tuple(
    field for _predictor, field, kind, _direction, _unit in SCORE_FIELDS
    if kind == "numeric"
)


def _column_name(field: str) -> str:
    return "dbnsfp_" + field.lower().replace("-", "_")


DBNSFP_COLUMNS = {field: _column_name(field) for field in DBNSFP_SCORE_NAMES}
PREDICTOR_COLUMNS = (
    *DBNSFP_COLUMNS.values(),
    "cadd_raw",
    "cadd_phred",
    "am_pathogenicity",
    "dbscsnv_ada_score",
    "dbscsnv_rf_score",
)
MISSING_COLUMNS = {
    **{
        column: f"missing_{column}"
        for column in DBNSFP_COLUMNS.values()
    },
    "cadd_raw": "missing_cadd",
    "cadd_phred": "missing_cadd",
    "am_pathogenicity": "missing_am_pathogenicity",
    "dbscsnv_ada_score": "missing_dbscsnv_ada_score",
    "dbscsnv_rf_score": "missing_dbscsnv_rf_score",
}
MISSING_FLAG_COLUMNS = tuple(dict.fromkeys(MISSING_COLUMNS.values()))
FEATURE_COLUMNS = (
    "VariationID",
    "chrom",
    "pos",
    "ref",
    "alt",
    "router_class",
    *PREDICTOR_COLUMNS,
    *MISSING_FLAG_COLUMNS,
    *CALIBRATED_FEATURE_COLUMNS,
    "label_strict",
    "label_broad",
    "clinvar_review",
    "split",
)


def _is_numeric(value: str | None) -> bool:
    if value is None or value.strip() in {"", ".", "NA"}:
        return False
    try:
        return math.isfinite(float(value))
    except ValueError:
        return False


def _numeric_or_blank(value: str | None) -> str:
    return value if _is_numeric(value) else ""


def _read_tsv(path: str | Path) -> Iterable[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"TSV has no header: {path}")
        yield from reader


def _read_router(path: str | Path) -> dict[str, str]:
    routed: dict[str, str] = {}
    for row in _read_tsv(path):
        variation_id = row["VariationID"]
        if not variation_id or variation_id in routed:
            raise ValueError(f"Missing or duplicate router VariationID: {variation_id}")
        routed[variation_id] = row["class"]
    return routed


def _read_labels(path: str | Path) -> dict[str, dict[str, str]]:
    labels: dict[str, dict[str, str]] = {}
    for row in _read_tsv(path):
        variation_id = row["variation_id"]
        if not variation_id or variation_id in labels:
            raise ValueError(f"Missing or duplicate label VariationID: {variation_id}")
        for field in ("label_strict", "label_broad"):
            if row[field] and row[field] not in {"0", "1"}:
                raise ValueError(f"Invalid {field} for VariationID {variation_id}")
        labels[variation_id] = row
    return labels


def _check_source_ids(
    source: str,
    observed: set[str],
    expected: set[str],
) -> None:
    if observed != expected:
        missing = sorted(expected - observed)[:5]
        extra = sorted(observed - expected)[:5]
        raise ValueError(
            f"{source} VariationID set mismatch; missing={missing}, extra={extra}"
        )


def _read_simple_scores(
    path: str | Path,
    score_fields: tuple[str, ...],
) -> dict[str, dict[str, str]]:
    result: dict[str, dict[str, str]] = {}
    for row in _read_tsv(path):
        variation_id = row["VariationID"]
        if not variation_id or variation_id in result:
            raise ValueError(f"Missing or duplicate VariationID in {path}: {variation_id}")
        result[variation_id] = {
            field: _numeric_or_blank(row.get(field)) for field in score_fields
        }
    return result


def _read_alphamissense(path: str | Path) -> dict[str, dict[str, str]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in _read_tsv(path):
        variation_id = row["VariationID"]
        if not variation_id:
            raise ValueError(f"Missing VariationID in {path}")
        grouped[variation_id].append(row)

    result = {}
    for variation_id, predictions in grouped.items():
        scored = [
            row for row in predictions if _is_numeric(row.get("am_pathogenicity"))
        ]
        if scored:
            selected = min(
                scored,
                key=lambda row: (
                    -float(row["am_pathogenicity"]),
                    row.get("transcript_id", ""),
                    row.get("protein_variant", ""),
                    row.get("am_class", ""),
                ),
            )
        else:
            selected = min(
                predictions,
                key=lambda row: (
                    row.get("transcript_id", ""),
                    row.get("protein_variant", ""),
                ),
            )
        result[variation_id] = {
            "am_pathogenicity": _numeric_or_blank(
                selected.get("am_pathogenicity")
            )
        }
    return result


def assign_time_split(
    broad_labeled_ids: Iterable[str],
    routed_ids: set[str],
) -> dict[str, str]:
    eligible = [variation_id for variation_id in broad_labeled_ids if variation_id in routed_ids]
    try:
        eligible.sort(key=lambda variation_id: int(variation_id))
    except ValueError as exc:
        raise ValueError("VariationID must be numeric for the time-based split") from exc
    train_count = 7 * len(eligible) // 10
    return {
        variation_id: "train" if index < train_count else "test"
        for index, variation_id in enumerate(eligible)
    }


def build_feature_rows(
    vcf_path: str | Path,
    router_path: str | Path,
    dbnsfp_path: str | Path,
    cadd_path: str | Path,
    alphamissense_path: str | Path,
    dbscsnv_path: str | Path,
    labels_path: str | Path | None,
) -> tuple[list[dict[str, str]], dict[str, int]]:
    variants = read_vcf_records(vcf_path)
    input_ids = {row["VariationID"] for row in variants}
    scorable_ids = {row["VariationID"] for row in variants if row["alt"] != "."}
    routed = _read_router(router_path)
    _check_source_ids("router", set(routed), scorable_ids)

    labels = _read_labels(labels_path) if labels_path is not None else {}
    dbnsfp = {variation_id: {} for variation_id in scorable_ids}
    dbnsfp_ids: set[str] = set()
    for row in _read_tsv(dbnsfp_path):
        variation_id = row["VariationID"]
        score_name = row["score_name"]
        if score_name not in DBNSFP_COLUMNS:
            continue
        if variation_id not in scorable_ids:
            raise ValueError(f"Unexpected dbNSFP VariationID: {variation_id}")
        dbnsfp_ids.add(variation_id)
        values = dbnsfp[variation_id]
        if score_name in values:
            raise ValueError(
                f"Duplicate dbNSFP {score_name} for VariationID {variation_id}"
            )
        values[score_name] = _numeric_or_blank(row["score_value"])

    cadd = _read_simple_scores(cadd_path, ("CADD_raw", "CADD_phred"))
    alphamissense = _read_alphamissense(alphamissense_path)
    dbscsnv = _read_simple_scores(
        dbscsnv_path, ("dbscSNV_ADA_SCORE", "dbscSNV_RF_SCORE")
    )
    for source, mapping in (
        ("CADD", cadd),
        ("AlphaMissense", alphamissense),
        ("dbscSNV", dbscsnv),
    ):
        _check_source_ids(source, set(mapping), input_ids)
    _check_source_ids("dbNSFP", dbnsfp_ids, scorable_ids)

    broad_ids = {
        variation_id
        for variation_id, row in labels.items()
        if row["label_broad"] in {"0", "1"}
    }
    split_by_id = assign_time_split(broad_ids, set(routed))

    rows = []
    for variant in variants:
        variation_id = variant["VariationID"]
        label = labels.get(variation_id, {})
        scores: dict[str, str] = {
            column: "" for column in PREDICTOR_COLUMNS
        }
        for field, column in DBNSFP_COLUMNS.items():
            scores[column] = dbnsfp.get(variation_id, {}).get(field, "")
        scores["cadd_raw"] = cadd[variation_id]["CADD_raw"]
        scores["cadd_phred"] = cadd[variation_id]["CADD_phred"]
        scores["am_pathogenicity"] = alphamissense[variation_id][
            "am_pathogenicity"
        ]
        scores["dbscsnv_ada_score"] = dbscsnv[variation_id][
            "dbscSNV_ADA_SCORE"
        ]
        scores["dbscsnv_rf_score"] = dbscsnv[variation_id][
            "dbscSNV_RF_SCORE"
        ]

        broad_label = label.get("label_broad", "")
        split = split_by_id.get(variation_id, "")
        if broad_label in {"0", "1"} and not split:
            split = "not_scorable"
        missing_flags = {
            flag: "1" for flag in MISSING_FLAG_COLUMNS
        }
        for column in PREDICTOR_COLUMNS:
            if _is_numeric(scores[column]):
                missing_flags[MISSING_COLUMNS[column]] = "0"
        row = {
            "VariationID": variation_id,
            "chrom": variant["chrom"],
            "pos": variant["pos"],
            "ref": variant["ref"],
            "alt": variant["alt"],
            "router_class": routed.get(variation_id, ""),
            **scores,
            **missing_flags,
            **{column: "" for column in CALIBRATED_FEATURE_COLUMNS},
            "label_strict": label.get("label_strict", ""),
            "label_broad": broad_label,
            "clinvar_review": label.get("review", ""),
            "split": split,
        }
        rows.append(row)

    return rows, {
        "input_records": len(variants),
        "scorable_records": len(scorable_ids),
        "no_alt_records": len(input_ids - scorable_ids),
        "label_rows": len(labels),
        "label_ids_without_vcf": len(set(labels) - input_ids),
        "strict_scorable": sum(
            row["label_strict"] in {"0", "1"} and row["router_class"] != ""
            for row in rows
        ),
        "broad_scorable": sum(
            row["label_broad"] in {"0", "1"} and row["router_class"] != ""
            for row in rows
        ),
        "broad_not_scorable": sum(row["split"] == "not_scorable" for row in rows),
        "train_records": sum(row["split"] == "train" for row in rows),
        "test_records": sum(row["split"] == "test" for row in rows),
    }


def build_union_coverage(
    feature_rows: list[dict[str, str]],
    class_names: list[str],
) -> list[dict[str, str]]:
    scorable = [row for row in feature_rows if row["router_class"]]
    strict = [row for row in scorable if row["label_strict"] in {"0", "1"}]
    broad = [row for row in scorable if row["label_broad"] in {"0", "1"}]
    cohorts = {
        "all": (scorable, len(scorable)),
        "strict": (strict, len(strict)),
        "broad": (broad, len(broad)),
    }
    result = []
    for class_name in [*class_names, "total"]:
        record = {"router_class": class_name}
        for cohort_name, (members, denominator) in cohorts.items():
            selected = (
                members
                if class_name == "total"
                else [row for row in members if row["router_class"] == class_name]
            )
            scored = [
                row for row in selected
                if any(row[MISSING_COLUMNS[column]] == "0" for column in PREDICTOR_COLUMNS)
            ]
            count = len(selected)
            scored_count = len(scored)
            record[f"{cohort_name}_records"] = str(count)
            record[f"{cohort_name}_with_score"] = str(scored_count)
            record[f"{cohort_name}_coverage_pct"] = (
                f"{100 * scored_count / count:.4f}" if count else "0.0000"
            )
            record[f"{cohort_name}_pct_of_set"] = (
                f"{100 * scored_count / denominator:.4f}" if denominator else "0.0000"
            )
            record[f"{cohort_name}_no_score"] = str(count - scored_count)
        result.append(record)
    return result


def _write_tsv(path: Path, fieldnames: Iterable[str], rows: Iterable[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(fieldnames),
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def split_class_balance(
    rows: list[dict[str, str]],
    class_names: list[str],
) -> list[dict[str, str]]:
    result = []
    for split in ("train", "test"):
        split_rows = [row for row in rows if row["split"] == split]
        for class_name in [*class_names, "total"]:
            group = (
                split_rows
                if class_name == "total"
                else [row for row in split_rows if row["router_class"] == class_name]
            )
            pathogenic = sum(row["label_broad"] == "1" for row in group)
            benign = sum(row["label_broad"] == "0" for row in group)
            result.append(
                {
                    "split": split,
                    "router_class": class_name,
                    "pathogenic": str(pathogenic),
                    "benign": str(benign),
                    "labelled_records": str(pathogenic + benign),
                }
            )
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description="Build chr22 feature and union-coverage tables")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    args = parser.parse_args()
    root = args.repo_root.resolve()
    output = root / "data/outputs/features/22/features.tsv"
    union_output = root / "reports/phase2_union_coverage.tsv"
    paths = {
        "vcf_path": root / "data/outputs/normalise/22/normalised.vcf.gz",
        "router_path": root / "data/outputs/router/22/routed.tsv",
        "dbnsfp_path": root / "data/outputs/dbnsfp_adapter/22/dbnsfp42a_scores.tsv",
        "cadd_path": root / "data/outputs/cadd/22/cadd_scores.tsv",
        "alphamissense_path": root / "data/outputs/alphamissense/22/alphamissense_scores.tsv",
        "dbscsnv_path": root / "data/outputs/dbscsnv/22/dbscsnv_scores.tsv",
        "labels_path": root / "data/input/clinvar_labels.tsv",
    }
    rows, stats = build_feature_rows(**paths)
    classes, fallback = load_table(root / "config/routing.yaml")
    class_names = [item["name"] for item in classes]
    if fallback not in class_names:
        class_names.append(fallback)
    _write_tsv(output, FEATURE_COLUMNS, rows)

    coverage = build_union_coverage(rows, class_names)
    _write_tsv(
        union_output,
        coverage[0].keys(),
        coverage,
    )
    balance = split_class_balance(rows, class_names)

    print(f"feature rows={len(rows)}; stats={stats}")
    print("split class balance:")
    for row in balance:
        print(
            f"{row['split']}\t{row['router_class']}\t"
            f"pathogenic={row['pathogenic']}\tbenign={row['benign']}\t"
            f"labelled={row['labelled_records']}"
        )
    print("classes below 50 labelled records:")
    for row in balance:
        count = int(row["labelled_records"])
        if row["router_class"] != "total" and count < 50:
            print(f"{row['split']}\t{row['router_class']}\t{count}")
    total = coverage[-1]
    print(
        "union coverage: "
        f"all={total['all_with_score']}/{total['all_records']} "
        f"({total['all_coverage_pct']}%), "
        f"strict={total['strict_with_score']}/{total['strict_records']} "
        f"({total['strict_coverage_pct']}%), "
        f"broad={total['broad_with_score']}/{total['broad_records']} "
        f"({total['broad_coverage_pct']}%)"
    )
    print(f"wrote {output}")
    print(f"wrote {union_output}")


if __name__ == "__main__":
    main()
