from __future__ import annotations

import csv
import gzip
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


GNOMAD_COLUMNS = (
    "VariationID",
    "chrom",
    "pos",
    "ref",
    "alt",
    "gnomad_exomes_found",
    "gnomad_exomes_AF",
    "gnomad_exomes_grpmax",
    "gnomad_exomes_AF_grpmax",
    "gnomad_exomes_nhomalt",
    "gnomad_exomes_FILTER",
    "gnomad_genomes_found",
    "gnomad_genomes_AF",
    "gnomad_genomes_grpmax",
    "gnomad_genomes_AF_grpmax",
    "gnomad_genomes_nhomalt",
    "gnomad_genomes_FILTER",
)

COVERAGE_COLUMNS = ("scope", "router_class", "records", "found", "absent")


def _read_tsv(path: Path, compressed: bool = False) -> list[dict[str, str]]:
    opener = gzip.open if compressed else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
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


def _coverage_rows(
    feature_rows: list[dict[str, str]],
    annotations: dict[str, dict[str, str]],
    strict_ids: set[str],
) -> list[dict[str, str]]:
    all_groups: dict[str, list[bool]] = {}
    strict_groups: dict[str, list[bool]] = {}
    for row in feature_rows:
        variation_id = row["VariationID"]
        group = row.get("router_class", "") or "unclassified"
        found = any(
            annotations[variation_id][f"gnomad_{dataset}_found"] == "1"
            for dataset in ("exomes", "genomes")
        )
        all_groups.setdefault(group, []).append(found)
        if variation_id in strict_ids:
            strict_groups.setdefault(group, []).append(found)
    missing_strict = strict_ids - {row["VariationID"] for row in feature_rows}
    if missing_strict:
        strict_groups.setdefault("not in feature table", []).extend(
            False for _ in missing_strict
        )

    output = []
    for scope, groups in (("all", all_groups), ("strict", strict_groups)):
        grouped = [("ALL", [value for values in groups.values() for value in values])]
        grouped.extend(sorted(groups.items()))
        for group, values in grouped:
            found = sum(values)
            output.append(
                {
                    "scope": scope,
                    "router_class": group,
                    "records": str(len(values)),
                    "found": str(found),
                    "absent": str(len(values) - found),
                }
            )
    return output


def _write_coverage_report(path: Path, coverage_rows: list[dict[str, str]]) -> None:
    all_rows = [
        row for row in coverage_rows
        if row["scope"] == "all" or row["scope"] == "strict"
    ]
    lines = [
        "# gnomAD v4.1.1 chr22 match coverage",
        "",
        "A record is found when its normalized (chrom, pos, ref, alt) allele matches "
        "a split allele in either the exomes or genomes VCF. An absent record has no "
        "exact allele match in either file. Strict-set counts include strict IDs "
        "missing from the feature table, listed under `not in feature table`.",
        "",
        "| Scope | Router class | Records | Found in gnomAD | Absent |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    lines.extend(
        f"| {row['scope']} | {row['router_class']} | {row['records']} | "
        f"{row['found']} | {row['absent']} |"
        for row in all_rows
    )
    lines.extend(["", "Source AF for ACMG uses the release `AF_grpmax` value."])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run(inputs, out_dir, params):
    config = params["global_cfg"]
    resource_path = Path(config["gnomad"]["resource_table"])
    if not resource_path.is_absolute():
        resource_path = REPO_ROOT / resource_path
    if not resource_path.is_file():
        raise FileNotFoundError(f"gnomAD resource table not found: {resource_path}")
    index_path = Path(f"{resource_path}.tbi")
    if not index_path.is_file():
        raise FileNotFoundError(f"gnomAD resource index not found: {index_path}")

    features = _read_tsv(Path(inputs["m5_features"]))
    resource_rows = _read_tsv(resource_path, compressed=True)
    resource_by_id = {row["VariationID"]: row for row in resource_rows}
    if len(resource_by_id) != len(resource_rows):
        raise ValueError("gnomAD resource table contains duplicate VariationID values")
    feature_ids = {row["VariationID"] for row in features}
    if feature_ids != set(resource_by_id):
        raise ValueError(
            "gnomAD resource VariationID set differs from the M5 feature table"
        )

    annotations = {}
    for feature in features:
        variation_id = feature["VariationID"]
        resource = resource_by_id[variation_id]
        for field in ("chrom", "pos", "ref", "alt"):
            if resource[field] != feature[field]:
                raise ValueError(
                    f"gnomAD resource allele mismatch for {variation_id}: {field}"
                )
        annotations[variation_id] = {
            field: resource[field]
            for field in GNOMAD_COLUMNS
            if field.startswith("gnomad_")
        }

    if config.get("external_validation", False):
        strict_ids = set()
    else:
        labels_path = Path(config["labels"])
        if not labels_path.is_absolute():
            labels_path = REPO_ROOT / labels_path
        labels = _read_tsv(labels_path)
        strict_ids = {
            row["variation_id"]
            for row in labels
            if row.get("label_strict") in {"0", "1"}
        }

    coverage_rows = _coverage_rows(features, annotations, strict_ids)
    output_dir = Path(out_dir)
    output_annotations = [
        {
            "VariationID": row["VariationID"],
            "chrom": row["chrom"],
            "pos": row["pos"],
            "ref": row["ref"],
            "alt": row["alt"],
            **annotations[row["VariationID"]],
        }
        for row in features
    ]
    _write_tsv(
        output_dir / "gnomad_annotations.tsv",
        GNOMAD_COLUMNS,
        output_annotations,
    )
    _write_tsv(
        output_dir / "gnomad_coverage.tsv",
        COVERAGE_COLUMNS,
        coverage_rows,
    )
    if not config.get("external_validation", False):
        _write_coverage_report(
            REPO_ROOT / "reports" / "gnomad_coverage.md",
            coverage_rows,
        )
    all_total = next(
        row for row in coverage_rows
        if row["scope"] == "all" and row["router_class"] == "ALL"
    )
    strict_total = next(
        row for row in coverage_rows
        if row["scope"] == "strict" and row["router_class"] == "ALL"
    )
    print(
        f"gnomAD matches all={all_total['found']}/{all_total['records']}; "
        f"strict={strict_total['found']}/{strict_total['records']}"
    )
    return {
        "gnomad_table": str(output_dir / "gnomad_annotations.tsv"),
        "gnomad_coverage": str(output_dir / "gnomad_coverage.tsv"),
    }
