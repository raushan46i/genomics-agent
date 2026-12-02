from __future__ import annotations

from collections import Counter
from pathlib import Path

from tools._resource_common import (
    has_numeric_value,
    iter_tabix_rows,
    read_vcf_records,
    resource_contig,
    write_no_alt_log,
    write_tsv,
)


COLUMNS = [
    "VariationID",
    "chrom",
    "pos",
    "ref",
    "alt",
    "CADD_raw",
    "CADD_phred",
    "available",
    "missing_reason",
]


def _variant_key(chrom: str, pos: str, ref: str, alt: str) -> tuple[str, str, str, str]:
    return resource_contig(chrom), pos, ref, alt


def _read_cadd_scores(resource: Path, variants: list[dict[str, str]]) -> dict[tuple[str, str, str, str], tuple[str, str]]:
    positions = {
        (resource_contig(record["chrom"]), int(record["pos"]))
        for record in variants
    }
    scores: dict[tuple[str, str, str, str], tuple[str, str]] = {}
    for fields in iter_tabix_rows(resource, positions):
        if len(fields) < 6:
            raise ValueError(f"Malformed CADD row in {resource}: {fields}")
        key = (fields[0], fields[1], fields[2], fields[3])
        value = (fields[4], fields[5])
        previous = scores.get(key)
        if previous is not None and previous != value:
            raise ValueError(f"Conflicting CADD rows for {key}: {previous} and {value}")
        scores[key] = value
    return scores


def run(inputs, out_dir, params):
    repo_root = Path(__file__).resolve().parents[2]
    config = params["global_cfg"]
    snv_resource = Path(config["resource_paths"]["cadd_snv"])
    indel_resource = Path(config["resource_paths"]["cadd_indel"])
    if not snv_resource.is_absolute():
        snv_resource = repo_root / snv_resource
    if not indel_resource.is_absolute():
        indel_resource = repo_root / indel_resource
    records = read_vcf_records(inputs["normalised_vcf"])
    snvs = [
        row for row in records
        if row["alt"] != "." and len(row["ref"]) == 1 and len(row["alt"]) == 1
    ]
    indels = [
        row for row in records
        if row["alt"] != "." and len(row["ref"]) != len(row["alt"])
    ]
    snv_scores = _read_cadd_scores(snv_resource, snvs)
    indel_scores = _read_cadd_scores(indel_resource, indels)

    output_rows = []
    counts = Counter()
    for record in records:
        counts["input_records"] += 1
        if record["alt"] == ".":
            counts["no_alt"] += 1
            scores = None
            missing_reason = "no_alt"
        elif len(record["ref"]) == len(record["alt"]) == 1:
            counts["snv_records"] += 1
            scores = snv_scores.get(_variant_key(
                record["chrom"], record["pos"], record["ref"], record["alt"]
            ))
            missing_reason = "no_cadd_snv_row"
            if scores is not None:
                counts["snv_rows_matched"] += 1
        elif len(record["ref"]) != len(record["alt"]):
            counts["indel_records"] += 1
            scores = indel_scores.get(_variant_key(
                record["chrom"], record["pos"], record["ref"], record["alt"]
            ))
            missing_reason = "no_cadd_indel_row"
            if scores is not None:
                counts["indel_rows_matched"] += 1
        else:
            counts["unsupported_mnv"] += 1
            scores = None
            missing_reason = "no_mnv_resource"

        raw, phred = scores or ("", "")
        available = has_numeric_value(raw) and has_numeric_value(phred)
        if available:
            counts["scored"] += 1
            if len(record["ref"]) == len(record["alt"]) == 1:
                counts["snv_scored"] += 1
            elif record["alt"] != "." and len(record["ref"]) != len(record["alt"]):
                counts["indel_scored"] += 1
            missing_reason = ""
        elif scores is not None:
            missing_reason = "missing_numeric_score"
        output_rows.append(
            {
                **record,
                "CADD_raw": raw if has_numeric_value(raw) else "",
                "CADD_phred": phred if has_numeric_value(phred) else "",
                "available": str(available).lower(),
                "missing_reason": missing_reason,
            }
        )

    output = Path(out_dir) / "cadd_scores.tsv"
    no_alt_log = Path(out_dir) / "cadd.no_alt.tsv"
    write_tsv(output, COLUMNS, output_rows)
    write_no_alt_log(no_alt_log, records)
    print(
        "[cadd] input={input_records} scored={scored} snv_records={snv_records} "
        "snv_matched={snv_rows_matched} snv_scored={snv_scored} "
        "indels={indel_records} indels_matched={indel_rows_matched} "
        "indels_scored={indel_scored} indels_no_score={indel_no_score} "
        "unsupported_mnv={unsupported_mnv} no_alt={no_alt}".format(
            indel_no_score=counts["indel_records"] - counts["indel_scored"],
            **counts,
        )
    )
    return {"cadd_table": str(output), "cadd_no_alt": str(no_alt_log)}
