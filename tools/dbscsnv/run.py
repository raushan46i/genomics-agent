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
    "dbscSNV_ADA_SCORE",
    "dbscSNV_RF_SCORE",
    "available",
    "missing_reason",
]


def _key(chrom: str, pos: str, ref: str, alt: str) -> tuple[str, str, str, str]:
    return resource_contig(chrom), pos, ref, alt


def run(inputs, out_dir, params):
    repo_root = Path(__file__).resolve().parents[2]
    resource = Path(params["global_cfg"]["resource_paths"]["dbscsnv"])
    if not resource.is_absolute():
        resource = repo_root / resource
    records = read_vcf_records(inputs["normalised_vcf"])
    snvs = [
        row for row in records
        if row["alt"] != "." and len(row["ref"]) == 1 and len(row["alt"]) == 1
    ]
    positions = {
        (resource_contig(row["chrom"]), int(row["pos"]))
        for row in snvs
    }
    scores: dict[tuple[str, str, str, str], tuple[str, str]] = {}
    for fields in iter_tabix_rows(resource, positions):
        if len(fields) < 7:
            raise ValueError(f"Malformed dbscSNV11 row: {fields}")
        key = (fields[0], fields[1], fields[3], fields[4])
        value = (fields[5], fields[6])
        previous = scores.get(key)
        if previous is not None and previous != value:
            raise ValueError(f"Conflicting dbscSNV11 rows for {key}: {previous} and {value}")
        scores[key] = value

    output_rows = []
    counts = Counter()
    for record in records:
        counts["input_records"] += 1
        if record["alt"] == ".":
            counts["no_alt"] += 1
            score = None
            missing_reason = "no_alt"
        elif len(record["ref"]) == len(record["alt"]) == 1:
            score = scores.get(
                _key(record["chrom"], record["pos"], record["ref"], record["alt"])
            )
            missing_reason = "no_dbscsnv11_row"
            if score is not None:
                counts["rows_matched"] += 1
        else:
            score = None
            missing_reason = "not_single_nucleotide"

        ada, rf = score or ("", "")
        available = has_numeric_value(ada) or has_numeric_value(rf)
        if available:
            counts["scored"] += 1
            missing_reason = ""
        elif score is not None:
            missing_reason = "missing_numeric_score"
        output_rows.append(
            {
                **record,
                "dbscSNV_ADA_SCORE": ada if has_numeric_value(ada) else "",
                "dbscSNV_RF_SCORE": rf if has_numeric_value(rf) else "",
                "available": str(available).lower(),
                "missing_reason": missing_reason,
            }
        )

    output = Path(out_dir) / "dbscsnv_scores.tsv"
    no_alt_log = Path(out_dir) / "dbscsnv.no_alt.tsv"
    write_tsv(output, COLUMNS, output_rows)
    write_no_alt_log(no_alt_log, records)
    print(
        "[dbscsnv] input={input_records} scored={scored} rows_matched={rows_matched} "
        "no_alt={no_alt}".format(**counts)
    )
    return {"dbscsnv_table": str(output), "dbscsnv_no_alt": str(no_alt_log)}
