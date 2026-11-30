from __future__ import annotations

from collections import Counter, defaultdict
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
    "transcript_id",
    "protein_variant",
    "am_pathogenicity",
    "am_class",
    "available",
    "missing_reason",
]


def _key(chrom: str, pos: str, ref: str, alt: str) -> tuple[str, str, str, str]:
    return chrom, pos, ref, alt


def run(inputs, out_dir, params):
    repo_root = Path(__file__).resolve().parents[2]
    resource = (
        repo_root
        / "resources"
        / "alphamissense"
        / "AlphaMissense_hg38_chr22.tsv.gz"
    )
    records = read_vcf_records(inputs["normalised_vcf"])
    snvs = [
        row for row in records
        if row["alt"] != "." and len(row["ref"]) == 1 and len(row["alt"]) == 1
    ]
    positions = {
        (resource_contig(row["chrom"], "chr"), int(row["pos"]))
        for row in snvs
    }
    matches: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for fields in iter_tabix_rows(resource, positions):
        if len(fields) < 10:
            raise ValueError(f"Malformed AlphaMissense row: {fields}")
        key = _key(fields[0], fields[1], fields[2], fields[3])
        matches[key].append(
            {
                "transcript_id": fields[6],
                "protein_variant": fields[7],
                "am_pathogenicity": fields[8],
                "am_class": fields[9],
            }
        )

    output_rows = []
    counts = Counter()
    scored_ids: set[str] = set()
    multi_transcript_ids: set[str] = set()
    for record in records:
        counts["input_records"] += 1
        if record["alt"] == ".":
            counts["no_alt"] += 1
            matches_for_variant = []
            missing_reason = "no_alt"
        elif len(record["ref"]) == len(record["alt"]) == 1:
            matches_for_variant = matches.get(
                _key(
                    resource_contig(record["chrom"], "chr"),
                    record["pos"],
                    record["ref"],
                    record["alt"],
                ),
                [],
            )
            missing_reason = "no_alphamissense_row"
        else:
            matches_for_variant = []
            missing_reason = "not_single_nucleotide"

        if len(matches_for_variant) > 1:
            multi_transcript_ids.add(record["VariationID"])
        if not matches_for_variant:
            output_rows.append(
                {
                    **record,
                    "transcript_id": "",
                    "protein_variant": "",
                    "am_pathogenicity": "",
                    "am_class": "",
                    "available": "false",
                    "missing_reason": missing_reason,
                }
            )
            continue

        for match in matches_for_variant:
            available = has_numeric_value(match["am_pathogenicity"])
            if available:
                scored_ids.add(record["VariationID"])
                counts["scored_rows"] += 1
            output_rows.append(
                {
                    **record,
                    **match,
                    "available": str(available).lower(),
                    "missing_reason": "" if available else "missing_numeric_score",
                }
            )

    counts["scored_variation_ids"] = len(scored_ids)
    counts["multiple_transcript_ids"] = len(multi_transcript_ids)
    output = Path(out_dir) / "alphamissense_scores.tsv"
    no_alt_log = Path(out_dir) / "alphamissense.no_alt.tsv"
    write_tsv(output, COLUMNS, output_rows)
    write_no_alt_log(no_alt_log, records)
    print(
        "[alphamissense] input={input_records} scored_variation_ids={scored_variation_ids} "
        "scored_rows={scored_rows} multiple_transcript_ids={multiple_transcript_ids} "
        "no_alt={no_alt}".format(**counts)
    )
    return {
        "alphamissense_table": str(output),
        "alphamissense_no_alt": str(no_alt_log),
    }
