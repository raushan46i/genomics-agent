"""Helpers shared by the chromosome-specific annotation tools."""

from __future__ import annotations

import csv
import gzip
import math
import subprocess
import tempfile
from pathlib import Path
from typing import Iterable, Iterator, Sequence


Variant = dict[str, str]


def read_vcf_records(path: str | Path) -> list[Variant]:
    vcf_path = Path(path)
    opener = gzip.open if vcf_path.suffix == ".gz" else open
    records: list[Variant] = []
    seen_ids: set[str] = set()
    with opener(vcf_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed VCF record in {vcf_path}: {line.rstrip()}")
            chrom, pos, variation_id, ref, alt = fields[:5]
            if not variation_id or variation_id == ".":
                raise ValueError(f"VCF record has no VariationID: {line.rstrip()}")
            if variation_id in seen_ids:
                raise ValueError(f"Duplicate VariationID in {vcf_path}: {variation_id}")
            if "," in alt:
                raise ValueError(f"Multiallelic VCF record was not normalized: {variation_id}")
            seen_ids.add(variation_id)
            records.append(
                {
                    "VariationID": variation_id,
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                }
            )
    return records


def resource_contig(chrom: str, prefix: str = "") -> str:
    if prefix == "chr":
        return chrom if chrom.startswith("chr") else f"chr{chrom}"
    if chrom.startswith("chr"):
        return chrom[3:]
    return chrom


def iter_tabix_rows(
    resource_path: str | Path,
    positions: Iterable[tuple[str, int]],
) -> Iterator[list[str]]:
    resource = Path(resource_path)
    if not resource.is_file():
        raise FileNotFoundError(f"Indexed resource is missing: {resource}")
    if not any(Path(str(resource) + suffix).is_file() for suffix in (".tbi", ".csi")):
        raise FileNotFoundError(f"Tabix index is missing for resource: {resource}")

    intervals = sorted(set(positions), key=lambda item: (item[0], item[1]))
    if not intervals:
        return

    with tempfile.TemporaryDirectory(prefix="variant-resource-") as tmp_dir:
        bed_path = Path(tmp_dir) / "query_regions.bed"
        result_path = Path(tmp_dir) / "query_rows.tsv"
        with bed_path.open("w", encoding="utf-8") as handle:
            for chrom, pos in intervals:
                handle.write(f"{chrom}\t{pos - 1}\t{pos}\n")
        with result_path.open("w", encoding="utf-8") as handle:
            subprocess.run(
                ["tabix", "-R", str(bed_path), str(resource)],
                stdout=handle,
                check=True,
                text=True,
            )
        with result_path.open(encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                yield line.rstrip("\r\n").split("\t")


def has_numeric_value(value: str) -> bool:
    if value in {"", ".", "NA"}:
        return False
    try:
        return math.isfinite(float(value))
    except ValueError:
        return False


def write_tsv(
    path: str | Path,
    columns: Sequence[str],
    rows: Iterable[dict[str, str]],
) -> None:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(columns),
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def write_no_alt_log(path: str | Path, records: Iterable[Variant]) -> int:
    no_alt = [record for record in records if record["alt"] == "."]
    write_tsv(
        path,
        ["CHROM", "POS", "VariationID", "REF", "ALT"],
        (
            {
                "CHROM": record["chrom"],
                "POS": record["pos"],
                "VariationID": record["VariationID"],
                "REF": record["ref"],
                "ALT": record["alt"],
            }
            for record in no_alt
        ),
    )
    return len(no_alt)
