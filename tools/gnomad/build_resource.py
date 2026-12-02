from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import pysam
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.chromosome import resolve_chromosome_config  # noqa: E402
RESOURCE_COLUMNS = (
    "chrom",
    "pos",
    "end",
    "ref",
    "alt",
    "VariationID",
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


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"TSV has no header: {path}")
        return list(reader)


def _parse_info(text: str) -> dict[str, str]:
    result = {}
    for item in text.split(";"):
        key, separator, value = item.partition("=")
        if key and separator:
            result[key] = value
    return result


def _per_alt(info: dict[str, str], field: str, alt_index: int) -> str:
    values = info.get(field, "")
    if not values:
        return ""
    items = values.split(",")
    if alt_index >= len(items) or items[alt_index] == ".":
        return ""
    return items[alt_index]


def _merged_query_intervals(
    query_positions: set[tuple[str, int]],
    max_gap: int,
) -> list[tuple[str, int, int]]:
    if max_gap < 0:
        raise ValueError(f"Query interval merge gap cannot be negative: {max_gap}")
    intervals = []
    current_chrom = None
    start_pos = end_pos = None
    for chrom, pos in sorted(query_positions):
        if (
            current_chrom == chrom
            and end_pos is not None
            and pos - end_pos <= max_gap
        ):
            end_pos = pos
            continue
        if current_chrom is not None:
            intervals.append((current_chrom, start_pos - 1, end_pos))
        current_chrom = chrom
        start_pos = end_pos = pos
    if current_chrom is not None:
        intervals.append((current_chrom, start_pos - 1, end_pos))
    return intervals


def _collect_source(
    source: str,
    vcf_path: str,
    query_keys: set[tuple[str, int, str, str]],
    bed_path: Path,
    temp_dir: Path,
    vcf_fields: dict[str, str],
) -> dict[tuple[str, int, str, str], dict[str, str]]:
    command = ["tabix", "-R", str(bed_path), vcf_path]
    matches: dict[tuple[str, int, str, str], dict[str, str]] = {}
    stderr_path = temp_dir / f"{source}.stderr"
    with stderr_path.open("w+", encoding="utf-8") as stderr_handle:
        process = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=stderr_handle,
            text=True,
            encoding="utf-8",
        )
        if process.stdout is None:
            raise RuntimeError(f"tabix did not create stdout for {source}")
        for line in process.stdout:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed gnomAD VCF record: {line.rstrip()}")
            chrom, pos_text, _record_id, ref, alt_text = fields[:5]
            pos = int(pos_text)
            info = _parse_info(fields[7])
            for alt_index, alt in enumerate(alt_text.split(",")):
                key = (chrom, pos, ref, alt)
                if key not in query_keys:
                    continue
                values = {
                    f"gnomad_{source}_found": "1",
                    f"gnomad_{source}_AF": _per_alt(
                        info, vcf_fields["global_af"], alt_index
                    ),
                    f"gnomad_{source}_grpmax": _per_alt(
                        info, vcf_fields["popmax_group"], alt_index
                    ),
                    f"gnomad_{source}_AF_grpmax": _per_alt(
                        info, vcf_fields["popmax_af"], alt_index
                    ),
                    f"gnomad_{source}_nhomalt": _per_alt(
                        info, vcf_fields["nhomalt"], alt_index
                    ),
                    f"gnomad_{source}_{vcf_fields['filter']}": fields[6],
                }
                previous = matches.get(key)
                if previous is not None:
                    if previous != values:
                        raise ValueError(f"Conflicting gnomAD records for allele: {key}")
                    continue
                matches[key] = values
        return_code = process.wait()
        stderr_handle.seek(0)
        stderr_text = stderr_handle.read().strip()
    if return_code:
        raise RuntimeError(
            f"Remote tabix failed for {source} (exit {return_code}): {stderr_text}"
        )
    print(f"{source}: matching split alleles={len(matches)}")
    return matches


def build_resource(
    source_files: dict[str, Path] | None = None,
    chromosome: str | None = None,
) -> Path:
    config = yaml.safe_load((REPO_ROOT / "config.yaml").read_text(encoding="utf-8"))
    chromosome = str(chromosome or config["chromosomes"][0])
    config = resolve_chromosome_config(config, chromosome)
    gnomad_config = config["gnomad"]
    feature_path = (
        REPO_ROOT
        / config["output_dir"]
        / "m5"
        / chromosome
        / "calibrated_features.tsv"
    )
    feature_rows = _read_tsv(feature_path)
    if len({row["VariationID"] for row in feature_rows}) != len(feature_rows):
        raise ValueError("Feature table contains duplicate VariationID values")
    chromosome = gnomad_config["chromosome"]
    query_keys = set()
    query_positions = set()
    for row in feature_rows:
        if row["chrom"] != chromosome:
            raise ValueError(
                f"Feature chromosome {row['chrom']} does not match {chromosome}"
            )
        if row["alt"] in {"", ".", "*"}:
            continue
        pos = int(row["pos"])
        key = (row["chrom"], pos, row["ref"], row["alt"])
        query_keys.add(key)
        query_positions.add((row["chrom"], pos))

    output_path = REPO_ROOT / gnomad_config["resource_table"]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="gnomad_v4_1_1_") as temporary:
        temp_dir = Path(temporary)
        bed_path = temp_dir / "variants.bed"
        with bed_path.open("w", encoding="utf-8", newline="") as handle:
            for chrom, start, end in _merged_query_intervals(
                query_positions,
                gnomad_config["interval_merge_gap_bp"],
            ):
                handle.write(f"{chrom}\t{start}\t{end}\n")

        source_matches = {}
        for source in ("exomes", "genomes"):
            source_matches[source] = _collect_source(
                source,
                str(
                    source_files[source]
                    if source_files and source in source_files
                    else gnomad_config["source_urls"][source]
                ),
                query_keys,
                bed_path,
                temp_dir,
                gnomad_config["fields"],
            )

        rows = []
        found_counts = Counter()
        for feature in feature_rows:
            pos = int(feature["pos"])
            key = (feature["chrom"], pos, feature["ref"], feature["alt"])
            row = {
                "chrom": feature["chrom"],
                "pos": str(pos),
                "end": str(pos),
                "ref": feature["ref"],
                "alt": feature["alt"],
                "VariationID": feature["VariationID"],
            }
            for source in ("exomes", "genomes"):
                values = source_matches[source].get(key)
                if values is None:
                    values = {
                        f"gnomad_{source}_{name}": ""
                        for name in (
                            "found",
                            "AF",
                            "grpmax",
                            "AF_grpmax",
                            "nhomalt",
                            "FILTER",
                        )
                    }
                    values[f"gnomad_{source}_found"] = "0"
                else:
                    found_counts[source] += 1
                row.update(values)
            rows.append(row)
        rows.sort(
            key=lambda row: (
                row["chrom"],
                int(row["pos"]),
                row["ref"],
                row["alt"],
                row["VariationID"],
            )
        )

        plain_path = temp_dir / f"gnomad_chr{chromosome}.tsv"
        with plain_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=RESOURCE_COLUMNS,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="raise",
            )
            writer.writeheader()
            writer.writerows(rows)

        temp_gzip = temp_dir / f"gnomad_chr{chromosome}.tsv.gz"
        pysam.tabix_compress(str(plain_path), str(temp_gzip), force=True)
        pysam.tabix_index(
            str(temp_gzip),
            seq_col=0,
            start_col=1,
            end_col=2,
            meta_char="#",
            line_skip=1,
            zerobased=False,
            force=True,
        )
        os.replace(temp_gzip, output_path)
        os.replace(
            Path(f"{temp_gzip}.tbi"),
            Path(f"{output_path}.tbi"),
        )
    print(
        f"resource rows={len(rows)}; exact allele matches exomes="
        f"{found_counts['exomes']}, genomes={found_counts['genomes']}; "
        f"table={output_path}"
    )
    return output_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--exomes-vcf", type=Path)
    parser.add_argument("--genomes-vcf", type=Path)
    parser.add_argument("--chromosome")
    args = parser.parse_args()
    source_files = None
    if args.exomes_vcf or args.genomes_vcf:
        if not args.exomes_vcf or not args.genomes_vcf:
            parser.error("--exomes-vcf and --genomes-vcf must be provided together")
        source_files = {
            "exomes": args.exomes_vcf,
            "genomes": args.genomes_vcf,
        }
    build_resource(source_files, args.chromosome)
