from __future__ import annotations

import gzip
import hashlib
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from importlib.metadata import version
from pathlib import Path

import pysam


REPO_ROOT = Path(__file__).resolve().parents[2]
INTERNAL_TAGS = ("TASK17_ID", "TASK17_ORIG_REF", "TASK17_ORIG_CHROM")
INFO_HEADERS = (
    '##INFO=<ID=TASK17_ID,Number=1,Type=Integer,Description="Internal liftover ID">',
    '##INFO=<ID=TASK17_ORIG_REF,Number=1,Type=String,Description="Input REF for liftover audit">',
    '##INFO=<ID=TASK17_ORIG_CHROM,Number=1,Type=String,Description="Input contig for liftover audit">',
)
SYMBOLIC_ALT = re.compile(r"^[ACGTNacgtn]+$")
FAIL_REASON = re.compile(r"^Fail\((.*)\)$")


def _open_vcf(path: str | Path):
    path = Path(path)
    if path.suffix.lower() in {".gz", ".bgz", ".bgzf"}:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def _normalize_rsid(value: str) -> str | None:
    value = value.strip()
    if not value or value == ".":
        return None
    if value.lower().startswith("rs"):
        return value.lower()
    if value.isdigit():
        return "rs" + value
    return None


def _source_rsids(identifier: str) -> set[str]:
    return {
        normalized
        for token in identifier.split(";")
        if (normalized := _normalize_rsid(token)) is not None
    }


def _clinvar_rsids(info: str) -> set[str]:
    for item in info.split(";"):
        if item.startswith("RS="):
            return {
                normalized
                for token in item[3:].split(",")
                if (normalized := _normalize_rsid(token)) is not None
            }
    return set()


def _load_clinvar(path: str | Path) -> dict[str, list[tuple[int, str, tuple[str, ...]]]]:
    by_rsid: dict[str, list[tuple[int, str, tuple[str, ...]]]] = {}
    with _open_vcf(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t", 8)
            if len(fields) < 8 or fields[0].removeprefix("chr") != "22":
                continue
            rsids = _clinvar_rsids(fields[7])
            if not rsids:
                continue
            record = (
                int(fields[1]),
                fields[3].upper(),
                tuple(alt.upper() for alt in fields[4].split(",")),
            )
            for rsid in rsids:
                by_rsid.setdefault(rsid, []).append(record)
    return by_rsid


def _has_symbolic_alt(alt_field: str) -> bool:
    if alt_field == ".":
        return False
    return any(
        allele == "*"
        or "[" in allele
        or "]" in allele
        or SYMBOLIC_ALT.fullmatch(allele) is None
        for allele in alt_field.split(",")
    )


def _position_match(
    rsids: set[str],
    position: int,
    clinvar: dict[str, list[tuple[int, str, tuple[str, ...]]]],
) -> list[tuple[int, str, tuple[str, ...]]]:
    return [
        variant
        for rsid in rsids
        for variant in clinvar.get(rsid, ())
        if variant[0] == position
    ]


def _prepare_input(
    source: str | Path,
    destination: Path,
    clinvar: dict[str, list[tuple[int, str, tuple[str, ...]]]],
) -> dict:
    stats = {
        "records_in": 0,
        "structural_dropped": 0,
        "pr_records": 0,
        "samples": 0,
        "pre_shared_rs_records": 0,
        "pre_position_records": 0,
        "pre_shared_rsids": set(),
        "input_contigs": Counter(),
    }
    headers_written = False
    with _open_vcf(source) as source_handle, destination.open("w", encoding="utf-8") as out:
        for line in source_handle:
            if line.startswith("#CHROM"):
                if any(tag in line for tag in INTERNAL_TAGS):
                    raise ValueError("Input VCF already contains reserved TASK17 INFO tags")
                out.writelines(header + "\n" for header in INFO_HEADERS)
                out.write(line)
                header_fields = line.rstrip("\r\n").split("\t")
                stats["samples"] = max(0, len(header_fields) - 9)
                headers_written = True
                continue
            if line.startswith("#"):
                out.write(line if line.endswith("\n") else line + "\n")
                continue
            if not headers_written:
                raise ValueError(f"VCF record found before #CHROM header in {source}")
            fields = line.rstrip("\r\n").split("\t", 8)
            if len(fields) < 8:
                raise ValueError(f"Malformed VCF record in {source}: {line.rstrip()}")
            stats["records_in"] += 1
            record_id = stats["records_in"]
            stats["input_contigs"][fields[0]] += 1
            info_items = [] if fields[7] == "." else fields[7].split(";")
            if "PR" in info_items:
                stats["pr_records"] += 1

            rsids = _source_rsids(fields[2])
            shared_rsids = rsids.intersection(clinvar)
            if shared_rsids:
                stats["pre_shared_rs_records"] += 1
                stats["pre_shared_rsids"].update(shared_rsids)
                if _position_match(rsids, int(fields[1]), clinvar):
                    stats["pre_position_records"] += 1

            if _has_symbolic_alt(fields[4]):
                stats["structural_dropped"] += 1
                continue

            fields[7] = ";".join(
                [
                    *info_items,
                    f"TASK17_ID={record_id}",
                    f"TASK17_ORIG_REF={fields[3]}",
                    f"TASK17_ORIG_CHROM={fields[0]}",
                ]
            )
            out.write("\t".join(fields) + "\n")
    if not headers_written:
        raise ValueError(f"VCF is missing a #CHROM header: {source}")
    return stats


def _internal_info(info: str) -> dict[str, str]:
    values = {}
    for item in info.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            if key in INTERNAL_TAGS:
                values[key] = value
    return values


def _allele_relation(
    ref: str,
    alts: tuple[str, ...],
    candidates: list[tuple[int, str, tuple[str, ...]]],
) -> str:
    for _position, clinvar_ref, clinvar_alts in candidates:
        if ref == clinvar_ref and any(alt in clinvar_alts for alt in alts):
            return "exact"
    for _position, clinvar_ref, clinvar_alts in candidates:
        if ref in clinvar_alts and any(alt == clinvar_ref for alt in alts):
            return "swapped"
    return "different"


def _strip_internal_info_and_audit(
    source: Path,
    destination: Path,
    reference: str | Path,
    clinvar: dict[str, list[tuple[int, str, tuple[str, ...]]]],
) -> dict:
    stats = {
        "lifted": 0,
        "ref_changed": 0,
        "ref_mismatches": 0,
        "renamed_records": 0,
        "output_contigs": Counter(),
        "post_shared_rs_records": 0,
        "post_position_records": 0,
        "post_exact_alleles": 0,
        "post_swapped_alleles": 0,
        "post_different_alleles": 0,
    }
    with pysam.FastaFile(str(reference)) as fasta, source.open(
        encoding="utf-8"
    ) as src, destination.open("w", encoding="utf-8") as out:
        for line in src:
            if line.startswith("##INFO=<ID=TASK17_"):
                continue
            if line.startswith("#"):
                out.write(line)
                continue
            fields = line.rstrip("\r\n").split("\t", 8)
            if len(fields) < 8:
                raise ValueError(f"Malformed CrossMap output record: {line.rstrip()}")
            info = _internal_info(fields[7])
            if "TASK17_ORIG_REF" not in info or "TASK17_ORIG_CHROM" not in info:
                raise ValueError("CrossMap output lost the internal liftover audit tags")
            stats["lifted"] += 1
            stats["ref_changed"] += fields[3].upper() != info["TASK17_ORIG_REF"].upper()
            stats["renamed_records"] += fields[0] != info["TASK17_ORIG_CHROM"]
            stats["output_contigs"][fields[0]] += 1
            position = int(fields[1])
            observed_ref = fasta.fetch(
                fields[0], position - 1, position - 1 + len(fields[3])
            ).upper()
            stats["ref_mismatches"] += observed_ref != fields[3].upper()

            rsids = _source_rsids(fields[2])
            shared_rsids = rsids.intersection(clinvar)
            if shared_rsids:
                stats["post_shared_rs_records"] += 1
                candidates = [
                    variant
                    for rsid in shared_rsids
                    for variant in clinvar[rsid]
                ]
                same_position = [
                    variant for variant in candidates if variant[0] == position
                ]
                if same_position:
                    stats["post_position_records"] += 1
                    relation = _allele_relation(
                        fields[3].upper(),
                        tuple(alt.upper() for alt in fields[4].split(",")),
                        same_position,
                    )
                    stats[f"post_{relation}_alleles"] += 1

            clean_info = [
                item
                for item in fields[7].split(";")
                if item.split("=", 1)[0] not in INTERNAL_TAGS
            ]
            fields[7] = ";".join(clean_info) if clean_info else "."
            out.write("\t".join(fields) + "\n")
    return stats


def _unmapped_reasons(path: Path) -> Counter:
    reasons = Counter()
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            reason = line.rstrip("\r\n").rsplit("\t", 1)[-1]
            match = FAIL_REASON.match(reason)
            reasons[f"Fail({match.group(1)})" if match else reason] += 1
    return reasons


def _run_checked(command: list[str]) -> subprocess.CompletedProcess:
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode:
        raise RuntimeError(
            f"Command failed with exit code {result.returncode}: {' '.join(command)}\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )
    return result


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_report(
    path: Path,
    input_vcf: Path,
    chain: Path,
    reference: Path,
    stats: dict,
    reasons: Counter,
    crossmap_version: str,
    crossmap_cli_version: str,
) -> None:
    lines = [
        "# Phase 7: GRCh37/hg19 to GRCh38 liftover",
        "",
        f"CrossMap package version: {crossmap_version}; executable reports "
        f"`{crossmap_cli_version}`.",
        "",
        "## Inputs and contig naming",
        "",
        "| Item | Value |",
        "|---|---|",
        f"| Input VCF | `{input_vcf}` |",
        f"| Input size (bytes) | {stats['input_size_bytes']} |",
        f"| Input build | {stats['input_build']} |",
        f"| Input samples | {stats['samples']} |",
        f"| Input records | {stats['records_in']} |",
        f"| PR flag records | {stats['pr_records']} / {stats['records_in']} |",
        f"| Chain URL | `{stats['chain_url']}` |",
        f"| Chain size (bytes) | {chain.stat().st_size} |",
        f"| Chain SHA-256 | `{_sha256(chain)}` |",
        f"| GRCh38 reference | `{reference}` |",
        f"| Input contigs | `{dict(stats['input_contigs'])}` |",
        f"| Output contigs | `{dict(stats['output_contigs'])}` |",
        f"| Records whose contig name changed | {stats['renamed_records']} |",
        "",
        "CrossMap was run with `--chromid l`, converting short contig names such as `22` "
        "to the target reference style `chr22`. The GRCh38 FASTA was supplied to CrossMap; "
        "its REF output was checked again against that FASTA.",
        "",
        "## Liftover counts",
        "",
        "| Metric | Records |",
        "|---|---:|",
        f"| Symbolic structural records dropped before lifting | {stats['structural_dropped']} |",
        f"| Lifted records | {stats['lifted']} |",
        f"| Unmapped records | {stats['unmapped']} |",
        f"| REF changed/corrected or strand-flipped by CrossMap | {stats['ref_changed']} |",
        f"| Lifted records still mismatching the GRCh38 reference | {stats['ref_mismatches']} |",
        "",
        "### CrossMap unmapped reasons",
        "",
        "| Reason | Records |",
        "|---|---:|",
    ]
    lines.extend(
        f"| `{reason}` | {count} |" for reason, count in sorted(reasons.items())
    )
    lines.extend(
        [
            "",
            "## ClinVar build-position check",
            "",
            "Records were matched by the 1000G VCF ID rsID and ClinVar `INFO/RS`; "
            "only rsID, position, REF, and ALT were compared. No clinical classification "
            "fields were read.",
            "",
            "| Check | Records |",
            "|---|---:|",
            f"| Before lift: source records sharing an rsID with ClinVar | {stats['pre_shared_rs_records']} |",
            f"| Before lift: those records sharing position | {stats['pre_position_records']} |",
            f"| Distinct shared rsIDs before lift | {stats['pre_shared_rsids']} |",
            f"| After lift: mapped records sharing an rsID | {stats['post_shared_rs_records']} |",
            f"| After lift: records sharing position | {stats['post_position_records']} |",
            f"| After lift: records sharing position, REF, and ALT | {stats['post_exact_alleles']} |",
            f"| After lift: swapped-allele records at shared positions | {stats['post_swapped_alleles']} |",
            f"| After lift: different-allele records at shared positions | {stats['post_different_alleles']} |",
            "",
            "## Limits",
            "",
            f"The input contains {stats['samples']} samples, not 100. Its `PR` flag marks "
            "the reference allele as provisional, so REF correction/check counts are relative "
            "to the GRCh38 reference and do not certify the source REF as definitive. The file "
            "contains variant sites and sample genotypes but no clinical labels, so no evaluation "
            "is possible. No annotation, scoring, or ACMG analysis was run.",
            "",
        ]
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def run(inputs, out_dir, params):
    config = params["global_cfg"]
    input_build = str(config.get("input_build", "GRCh38")).lower()
    if input_build not in {"grch37", "hg19"}:
        raise ValueError(f"Liftover requires input_build GRCh37 or hg19, got {input_build}")

    options = config["tools"]["liftover"]
    input_vcf = Path(options["input_vcf"]).expanduser().resolve()
    chain = Path(options["chain_file"]).expanduser()
    if not chain.is_absolute():
        chain = (REPO_ROOT / chain).resolve()
    reference = Path(config["reference_fasta"]).expanduser().resolve()
    for required in (input_vcf, chain, reference, Path(str(reference) + ".fai")):
        if not required.is_file():
            raise FileNotFoundError(f"Required liftover input does not exist: {required}")

    clinvar_path = Path(config["input_vcf"]).expanduser().resolve()
    if not clinvar_path.is_file():
        raise FileNotFoundError(f"ClinVar VCF does not exist: {clinvar_path}")
    clinvar = _load_clinvar(clinvar_path)
    output_dir = Path(out_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    lifted_vcf = output_dir / "lifted.vcf.gz"
    with tempfile.TemporaryDirectory(prefix="task17-liftover-") as tmp:
        temp_dir = Path(tmp)
        filtered_input = temp_dir / "input.filtered.vcf"
        crossmap_output = temp_dir / "crossmap.vcf"
        cleaned_output = temp_dir / "lifted.cleaned.vcf"
        stats = _prepare_input(input_vcf, filtered_input, clinvar)

        executable = str(options.get("crossmap_executable", "CrossMap"))
        if shutil.which(executable) is None:
            raise FileNotFoundError(f"CrossMap executable not found on PATH: {executable}")
        cli_version = _run_checked([executable, "--version"]).stdout.strip()
        _run_checked(
            [
                executable,
                "vcf",
                "--chromid",
                "l",
                str(chain),
                str(filtered_input),
                str(reference),
                str(crossmap_output),
            ]
        )
        unmapped_path = Path(str(crossmap_output) + ".unmap")
        if not crossmap_output.is_file() or not unmapped_path.is_file():
            raise RuntimeError("CrossMap did not create both mapped and unmapped VCF outputs")
        reasons = _unmapped_reasons(unmapped_path)
        stats["unmapped"] = sum(reasons.values())
        audit = _strip_internal_info_and_audit(
            crossmap_output, cleaned_output, reference, clinvar
        )
        stats.update(audit)

        sorted_result = _run_checked(
            ["bcftools", "sort", "-Oz", "-o", str(lifted_vcf), str(cleaned_output)]
        )
        del sorted_result
        _run_checked(["tabix", "-f", "-p", "vcf", str(lifted_vcf)])

    stats["input_size_bytes"] = input_vcf.stat().st_size
    stats["input_build"] = config.get("input_build", "GRCh38")
    stats["pre_shared_rsids"] = len(stats["pre_shared_rsids"])
    stats["chain_url"] = (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/"
        "hg19ToHg38.over.chain.gz"
    )
    _write_report(
        REPO_ROOT / "reports" / "phase7_liftover.md",
        input_vcf,
        chain,
        reference,
        stats,
        reasons,
        version("CrossMap"),
        cli_version,
    )
    return {
        "lifted_vcf": str(lifted_vcf),
        "lifted_vcf_index": str(lifted_vcf) + ".tbi",
    }
