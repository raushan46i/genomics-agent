from __future__ import annotations

import ast
import csv
import gzip
import math
import random
import re
import subprocess
import time
from pathlib import Path

from tools.acmg.run import _percentile_ci, _stratified_resamples


REPO_ROOT = Path(__file__).resolve().parents[2]
TIERS = (
    "Pathogenic",
    "Likely pathogenic",
    "VUS",
    "Likely benign",
    "Benign",
)
AGREEMENT_GROUPS = ("Pathogenic or likely pathogenic", "VUS", "Benign or likely benign")
CRITERIA = (
    "PVS1",
    *(f"PS{index}" for index in range(1, 6)),
    *(f"PM{index}" for index in range(1, 8)),
    *(f"PP{index}" for index in range(1, 7)),
    "BA1",
    *(f"BS{index}" for index in range(1, 6)),
    *(f"BP{index}" for index in range(1, 9)),
)
CALL_COLUMNS = (
    "VariationID",
    "chrom",
    "pos",
    "ref",
    "alt",
    "gene",
    "clinvar_annotation",
    "tier",
    *CRITERIA,
    "source_rows",
    "tier_conflict",
    "evidence",
)
SUMMARY_COLUMNS = ("metric", "value")
EVIDENCE_PATTERN = re.compile(
    r"^(?P<tier>Pathogenic|Likely pathogenic|Benign|Likely benign|"
    r"Uncertain significance|VUS)\s+"
    r"PVS1=(?P<pvs1>\d+)\s+PS=(?P<ps>\[[^\]]*\])\s+"
    r"PM=(?P<pm>\[[^\]]*\])\s+PP=(?P<pp>\[[^\]]*\])\s+"
    r"BA1=(?P<ba1>\d+)\s+BS=(?P<bs>\[[^\]]*\])\s+"
    r"BP=(?P<bp>\[[^\]]*\])"
)


def _read_tsv(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"TSV has no header: {path}")
        return list(reader)


def _write_tsv(path: str | Path, columns: tuple[str, ...], rows: list[dict]) -> None:
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _read_vcf(path: str | Path) -> tuple[list[str], list[dict[str, str]]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    headers: list[str] = []
    records: list[dict[str, str]] = []
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                headers.append(line if line.endswith("\n") else line + "\n")
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed normalized VCF row: {line.rstrip()}")
            if fields[2] in {"", "."}:
                raise ValueError(f"Normalized VCF record has no VariationID: {line.rstrip()}")
            if fields[4] == ".":
                continue
            if "," in fields[4]:
                raise ValueError(f"InterVar input is not split to single ALT alleles: {line.rstrip()}")
            records.append(
                {
                    "VariationID": fields[2],
                    "chrom": fields[0],
                    "pos": fields[1],
                    "ref": fields[3],
                    "alt": fields[4],
                    "line": line if line.endswith("\n") else line + "\n",
                }
            )
    ids = [row["VariationID"] for row in records]
    if len(ids) != len(set(ids)):
        raise ValueError("Normalized VCF contains duplicate VariationID values")
    return headers, records


def _write_batch_vcf(
    headers: list[str],
    selected: list[dict[str, str]],
    path: Path,
) -> None:
    with path.open("w", encoding="utf-8") as handle:
        handle.writelines(headers)
        handle.writelines(row["line"] for row in selected)


def _intervar_env_command(params: dict, command: list[str]) -> list[str]:
    return [
        str(Path(params["conda_executable"]).expanduser()),
        "run",
        "-n",
        str(params["environment"]),
        *command,
    ]


def _convert_to_avinput(
    vcf_path: Path,
    avinput_path: Path,
    selected: list[dict[str, str]],
    annovar_dir: Path,
    params: dict,
) -> None:
    command = _intervar_env_command(
        params,
        [
            "perl",
            str(annovar_dir / "convert2annovar.pl"),
            "-format",
            "vcf4",
            str(vcf_path),
        ],
    )
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode:
        raise RuntimeError(
            f"convert2annovar failed with exit code {result.returncode}:\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )
    converted = [
        line.split("\t")
        for line in result.stdout.splitlines()
        if line.strip() and not line.startswith("#")
    ]
    if len(converted) != len(selected):
        raise RuntimeError(
            "convert2annovar row count does not match normalized VCF records: "
            f"{len(converted)} != {len(selected)}"
        )
    with avinput_path.open("w", encoding="utf-8") as handle:
        for fields, record in zip(converted, selected, strict=True):
            if len(fields) < 5:
                raise RuntimeError(f"Malformed AVinput row from convert2annovar: {fields}")
            handle.write("\t".join((*fields[:5], record["VariationID"])) + "\n")


def parse_evidence(text: str) -> tuple[str, dict[str, int]]:
    normalized_text = re.sub(r"^InterVar:\s*", "", text.strip())
    match = EVIDENCE_PATTERN.match(normalized_text)
    if match is None:
        raise ValueError(f"Cannot parse InterVar evidence field: {text}")
    tier = match.group("tier")
    normalized_tier = "VUS" if tier == "Uncertain significance" else tier
    arrays = {
        "PS": ast.literal_eval(match.group("ps")),
        "PM": ast.literal_eval(match.group("pm")),
        "PP": ast.literal_eval(match.group("pp")),
        "BS": ast.literal_eval(match.group("bs")),
        "BP": ast.literal_eval(match.group("bp")),
    }
    criteria = {"PVS1": int(match.group("pvs1")), "BA1": int(match.group("ba1"))}
    for prefix, values in arrays.items():
        if not isinstance(values, list):
            raise ValueError(f"Malformed InterVar {prefix} criterion list: {values}")
        for index, value in enumerate(values, 1):
            criteria[f"{prefix}{index}"] = int(value)
    if set(criteria) != set(CRITERIA):
        raise ValueError("InterVar evidence did not include all expected criteria")
    return normalized_tier, criteria


def _native_rows(
    path: Path,
    expected_ids: set[str],
) -> tuple[dict[str, list[dict[str, str]]], int, int]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = [line.rstrip("\r\n").split("\t") for line in handle if line.strip()]
    if not rows:
        raise ValueError(f"InterVar output is empty: {path}")
    header = [value.lstrip("#").strip() for value in rows[0]]
    id_index = next(
        (index for index, name in enumerate(header) if name.startswith("Otherinfo")),
        None,
    )
    evidence_index = next(
        (index for index, name in enumerate(header) if "InterVar and Evidence" in name),
        None,
    )
    if id_index is None or evidence_index is None:
        raise ValueError(f"InterVar output lacks Otherinfo/evidence columns: {header}")
    indices = {
        "chrom": next((i for i, name in enumerate(header) if name in {"Chr", "Chrom"}), 0),
        "pos": next((i for i, name in enumerate(header) if name == "Start"), 1),
        "ref": next((i for i, name in enumerate(header) if name == "Ref"), 3),
        "alt": next((i for i, name in enumerate(header) if name == "Alt"), 4),
        "gene": next((i for i, name in enumerate(header) if name == "Ref.Gene"), None),
        "clinvar": next((i for i, name in enumerate(header) if "Clinvar" in name), None),
    }
    mapped: dict[str, list[dict[str, str]]] = {}
    unmapped_rows = 0
    native_count = 0
    for values in rows[1:]:
        if len(values) <= max(id_index, evidence_index):
            raise ValueError(f"Malformed InterVar output row in {path}: {values}")
        native_count += 1
        variation_id = values[id_index].strip().split(";", 1)[0]
        if variation_id not in expected_ids:
            unmapped_rows += 1
            continue
        evidence = values[evidence_index].strip()
        tier, criteria = parse_evidence(evidence)
        record = {
            "VariationID": variation_id,
            "chrom": values[indices["chrom"]],
            "pos": values[indices["pos"]],
            "ref": values[indices["ref"]],
            "alt": values[indices["alt"]],
            "gene": "" if indices["gene"] is None else values[indices["gene"]],
            "clinvar_annotation": (
                "" if indices["clinvar"] is None else values[indices["clinvar"]]
            ),
            "tier": tier,
            **{name: str(criteria[name]) for name in CRITERIA},
            "evidence": evidence,
        }
        mapped.setdefault(variation_id, []).append(record)
    return mapped, native_count, unmapped_rows


def _collapse_rows(rows: list[dict[str, str]]) -> dict[str, str]:
    tiers = {row["tier"] for row in rows}
    merged = dict(rows[0])
    for criterion in CRITERIA:
        merged[criterion] = str(int(any(row[criterion] == "1" for row in rows)))
    merged["source_rows"] = str(len(rows))
    merged["tier_conflict"] = str(int(len(tiers) > 1))
    merged["tier"] = next(iter(tiers)) if len(tiers) == 1 else "VUS"
    merged["gene"] = "|".join(sorted({row["gene"] for row in rows if row["gene"]}))
    merged["clinvar_annotation"] = "|".join(
        sorted({row["clinvar_annotation"] for row in rows if row["clinvar_annotation"]})
    )
    merged["evidence"] = " || ".join(row["evidence"] for row in rows)
    return merged


def _run_batch(
    batch_name: str,
    selected: list[dict[str, str]],
    headers: list[str],
    out_dir: Path,
    params: dict,
) -> tuple[dict[str, dict[str, str]], int, int, float]:
    started = time.monotonic()
    batch_dir = Path(out_dir).resolve() / batch_name
    batch_dir.mkdir(parents=True, exist_ok=True)
    vcf_path = batch_dir / f"{batch_name}.vcf"
    avinput_path = batch_dir / f"{batch_name}.avinput"
    _write_batch_vcf(headers, selected, vcf_path)
    annovar_dir = Path(params["annovar_dir"]).expanduser()
    _convert_to_avinput(vcf_path, avinput_path, selected, annovar_dir, params)

    intervar_dir = Path(params["dir"]).expanduser()
    config_file = Path(params["config_file"]).expanduser()
    if not config_file.is_absolute():
        config_file = REPO_ROOT / config_file
    prefix = batch_dir / "intervar"
    command = _intervar_env_command(
        params,
        [
            "python",
            str(intervar_dir / "Intervar.py"),
            "-c",
            str(config_file.resolve()),
            "-b",
            "hg38",
            "-i",
            str(avinput_path),
            "--input_type",
            "AVinput",
            "-o",
            str(prefix),
            "-t",
            str(params["intervar_db"]),
            "--table_annovar",
            str(annovar_dir / "table_annovar.pl"),
            "--annotate_variation",
            str(annovar_dir / "annotate_variation.pl"),
            "-d",
            str(Path(params["humandb"]).expanduser()),
        ],
    )
    result = subprocess.run(
        command,
        cwd=intervar_dir,
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed = time.monotonic() - started
    log_path = batch_dir / "intervar.log"
    log_path.write_text(
        f"command: {' '.join(command)}\n"
        f"exit_code: {result.returncode}\n"
        f"elapsed_seconds: {elapsed:.6f}\n"
        f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        encoding="utf-8",
    )
    if result.returncode:
        raise RuntimeError(
            f"InterVar failed with exit code {result.returncode}; see {log_path}\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )
    result_path = Path(f"{prefix}.hg38_multianno.txt.intervar")
    if not result_path.is_file():
        raise FileNotFoundError(
            f"InterVar did not create its expected output {result_path}; see {log_path}"
        )
    raw_calls, native_count, unmapped_rows = _native_rows(
        result_path, {row["VariationID"] for row in selected}
    )
    calls = {variation_id: _collapse_rows(rows) for variation_id, rows in raw_calls.items()}
    return calls, native_count, unmapped_rows, elapsed


def _tier_group(tier: str | None) -> str | None:
    if tier in {"Pathogenic", "Likely pathogenic"}:
        return AGREEMENT_GROUPS[0]
    if tier == "VUS":
        return AGREEMENT_GROUPS[1]
    if tier in {"Benign", "Likely benign"}:
        return AGREEMENT_GROUPS[2]
    return None


def _prediction(tier: str | None) -> int | None:
    if tier in {"Pathogenic", "Likely pathogenic"}:
        return 1
    if tier in {"Benign", "Likely benign"}:
        return 0
    return None


def _metrics(records: list[dict], replicates: int, seed: int) -> dict[str, str]:
    def values(selected: list[dict]) -> tuple[float | None, float | None, float | None]:
        called = [(int(row["label"]), _prediction(row.get("tier"))) for row in selected]
        called = [(label, pred) for label, pred in called if pred is not None]
        if not called:
            return None, None, None
        tp = sum(label == 1 and pred == 1 for label, pred in called)
        tn = sum(label == 0 and pred == 0 for label, pred in called)
        positives = sum(label == 1 for label, _pred in called)
        negatives = sum(label == 0 for label, _pred in called)
        return (
            sum(label == pred for label, pred in called) / len(called),
            None if not positives else tp / positives,
            None if not negatives else tn / negatives,
        )

    point = values(records)
    intervals: list[list[float]] = [[], [], []]
    for sample in _stratified_resamples(records, seed, replicates):
        for index, value in enumerate(values(sample)):
            if value is not None:
                intervals[index].append(value)

    def display(value: float | None) -> str:
        return "NA" if value is None else f"{value:.4f}"

    return {
        "records": str(len(records)),
        "non_vus_calls": str(sum(_prediction(row.get("tier")) is not None for row in records)),
        "accuracy": display(point[0]),
        "accuracy_ci95": _percentile_ci(intervals[0]),
        "sensitivity": display(point[1]),
        "sensitivity_ci95": _percentile_ci(intervals[1]),
        "specificity": display(point[2]),
        "specificity_ci95": _percentile_ci(intervals[2]),
    }


def _tier_statistics(
    records: list[dict],
    calls: dict[str, dict[str, str]],
    replicates: int,
    seed: int,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    def tier_of(record: dict) -> str:
        call = calls.get(str(record["VariationID"]))
        return "" if call is None else call["tier"]

    rows = []
    for tier in (*TIERS, "No call"):
        point = sum((tier_of(record) or "No call") == tier for record in records)
        boot = [
            sum((tier_of(record) or "No call") == tier for record in sample)
            for sample in _stratified_resamples(records, seed, replicates)
        ]
        rows.append(
            {
                "tier": tier,
                "count": str(point),
                "count_ci95": _percentile_ci([float(value) for value in boot]),
            }
        )

    def share(sample: list[dict]) -> float | None:
        called = [tier_of(record) for record in sample if tier_of(record)]
        if not called:
            return None
        return sum(tier == "VUS" for tier in called) / len(called)

    called = [tier_of(record) for record in records if tier_of(record)]
    values = [
        value
        for sample in _stratified_resamples(records, seed + 1, replicates)
        if (value := share(sample)) is not None
    ]
    vus_share = {
        "calls": str(len(called)),
        "vus_share": "NA" if not called else f"{sum(tier == 'VUS' for tier in called) / len(called):.4f}",
        "vus_share_ci95": _percentile_ci(values),
    }
    return rows, vus_share


def _cohen_kappa(records: list[dict], intervar: dict, acmg: dict) -> float | None:
    matrix = [[0 for _ in AGREEMENT_GROUPS] for _ in AGREEMENT_GROUPS]
    group_index = {value: index for index, value in enumerate(AGREEMENT_GROUPS)}
    for row in records:
        left = _tier_group(intervar.get(str(row["VariationID"]), {}).get("tier"))
        right = _tier_group(acmg.get(str(row["VariationID"]), {}).get("tier"))
        if left is not None and right is not None:
            matrix[group_index[left]][group_index[right]] += 1
    total = sum(map(sum, matrix))
    if total == 0:
        return None
    observed = sum(matrix[index][index] for index in range(3)) / total
    expected = sum(
        sum(matrix[index]) * sum(matrix[row][index] for row in range(3))
        for index in range(3)
    ) / (total * total)
    return None if math.isclose(expected, 1.0) else (observed - expected) / (1.0 - expected)


def _agreement_statistics(
    records: list[dict],
    intervar: dict[str, dict[str, str]],
    acmg: dict[str, dict[str, str]],
    replicates: int,
    seed: int,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    group_index = {value: index for index, value in enumerate(AGREEMENT_GROUPS)}
    matched = [
        row
        for row in records
        if _tier_group(intervar.get(str(row["VariationID"]), {}).get("tier")) is not None
        and _tier_group(acmg.get(str(row["VariationID"]), {}).get("tier")) is not None
    ]

    def cell_counts(sample: list[dict]) -> list[list[int]]:
        matrix = [[0 for _ in AGREEMENT_GROUPS] for _ in AGREEMENT_GROUPS]
        for row in sample:
            left = _tier_group(intervar[str(row["VariationID"])]["tier"])
            right = _tier_group(acmg[str(row["VariationID"])]["tier"])
            matrix[group_index[left]][group_index[right]] += 1
        return matrix

    point = cell_counts(matched)
    resamples = list(_stratified_resamples(matched, seed, replicates))
    rows = []
    for i, left in enumerate(AGREEMENT_GROUPS):
        for j, right in enumerate(AGREEMENT_GROUPS):
            bounds = [cell_counts(sample)[i][j] for sample in resamples]
            rows.append(
                {
                    "InterVar": left,
                    "ACMG": right,
                    "count": str(point[i][j]),
                    "count_ci95": _percentile_ci([float(value) for value in bounds]),
                }
            )
    kappas = [
        value
        for sample in resamples
        if (value := _cohen_kappa(sample, intervar, acmg)) is not None
    ]
    kappa = _cohen_kappa(matched, intervar, acmg)
    return rows, {
        "paired_records": str(len(matched)),
        "cohen_kappa": "NA" if kappa is None else f"{kappa:.4f}",
        "cohen_kappa_ci95": _percentile_ci(kappas),
    }


def _report(
    out_path: Path,
    version: str,
    timing: dict[str, str],
    calls: dict[str, dict[str, str]],
    native_count: int,
    unmapped_rows: int,
    test_records: list[dict],
    acmg: dict[str, dict[str, str]],
    replicates: int,
    seed: int,
) -> None:
    intervar_tiers, intervar_vus = _tier_statistics(
        test_records, calls, replicates, seed
    )
    acmg_tiers, acmg_vus = _tier_statistics(
        test_records, acmg, replicates, seed + 10
    )
    metric_rows = []
    for method, method_calls, method_seed in (
        ("InterVar", calls, seed + 20),
        ("Our ACMG layer", acmg, seed + 30),
    ):
        subsets = [("Overall", test_records)]
        subsets.extend(
            (
                group,
                [row for row in test_records if row["model_group"] == group],
            )
            for group in sorted({str(row["model_group"]) for row in test_records})
        )
        for index, (group, subset) in enumerate(subsets):
            scored = {
                str(row["VariationID"]): method_calls.get(
                    str(row["VariationID"]), {"tier": ""}
                )
                for row in subset
            }
            labelled = [
                {**row, "tier": scored[str(row["VariationID"])]["tier"]}
                for row in subset
            ]
            metric_rows.append(
                {
                    "method": method,
                    "group": group,
                    **_metrics(labelled, replicates, method_seed + index),
                }
            )

    agreement_rows, kappa = _agreement_statistics(
        test_records, calls, acmg, replicates, seed + 40
    )
    test_ids = {str(row["VariationID"]) for row in test_records}
    criteria_rows = []
    for index, criterion in enumerate(CRITERIA):
        all_fired = sum(row[criterion] == "1" for row in calls.values())
        test_calls = [row for key, row in calls.items() if key in test_ids]
        test_ci = [
            sum(
                calls.get(str(record["VariationID"]), {}).get(criterion) == "1"
                for record in sample
            )
            for sample in _stratified_resamples(
                test_records, seed + 50 + index, replicates
            )
        ]
        criteria_rows.append(
            {
                "criterion": criterion,
                "all_analyzed": str(all_fired),
                "test_split": str(sum(row[criterion] == "1" for row in test_calls)),
                "test_split_ci95": _percentile_ci([float(value) for value in test_ci]),
            }
        )
    lines = [
        "# Phase 6: InterVar comparison",
        "",
        f"InterVar version: `{version}`. Bootstrap resamples: {replicates}; seed: {seed}.",
        "",
        "## Runtime and mapping",
        "",
        "| Item | Value |",
        "|---|---:|",
        f"| Validation slice records | {timing['validation_records']} |",
        f"| Validation runtime (seconds) | {timing['validation_seconds']} |",
        f"| Estimated runtime for all eligible chr22 records (hours) | {timing['estimated_full_hours']} |",
        f"| Comparison run runtime (seconds) | {timing['comparison_seconds']} |",
        f"| Runtime limit (hours) | {timing['runtime_limit_hours']} |",
        f"| Run scope | {timing['run_scope']} |",
        f"| Requested records in run scope | {timing['requested_records']} |",
        f"| Labelled test records | {timing['test_labelled_records']} |",
        f"| Strict labelled records | {timing['strict_labelled_records']} |",
        f"| Unique mapped VariationIDs | {len(calls)} |",
        f"| Native InterVar output rows | {native_count} |",
        f"| Native rows that could not be mapped to VariationID | {unmapped_rows} |",
        f"| Requested VariationIDs without a mapped call | {timing['unmapped_variation_ids']} |",
        "",
        "When one VariationID produced multiple InterVar gene rows, criterion flags were combined with OR. "
        "If those rows had conflicting five-tier calls, the variant-level call is VUS; the output records "
        "the source-row count and conflict flag.",
        "",
        "## Test-split tier counts and VUS share",
        "",
        "Confidence intervals use a label-stratified bootstrap on the test split.",
        "",
        "| Method | Tier | Count | 95% CI |",
        "|---|---|---:|---|",
    ]
    for method, rows in (("InterVar", intervar_tiers), ("Our ACMG layer", acmg_tiers)):
        lines.extend(
            f"| {method} | {row['tier']} | {row['count']} | {row['count_ci95']} |"
            for row in rows
        )
    lines.extend(
        [
            "",
            "| Method | Calls with a tier | VUS share | 95% CI |",
            "|---|---:|---:|---|",
            f"| InterVar | {intervar_vus['calls']} | {intervar_vus['vus_share']} | {intervar_vus['vus_share_ci95']} |",
            f"| Our ACMG layer | {acmg_vus['calls']} | {acmg_vus['vus_share']} | {acmg_vus['vus_share_ci95']} |",
            "",
            "## Non-VUS classification metrics",
            "",
            "| Method | Subset | Test records | Non-VUS calls | Accuracy | 95% CI | Sensitivity | 95% CI | Specificity | 95% CI |",
            "|---|---|---:|---:|---:|---|---:|---|---:|---|",
        ]
    )
    lines.extend(
        f"| {row['method']} | {row['group']} | {row['records']} | {row['non_vus_calls']} | "
        f"{row['accuracy']} | {row['accuracy_ci95']} | {row['sensitivity']} | "
        f"{row['sensitivity_ci95']} | {row['specificity']} | {row['specificity_ci95']} |"
        for row in metric_rows
    )
    lines.extend(
        [
            "",
            "## Three-group agreement",
            "",
            f"Paired records: {kappa['paired_records']}. Cohen's kappa: {kappa['cohen_kappa']} "
            f"(95% CI {kappa['cohen_kappa_ci95']}).",
            "",
            "| InterVar \\ ACMG | Pathogenic or likely pathogenic | VUS | Benign or likely benign |",
            "|---|---:|---:|---:|",
        ]
    )
    by_cell = {(row["InterVar"], row["ACMG"]): row for row in agreement_rows}
    for left in AGREEMENT_GROUPS:
        cells = [by_cell[(left, right)] for right in AGREEMENT_GROUPS]
        lines.append(
            f"| {left} | "
            + " | ".join(f"{cell['count']} ({cell['count_ci95']})" for cell in cells)
            + " |"
        )
    lines.extend(
        [
            "",
            "## InterVar criterion frequency",
            "",
            "| Criterion | All analyzed variants | Test-split variants | Test-split count 95% CI |",
            "|---|---:|---:|---|",
        ]
    )
    lines.extend(
        f"| {row['criterion']} | {row['all_analyzed']} | {row['test_split']} | {row['test_split_ci95']} |"
        for row in criteria_rows
    )
    lines.extend(
        [
            "",
            "InterVar uses ClinVar-derived evidence, including PS1, PP5 and BP6. Its agreement with ClinVar "
            "labels is therefore circular; InterVar is a reference method, not an independent benchmark.",
            "",
        ]
    )
    out_path.write_text("\n".join(lines), encoding="utf-8")


def run(inputs, out_dir, params):
    global_config = params["global_cfg"]
    options = global_config["tools"]["intervar"]
    feature_rows = _read_tsv(inputs["m5_features"])
    acmg_rows = _read_tsv(inputs["acmg_table"])
    features_by_id = {row["VariationID"]: row for row in feature_rows}
    acmg_by_id = {row["VariationID"]: row for row in acmg_rows}
    if len(features_by_id) != len(feature_rows) or len(acmg_by_id) != len(acmg_rows):
        raise ValueError("Feature and ACMG tables must have unique VariationID values")
    if set(features_by_id) != set(acmg_by_id):
        raise ValueError("Feature and ACMG tables must contain the same VariationIDs")

    vcf_headers, vcf_records = _read_vcf(inputs["normalised_vcf"])
    vcf_by_id = {row["VariationID"]: row for row in vcf_records}
    if not set(vcf_by_id).issubset(features_by_id):
        raise ValueError("Normalized VCF contains VariationIDs absent from the feature table")
    records = list(vcf_records)
    sample_size = min(int(options["sample_size"]), len(records))
    sample_records = random.Random(int(options["seed"])).sample(records, sample_size)
    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    validation_calls, _native, _unmapped, validation_seconds = _run_batch(
        "validation",
        sample_records,
        vcf_headers,
        output_dir,
        options,
    )
    estimated_full_seconds = (
        validation_seconds * len(records) / sample_size if sample_size else 0.0
    )
    runtime_limit_seconds = float(options["runtime_limit_hours"]) * 3600
    if estimated_full_seconds > runtime_limit_seconds:
        target_ids = {
            variation_id
            for variation_id, row in features_by_id.items()
            if (
                row["split"] == "test" and row["label_broad"] in {"0", "1"}
            )
            or row["label_strict"] in {"0", "1"}
        }
        selected = [row for row in records if row["VariationID"] in target_ids]
        run_scope = "test split and strict labelled set only"
    else:
        selected = records
        run_scope = "all eligible normalized chr22 variants"
    calls, native_count, unmapped_rows, run_seconds = _run_batch(
        "comparison",
        selected,
        vcf_headers,
        output_dir,
        options,
    )

    test_records = [
        {
            "VariationID": row["VariationID"],
            "label": int(row["label_broad"]),
            "model_group": row["model_group"],
        }
        for row in acmg_rows
        if row["split"] == "test" and row["label_broad"] in {"0", "1"}
    ]
    timing = {
        "validation_records": str(sample_size),
        "validation_seconds": f"{validation_seconds:.2f}",
        "estimated_full_hours": f"{estimated_full_seconds / 3600:.4f}",
        "comparison_seconds": f"{run_seconds:.2f}",
        "runtime_limit_hours": str(options["runtime_limit_hours"]),
        "run_scope": run_scope,
        "requested_records": str(len(selected)),
        "test_labelled_records": str(len(test_records)),
        "strict_labelled_records": str(
            sum(row["label_strict"] in {"0", "1"} for row in feature_rows)
        ),
        "unmapped_variation_ids": str(
            len({row["VariationID"] for row in selected} - set(calls))
        ),
    }
    report_path = REPO_ROOT / "reports" / "phase6_intervar.md"
    _report(
        report_path,
        _intervar_version(Path(options["dir"]) / "Intervar.py"),
        timing,
        calls,
        native_count,
        unmapped_rows,
        test_records,
        acmg_by_id,
        int(options["bootstrap_replicates"]),
        int(options["seed"]),
    )
    call_rows = [calls[key] for key in sorted(calls)]
    _write_tsv(output_dir / "intervar_calls.tsv", CALL_COLUMNS, call_rows)
    summary_rows = [
        {"metric": name, "value": value}
        for name, value in timing.items()
    ]
    summary_rows.extend(
        [
            {"metric": "native_output_rows", "value": str(native_count)},
            {"metric": "mapped_variation_ids", "value": str(len(calls))},
            {"metric": "unmapped_native_rows", "value": str(unmapped_rows)},
            {"metric": "comparison_runtime_seconds", "value": f"{run_seconds:.2f}"},
            {"metric": "validation_output_ids", "value": str(len(validation_calls))},
        ]
    )
    _write_tsv(output_dir / "intervar_summary.tsv", SUMMARY_COLUMNS, summary_rows)
    print(
        f"InterVar validation={sample_size} records in {validation_seconds:.2f}s; "
        f"estimated chr22={estimated_full_seconds / 3600:.4f}h; "
        f"scope={run_scope}; mapped={len(calls)}; unmapped output rows={unmapped_rows}"
    )
    return {
        "intervar_calls": str(output_dir / "intervar_calls.tsv"),
        "intervar_summary": str(output_dir / "intervar_summary.tsv"),
    }


def _intervar_version(script: Path) -> str:
    source = script.read_text(encoding="utf-8")
    match = re.search(r'version\s*=\s*"""%prog\s+([^\n]+)', source)
    if match is None:
        raise ValueError(f"Could not determine InterVar version from {script}")
    return match.group(1).strip()
