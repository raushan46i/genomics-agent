from __future__ import annotations

import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "reports" / "archive_v1.0" / "phase4_acmg.md"
CURRENT = ROOT / "reports" / "phase4_acmg.md"
OUTPUT = ROOT / "reports" / "gnomad_comparison.md"


def _tables_after(text: str, heading: str) -> list[list[dict[str, str]]]:
    if heading not in text:
        raise ValueError(f"Report section not found: {heading}")
    section = text.split(heading, 1)[1]
    lines = []
    for line in section.splitlines():
        if line.startswith("## "):
            break
        lines.append(line)
    tables = []
    block = []
    for line in lines + [""]:
        if line.strip().startswith("|"):
            block.append(line.strip())
        elif block:
            headers = [cell.strip() for cell in block[0].strip("|").split("|")]
            rows = []
            for table_line in block[1:]:
                values = [cell.strip() for cell in table_line.strip("|").split("|")]
                if all(set(value) <= {"-", ":"} for value in values):
                    continue
                if len(values) != len(headers):
                    raise ValueError(f"Malformed table row: {table_line}")
                rows.append(dict(zip(headers, values)))
            tables.append(rows)
            block = []
    if not tables:
        raise ValueError(f"Tables not found under {heading}")
    return tables


def _row(rows: list[dict[str, str]], column: str, value: str) -> dict[str, str]:
    match = next((row for row in rows if row.get(column) == value), None)
    if match is None:
        raise ValueError(f"Row {column}={value!r} not found")
    return match


def _non_vus(text: str) -> tuple[str, str, str]:
    match = re.search(
        r"Non-VUS share:\s*(\d+)\s*/\s*(\d+)\s*=\s*([\d.]+)%",
        text,
    )
    if not match:
        raise ValueError("Non-VUS share not found")
    return match.groups()


def _queue_size(text: str) -> tuple[str, str, str]:
    match = re.search(
        r"Queue size:\s*(\d+)\s*/\s*(\d+)\s*records\s*\(([\d.]+)%\)",
        text,
    )
    if not match:
        raise ValueError("Review queue size not found")
    return match.groups()


def _pm2_absent(text: str) -> tuple[str, str, str, str, str, str, str, str]:
    match = re.search(
        r"(?:AF fields were absent|No selected AF was available) for "
        r"(\d+) / (\d+) records \(([\d.]+)% of all records; "
        r"([\d.]+)% of PM2 calls\).*?test split, this was "
        r"(\d+) / (\d+) records \(([\d.]+)%; "
        r"([\d.]+)% of test PM2 calls\)",
        text,
    )
    if not match:
        raise ValueError("PM2 missing-AF shares not found")
    return match.groups()


def _metrics(text: str) -> tuple[dict[str, str], dict[str, dict[str, str]]]:
    overall = _row(
        _tables_after(text, "## Evidence-based coverage and classification")[0],
        "Method",
        "ACMG",
    )
    group_tables = _tables_after(text, "## Within-group non-VUS metrics")
    group_table = next(
        (table for table in group_tables if table and "ACMG accuracy (95% CI)" in table[0]),
        None,
    )
    if group_table is None:
        raise ValueError("Within-group ACMG metrics table not found")
    groups = {
        group: _row(group_table, "Model group", group)
        for group in ("loss_of_function", "missense")
    }
    return overall, groups


def _evidence(text: str) -> dict[str, dict[str, str]]:
    rows = _tables_after(text, "## Evidence-code usage")[0]
    return {
        code: _row(rows, "Evidence code", code)
        for code in ("PM2", "BS1", "BA1")
    }


def build_report() -> Path:
    old_text = ARCHIVE.read_text(encoding="utf-8")
    new_text = CURRENT.read_text(encoding="utf-8")
    old_tiers = _tables_after(old_text, "## Overall test-set tier counts")[0]
    new_tiers = _tables_after(new_text, "## Overall test-set tier counts")[0]
    old_overall, old_groups = _metrics(old_text)
    new_overall, new_groups = _metrics(new_text)
    old_evidence = _evidence(old_text)
    new_evidence = _evidence(new_text)
    old_pm2_absent = _pm2_absent(old_text)
    new_pm2_absent = _pm2_absent(new_text)
    old_queue = _queue_size(old_text)
    new_queue = _queue_size(new_text)
    old_non_vus = _non_vus(old_text)
    new_non_vus = _non_vus(new_text)
    old_pm2 = old_evidence["PM2"]
    new_pm2 = new_evidence["PM2"]

    def share(count: str, denominator: str) -> str:
        return f"{count} / {denominator} ({100 * int(count) / int(denominator):.4f}%)"

    lines = [
        "# gnomAD population-frequency change: test-set comparison",
        "",
        "Comparison of the pre-gnomAD archived ACMG report with the current report. "
        "Both evaluate the same TEST split; M5 and M6 were not retrained.",
        "",
        "## Tier counts",
        "",
        "| Tier | Before: records (95% CI) | With gnomAD: records (95% CI) |",
        "| --- | --- | --- |",
    ]
    for old_tier in old_tiers:
        new_tier = _row(new_tiers, "Tier", old_tier["Tier"])
        lines.append(
            f"| {old_tier['Tier']} | {old_tier['Records']} ({old_tier['95% CI']}) | "
            f"{new_tier['Records']} ({new_tier['95% CI']}) |"
        )
    lines.extend(
        [
            "",
            "## Non-VUS coverage",
            "",
            "| Version | Non-VUS calls | Test records | Share (95% CI) |",
            "| --- | ---: | ---: | --- |",
            f"| Before | {old_non_vus[0]} | {old_non_vus[1]} | "
            f"{next(line.split('95% CI ', 1)[1].split(')', 1)[0] for line in old_text.splitlines() if 'Non-VUS share:' in line)} |",
            f"| With gnomAD | {new_non_vus[0]} | {new_non_vus[1]} | "
            f"{next(line.split('95% CI ', 1)[1].split(')', 1)[0] for line in new_text.splitlines() if 'Non-VUS share:' in line)} |",
            "",
            "## Classification metrics among non-VUS calls",
            "",
            "| Group | Metric | Before (95% CI) | With gnomAD (95% CI) |",
            "| --- | --- | --- | --- |",
        ]
    )
    for group, old_metrics, new_metrics in [
        ("overall", old_overall, new_overall),
        *[
            (group, old_groups[group], new_groups[group])
            for group in ("loss_of_function", "missense")
        ],
    ]:
        for metric, ci_column in (
            ("Accuracy", "Accuracy 95% CI"),
            ("Sensitivity", "Sensitivity 95% CI"),
            ("Specificity", "Specificity 95% CI"),
        ):
            if group == "overall":
                old_value = f"{old_metrics[metric]} ({old_metrics[ci_column]})"
                new_value = f"{new_metrics[metric]} ({new_metrics[ci_column]})"
            else:
                group_column = f"ACMG {metric.lower()} (95% CI)"
                old_value = old_metrics[group_column]
                new_value = new_metrics[group_column]
            lines.append(
                f"| {group} | {metric} | {old_value} | {new_value} |"
            )
    lines.extend(
        [
            "",
            "## Evidence counts and review queue",
            "",
            "| Measure | Before | With gnomAD |",
            "| --- | ---: | ---: |",
            f"| PM2 calls, all records | {share(old_pm2['All records'], old_pm2_absent[1])} | "
            f"{share(new_pm2['All records'], new_pm2_absent[1])} |",
            f"| PM2 calls, test split | {share(old_pm2['Test split'], old_pm2_absent[5])} | "
            f"{share(new_pm2['Test split'], new_pm2_absent[5])} |",
            f"| PM2 calls with no selected AF, all records | "
            f"{old_pm2_absent[0]} / {old_pm2_absent[1]} "
            f"({old_pm2_absent[2]}%) | {new_pm2_absent[0]} / {new_pm2_absent[1]} "
            f"({new_pm2_absent[2]}%) |",
            f"| PM2 calls with no selected AF, test split | "
            f"{old_pm2_absent[4]} / {old_pm2_absent[5]} "
            f"({old_pm2_absent[6]}%) | {new_pm2_absent[4]} / {new_pm2_absent[5]} "
            f"({new_pm2_absent[6]}%) |",
            f"| BS1 calls, all / test | {old_evidence['BS1']['All records']} / "
            f"{old_evidence['BS1']['Test split']} | {new_evidence['BS1']['All records']} / "
            f"{new_evidence['BS1']['Test split']} |",
            f"| BA1 calls, all / test | {old_evidence['BA1']['All records']} / "
            f"{old_evidence['BA1']['Test split']} | {new_evidence['BA1']['All records']} / "
            f"{new_evidence['BA1']['Test split']} |",
            f"| High-priority review queue | {old_queue[0]} / {old_queue[1]} "
            f"({old_queue[2]}%) | {new_queue[0]} / {new_queue[1]} "
            f"({new_queue[2]}%) |",
            "",
            "The PM2 missing-AF percentages above use all records or all test records as "
            "denominators; PM2-call shares are also recorded in reports/phase4_acmg.md.",
            "",
        ]
    )
    OUTPUT.write_text("\n".join(lines), encoding="utf-8")
    return OUTPUT


if __name__ == "__main__":
    print(build_report())
