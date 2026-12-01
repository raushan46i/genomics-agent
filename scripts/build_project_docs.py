from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.build_evaluation_summary import _markdown_table


START = "<!-- GENERATED RESULTS START -->"
END = "<!-- GENERATED RESULTS END -->"


def _ci(value: str) -> str:
    value = value.strip()
    if value.startswith("[") and value.endswith("]"):
        inside = value[1:-1]
        if "," in inside:
            low, high = (part.strip() for part in inside.split(",", 1))
            return f"[{low}, {high}]"
    if "-" in value:
        low, high = value.split("-", 1)
        return f"[{low}, {high}]"
    return value


def _render_results() -> str:
    summary = (ROOT / "reports" / "evaluation_summary.md").read_text(
        encoding="utf-8"
    )
    m9 = (ROOT / "reports" / "phase3_m9_metrics.md").read_text(encoding="utf-8")
    phase4 = (ROOT / "reports" / "phase4_acmg.md").read_text(encoding="utf-8")
    coverage = _markdown_table(summary, "## Coverage definitions")
    overall = _markdown_table(m9, "## Overall held-out test metrics")
    acmg = _markdown_table(
        phase4, "## Evidence-based coverage and classification"
    )
    selected = [
        row
        for row in overall
        if (
            row["Model"] == "Class-only baseline" and row["View"] == "all_labelled"
        )
        or (
            row["Model"] == "M6 (iii) without ClinVar predictors"
            and row["View"] in {"scored_only", "all_labelled"}
        )
    ]

    lines = [
        "### Coverage definitions",
        "",
        "| Definition | Records | Percent of all records |",
        "|---|---:|---:|",
        *[
            f"| {row['Definition']} | {row['Records']} | {row['Percent of all records']} |"
            for row in coverage
        ],
        "",
        "### Held-out prediction results",
        "",
        "| Model | View | Accuracy (95% CI) | MCC (95% CI) | AUC (95% CI) |",
        "|---|---|---|---|---|",
        *[
            f"| {row['Model']} | {row['View']} | {row['Accuracy']} "
            f"({_ci(row['Accuracy 95% CI'])}) | {row['MCC']} "
            f"({_ci(row['MCC 95% CI'])}) | {row['AUC']} "
            f"({_ci(row['AUC 95% CI'])}) |"
            for row in selected
        ],
        "",
        "### ACMG evidence evaluation",
        "",
        "| Method | Non-VUS calls | Accuracy (95% CI) | Sensitivity (95% CI) | Specificity (95% CI) |",
        "|---|---:|---|---|---|",
        *[
            f"| {row['Method']} | {row['Evaluated non-VUS calls']} | "
            f"{row['Accuracy']} ({_ci(row['Accuracy 95% CI'])}) | "
            f"{row['Sensitivity']} ({_ci(row['Sensitivity 95% CI'])}) | "
            f"{row['Specificity']} ({_ci(row['Specificity 95% CI'])}) |"
            for row in acmg
        ],
        "",
        "Values are taken directly from the linked reports. ACMG calls are evidence-based and do not replace expert review.",
    ]
    return "\n".join(lines)


def build() -> None:
    result_section = _render_results()
    for relative_path in ("README.md", "PROJECT_INFO.md"):
        path = ROOT / relative_path
        text = path.read_text(encoding="utf-8")
        if text.count(START) != 1 or text.count(END) != 1:
            raise ValueError(f"Expected one generated-results block in {relative_path}")
        prefix, remainder = text.split(START, 1)
        _, suffix = remainder.split(END, 1)
        path.write_text(
            f"{prefix}{START}\n{result_section}\n{END}{suffix}",
            encoding="utf-8",
        )


if __name__ == "__main__":
    build()
