from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.build_task14_reports import build_task14_reports, read_tsv  # noqa: E402


def run(inputs, out_dir, params):
    features = read_tsv(inputs["m5_features"])
    dbscsnv_rows = read_tsv(inputs["dbscsnv_table"])
    config = params["global_cfg"]
    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = output_dir / "risk_coverage.tsv"
    svg_path = output_dir / "risk_coverage.svg"
    build_task14_reports(
        config=config,
        feature_rows=features,
        feature_path=Path(inputs["m5_features"]),
        raw_vcf=Path(config["raw_input"]),
        labels_path=Path(config["labels"]),
        snpeff_vcf=Path(inputs["snpeff_vcf"]),
        dbscsnv_rows=dbscsnv_rows,
        tsv_path=tsv_path,
        svg_path=svg_path,
    )
    print(
        f"risk-coverage and audit reports written: {tsv_path}, {svg_path}, "
        "reports/dataset_audit.md, reports/phase5_applicable_coverage.md, "
        "reports/synopsis_targets_table.md"
    )
    return {
        "risk_coverage_tsv": str(tsv_path),
        "risk_coverage_svg": str(svg_path),
    }
