import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from core.dbnsfp_adapter import (  # noqa: E402
    COVERAGE_COLUMNS,
    SCORE_COLUMNS,
    coverage_report,
    extract_scores,
    write_tsv,
)


def run(inputs, out_dir, params):
    global_cfg = params["global_cfg"]
    source = inputs["annovar_table"]
    resource = global_cfg.get(
        "dbnsfp42a_resource",
        "/mnt/d/genome_project/annovar/annovar/humandb/hg38_dbnsfp42a.txt",
    )
    rows = extract_scores(
        source,
        inputs.get("routed_tsv"),
        source_resource=source,
        resource_version="hg38_dbnsfp42a",
        build=global_cfg.get("genome_build", "hg38"),
    )
    score_path = os.path.join(out_dir, "dbnsfp42a_scores.tsv")
    coverage_path = os.path.join(out_dir, "dbnsfp42a_coverage.tsv")
    write_tsv(score_path, SCORE_COLUMNS, rows)
    write_tsv(coverage_path, COVERAGE_COLUMNS, coverage_report(rows))
    print(f"dbNSFP resource provenance: {resource}")
    return {"dbnsfp_scores": score_path, "dbnsfp_coverage": coverage_path}
