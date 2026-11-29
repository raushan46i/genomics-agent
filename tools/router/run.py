import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from core.router_logic import route_vcf   # noqa: E402


def run(inputs, out_dir, params):
    table = params["global_cfg"].get("routing_table", "config/routing.yaml")
    out = os.path.join(out_dir, "routed.tsv")
    stats = route_vcf(inputs["snpeff_vcf"], table, out,
                      rejected_path=os.path.join(out_dir, "rejected.tsv"))
    print("router:", stats)
    return {"routed_tsv": out}
