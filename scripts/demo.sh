#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
source ~/miniconda3/etc/profile.d/conda.sh
conda activate genomics

python - <<'PY'
from pathlib import Path
import sys
import yaml

root = Path.cwd()
config = yaml.safe_load((root / "config.yaml").read_text(encoding="utf-8"))
missing = []


def check(label: str, configured_path: str | Path) -> None:
    path = Path(configured_path).expanduser()
    if not path.is_absolute():
        path = root / path
    if not path.exists():
        missing.append((label, path))
        print(f"MISSING: {label}: {path}")
    else:
        print(f"OK: {label}: {path}")


check("raw input VCF", config["raw_input"])
check("configured input VCF", config["input_vcf"])
check("input VCF index", f"{config['input_vcf']}.tbi")
check("reference FASTA", config["reference_fasta"])
check("reference FASTA index", f"{config['reference_fasta']}.fai")

annovar = config["tools"]["annovar"]
check("ANNOVAR directory", annovar["annovar_dir"])
check("ANNOVAR table_annovar.pl", Path(annovar["annovar_dir"]) / "table_annovar.pl")
check("ANNOVAR humandb directory", annovar["humandb"])
for protocol in annovar["protocols"].split(","):
    check(
        f"ANNOVAR {protocol} hg38 database",
        Path(annovar["humandb"]) / f"hg38_{protocol}.txt",
    )

snpeff_command = config["tools"]["snpeff"]["command"]
check("SnpEff command", snpeff_command)

manifest = yaml.safe_load((root / "resources" / "manifest.yaml").read_text(encoding="utf-8"))
for resource in manifest["resources"]:
    for entry in resource["files"]:
        check(resource["name"], entry["path"])

if missing:
    print(f"Missing prerequisites: {len(missing)}")
    sys.exit(1)
PY

snakemake --cores 4 --snakefile workflow/Snakefile

python - <<'PY'
from pathlib import Path
import yaml

root = Path.cwd()
config = yaml.safe_load((root / "config.yaml").read_text(encoding="utf-8"))
chrom = str(config["chromosomes"][0])
output_dir = Path(config.get("output_dir", "data/outputs"))
if not output_dir.is_absolute():
    output_dir = root / output_dir
report = output_dir / "report" / chrom / "cohort.html"
if not report.is_file():
    raise FileNotFoundError(f"Expected cohort report was not created: {report}")
print(f"Cohort report: {report}")
PY
