# genomics-agent: automated genome interpretation workflow

One VCF in, one command, final result out. No manual per-tool runs.

## Folder map
```
config.yaml            <- only file you normally edit
config/routing.yaml    <- router (M3) class table - match it with your synopsis
tools/<name>/          <- one folder per tool
    tool.yaml          <- what it consumes / produces
    run.py             <- how to run it
core/                  <- registry, dispatcher, SQLite store, CLI, router logic
workflow/Snakefile     <- builds rules automatically from tools/*/tool.yaml
data/input/            <- put sample.vcf.gz (+ .tbi) here
data/outputs/<tool>/<chrom>/   <- every tool's output (files live here)
data/genomics.db       <- SQLite: which tool made which output, where
test/synthetic.vcf     <- one variant per router class + one malformed line
tests/                 <- pytest
```

## Run (WSL2 + Conda)
```bash
conda env create -f environment.yaml && conda activate genomics-agent
pytest -q tests                                   # 7 tests should pass
snakemake -n --cores 4 --snakefile workflow/Snakefile            # dry run
snakemake --cores 4 --snakefile workflow/Snakefile               # real run
```
Resume after a failure: run the same command again.

## Already did M1/M2 manually?
Do not redo them. In `config.yaml`:
```yaml
existing:
  normalise: /path/chr{chrom}.normalised.vcf.gz
  snpeff:    /path/chr{chrom}.snpeff.vcf.gz
  annovar:   /path/chr{chrom}.hg38_multianno.txt
```
Those tools are skipped (file is linked and recorded in the DB); later tools use it.

## Add a new tool
1. `mkdir tools/mytool`
2. `tool.yaml`: `consumes: [snpeff_vcf]`, `produces: {my_scores: scores.tsv}`
3. `run.py`: `def run(inputs, out_dir, params): ... return {...}`
No other file changes. The Snakefile finds it. Two tools may not produce the same data type.

## Query outputs
```bash
python -m core.cli list                 # tools and their inputs/outputs
python -m core.cli artifacts            # everything recorded in SQLite
python -m core.cli run --tool router --chrom 22 --config config.yaml   # one tool
```

## Status
| Done and tested | Written, NOT yet tested on real data | Not built yet |
|---|---|---|
| core (registry, dispatcher, store, CLI), Snakefile, router M3, tests | normalise, annovar, snpeff wrappers | M4 panels, M5 calibration, M6 fusion, M7 ACMG, agent, reports, evaluation, hg19->hg38 liftover |

Check the real-tool wrappers on chr22 first (paths and genome name in `config.yaml`).
