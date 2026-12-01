# Project-II: deterministic genomic interpretation workflow

## Purpose and scope

Project-II automates annotation, variant routing, predictor score processing, M6 fusion, ACMG evidence evaluation, and deterministic reporting. The implemented and validated reference workflow is WSL2 + Conda, hg38, chromosome 22. `config.yaml` is the single runtime configuration file. Snakemake discovers the stages from `tools/*/tool.yaml`.

The pipeline does not make clinical decisions and does not call an LLM. **Research use only; not for clinical decisions.**

## Run

From the repository root:

```bash
source ~/miniconda3/etc/profile.d/conda.sh
conda activate genomics
snakemake --cores 4 --snakefile workflow/Snakefile
```

Create the environment once with `conda env create -f environment.yaml`. Run tests with `pytest -q tests` and inspect the planned DAG with `snakemake -n --cores 4 --snakefile workflow/Snakefile`. Change input, reference, ANNOVAR, SnpEff, and chromosome settings in `config.yaml`, not in individual tool scripts.

## One-time prerequisites

- ANNOVAR requires academic registration and its private archive download: <https://www.openbioinformatics.org/annovar/annovar_download_form.php>. Extract the archive and install hg38 `refGene` and `dbnsfp42a` in the configured `humandb` directory:

  ```bash
  perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar refGene humandb/
  perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar dbnsfp42a humandb/
  ```

- Download/build the chr22 CADD, AlphaMissense, and dbscSNV files using the commands in [README.md](README.md#one-time-setup). Verify local files against [`resources/manifest.yaml`](resources/manifest.yaml).
- Configure the input VCF and matching reference FASTA. The reference file and ANNOVAR databases are external and not checked into git.
- M6 model artifacts under `models/` are local and untracked. They are reused when present with their recorded metrics; the initial run without a complete cache trains M6 on TRAIN only.

## Current structure

```text
config.yaml                     single runtime configuration
config/routing.yaml              router rules
core/                            pipeline registry, dispatch, models, and storage
workflow/Snakefile               automatic tool DAG and final targets
tools/normalise/                 M1 prep-input/normalization
tools/annovar/, tools/snpeff/    M2 annotation
tools/router/                    M3 router
tools/cadd/                      CADD extraction
tools/alphamissense/             AlphaMissense extraction
tools/dbscsnv/                   dbscSNV extraction
tools/dbnsfp_adapter/             dbNSFP 4.2a adaptation
tools/m5/                        M5 calibration
tools/m6/                        M6 LightGBM fusion
tools/acmg/                      M7 evidence and review queue
tools/report/                    M8 HTML reports
reports/                         M9, ACMG, and cohort reporting
data/input/                       local source VCF and labels
data/outputs/<tool>/22/           workflow outputs
resources/                        local chr22 resources; manifest tracked
models/                           local M6 models; not tracked
tests/                            automated tests
docs/                             archived Phase 1 documents
```

## Module status

| Module | Purpose | Status |
|---|---|---|
| M1 | Input preparation and normalization | done and tested |
| M2 | ANNOVAR and SnpEff annotation | done and tested |
| M3 | Router | done and tested |
| M4 | Predictor score/resource coverage | partial |
| M5 | Calibration and weighted baselines | done and tested |
| M6 | LightGBM fusion and held-out evaluation | done and tested |
| M7 | Deterministic ACMG evidence | done and tested |
| M8 | Deterministic variant and cohort reports | done and tested |
| M9 | Bootstrap evaluation metrics | done and tested |
| Agent | LLM planning/reasoning layer | not built |

VEP, liftover, multi-chromosome runs, and the 1000G demo are **not built (future work)**. The workflow currently supports chr22/hg38 only. M4 remains partial because resource and predictor coverage is incomplete.

## Report-derived results

The report-derived coverage definitions and current held-out results are filled programmatically from `reports/evaluation_summary.md`, `reports/phase3_m9_metrics.md`, and `reports/phase4_acmg.md`.

<!-- GENERATED RESULTS START -->
### Coverage definitions

| Definition | Records | Percent of all records |
|---|---:|---:|
| Any predictor score | 90450 / 95318 | 94.8929% |
| M6 model call | 62684 / 95318 | 65.7630% |
| ACMG tier assigned, including VUS | 95272 / 95318 | 99.9517% |
| ACMG non-VUS | 51808 / 95318 | 54.3528% |

### Held-out prediction results

| Model | View | Accuracy (95% CI) | MCC (95% CI) | AUC (95% CI) |
|---|---|---|---|---|
| Class-only baseline | all_labelled | 0.9746 ([0.9719, 0.9774]) | 0.9092 ([0.8994, 0.9197]) | 0.9819 ([0.9794, 0.9843]) |
| M6 (iii) without ClinVar predictors | scored_only | 0.9762 ([0.9709, 0.9813]) | 0.9407 ([0.9272, 0.9533]) | 0.9958 ([0.9940, 0.9974]) |
| M6 (iii) without ClinVar predictors | all_labelled | 0.9892 ([0.9872, 0.9912]) | 0.9622 ([0.9550, 0.9690]) | 0.9964 ([0.9952, 0.9976]) |

### ACMG evidence evaluation

| Method | Non-VUS calls | Accuracy (95% CI) | Sensitivity (95% CI) | Specificity (95% CI) |
|---|---:|---|---|---|
| ACMG | 3616 | 0.9887 ([0.9851, 0.9920]) | 0.9897 ([0.9845, 0.9942]) | 0.9879 ([0.9831, 0.9923]) |
| Class-only baseline | 3616 | 0.9884 ([0.9848, 0.9917]) | 0.9903 ([0.9851, 0.9948]) | 0.9869 ([0.9816, 0.9918]) |

Values are taken directly from the linked reports. ACMG calls are evidence-based and do not replace expert review.
<!-- GENERATED RESULTS END -->

## Interpretation limits

The class-only baseline and overall accuracy must be interpreted alongside coverage, MCC, and AUC. The all-record columns include training records for some coverage definitions and are not held-out evaluation. M6 and weighted models have different coverage, missing scores are not clinical evidence, small/prior-only groups have limited metric support, and ClinVar-derived predictor signals create circularity. Most ClinVar loss-of-function labels were themselves assigned with PVS1; PVS1 is automatic and not gene-checked. AF sources are old and predictor annotations use dbNSFP 4.2a.

**Research use only; not for clinical decisions.**
