# Genomics agent

This repository contains a deterministic, Snakemake-driven variant annotation and evidence evaluation pipeline. The primary evaluation is **chr22 on hg38**; chr21 can be run as an external validation using the frozen chr22 M5/M6 models. The language-model agent, VEP, multi-chromosome runs, and the 1000G demo are not built.

**Research use only; not for clinical decisions.** ACMG evidence is rule-based, PVS1 is automatic and not gene-checked, population frequencies may be absent, and ClinVar-derived predictor signals create circularity.

## Run

Run commands from the repository root in WSL2. `config.yaml` is the single runtime configuration file. Set its input, reference, ANNOVAR, and SnpEff paths for your machine.

```bash
source ~/miniconda3/etc/profile.d/conda.sh
conda env create -f environment.yaml
conda activate genomics
pytest -q tests
snakemake -n --cores 4 --snakefile workflow/Snakefile
snakemake --cores 4 --snakefile workflow/Snakefile
```

For the already-created environment, activate it with:

```bash
source ~/miniconda3/etc/profile.d/conda.sh && conda activate genomics
```

The workflow discovers each tool from `tools/*/tool.yaml`; `workflow/Snakefile` builds the DAG and `rule all` requests the final report outputs. Existing M6 model artifacts under `models/` are reused when present together with their recorded metrics; that directory is intentionally not tracked. If the cache is absent, M6 is fit on TRAIN only. A successful repeated Snakemake command should report that all requested outputs are up to date.

### Add a predictor without changing the workflow

Create `tools/<predictor>/tool.yaml` with its input artifact types, uniquely named output artifact types, and a `scope.predictors` entry for each numeric score (`feature_column`, score range, variant type, and applicable router classes). Add a `catalog` block with its release/version, official source references, license/access note, and the ClinVar/HGMD training status plus the documentation reference. Implement the tool's `run.py` using the existing `run(inputs, out_dir, params)` contract and return the declared output names. The dispatcher and Snakefile discover the new tool and add its rule automatically; no edits to `core/dispatcher.py` or `workflow/Snakefile` are needed. Snakemake also regenerates and schema-validates [`registry/tool_registry.json`](registry/tool_registry.json) from tool metadata, router classes, and M5 direction records.

The current M5/M6 feature list is explicit in the model implementation. A new standalone predictor can enter the automatic tool DAG without changes to the existing pipeline, but including a genuinely new score in M5 calibration or M6 fusion still requires extending and validating those model feature definitions; the registry does not silently add an untested feature to a frozen model.

`scripts/demo.sh` checks configured inputs and external resources, runs the same Snakemake command, then prints the cohort report path.

### Run a single chromosome as external validation

The default remains `chromosomes: ["22"]` with `external_validation: false`. To validate one additional chromosome, prepare that chromosome's ClinVar VCF, GRCh38 reference FASTA, and chromosome-specific predictor slices at the paths in `chromosome_templates`. Set only its raw ClinVar source in `chromosome_overrides` when it does not follow the default template. Confirm each resource path resolves to the matching chromosome and that the frozen chr22 models are present in `models/`.

For chr21, the full headered, bgzipped ClinVar VCF is filtered by `scripts/prep_clinvar.py`. Build the compact gnomAD allele table after the M5 feature prefix has completed, then run the remaining rules:

```bash
source ~/miniconda3/etc/profile.d/conda.sh && conda activate genomics
snakemake --cores 4 --snakefile workflow/Snakefile data/outputs/m5/21/calibrated_features.tsv --config 'chromosomes=["21"]' external_validation=true
python tools/gnomad/build_resource.py --chromosome 21
snakemake --cores 4 --snakefile workflow/Snakefile --config 'chromosomes=["21"]' external_validation=true
```

This writes outputs below `data/outputs/<tool>/21/` and does not replace chr22 outputs or refit M5/M6. Run one chromosome per external-validation invocation; simultaneous multi-chromosome execution is not validated.

## One-time setup

1. Install Miniconda and create the environment above.
2. Register for ANNOVAR academic access at <https://www.openbioinformatics.org/annovar/annovar_download_form.php>. Download the archive using the link provided by ANNOVAR, then extract it in the path configured in `config.yaml`.
3. Download the two configured ANNOVAR hg38 databases into the configured `humandb` directory:

   ```bash
   perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar refGene humandb/
   perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar dbnsfp42a humandb/
   ```

4. Download the chr22 predictor resources. The commands below use the URLs recorded in [`resources/manifest.yaml`](resources/manifest.yaml); the CADD resources are queried by chromosome from their upstream tabix indexes.

   ```bash
   mkdir -p resources/cadd resources/alphamissense resources/dbscsnv
   tabix -h https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz 22 | bgzip -c > resources/cadd/CADD_v1.7_GRCh38_SNV_chr22.tsv.gz
   tabix -h https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/gnomad.genomes.r4.0.indel.tsv.gz 22 | bgzip -c > resources/cadd/CADD_v1.7_GRCh38_indel_chr22.tsv.gz
   tabix -f -s 1 -b 2 -e 2 resources/cadd/CADD_v1.7_GRCh38_SNV_chr22.tsv.gz
   tabix -f -s 1 -b 2 -e 2 resources/cadd/CADD_v1.7_GRCh38_indel_chr22.tsv.gz
   curl -L https://zenodo.org/api/records/8208688/files/AlphaMissense_hg38.tsv.gz/content -o /tmp/AlphaMissense_hg38.tsv.gz
   gzip -cd /tmp/AlphaMissense_hg38.tsv.gz | awk -F '\t' 'BEGIN { OFS = FS } /^#/ || $1 == "chr22" { print }' | bgzip -c > resources/alphamissense/AlphaMissense_hg38_chr22.tsv.gz
   tabix -f -s 1 -b 2 -e 2 resources/alphamissense/AlphaMissense_hg38_chr22.tsv.gz
   perl /mnt/d/genome_project/annovar/annovar/annotate_variation.pl -buildver hg38 -downdb -webfrom annovar dbscsnv11 /mnt/d/genome_project/annovar/annovar/humandb/
   gzip -cd /mnt/d/genome_project/annovar/annovar/humandb/hg38_dbscsnv11.txt.gz | awk -F '\t' 'BEGIN { OFS = FS } /^#/ || $1 == "22" { print }' | bgzip -c > resources/dbscsnv/dbscSNV11_hg38_chr22.tsv.gz
   tabix -f -s 1 -b 2 -e 3 resources/dbscsnv/dbscSNV11_hg38_chr22.tsv.gz
   ```

   These chromosome-specific files and the active ANNOVAR database files are checksummed in the manifest. The full AlphaMissense source is larger than its chr22 slice; remove the temporary full download after producing the slice if disk space is limited.

5. Confirm the paths in `config.yaml`: input VCF and index, hg38 reference FASTA, ANNOVAR executable/database directory, and SnpEff command/database. Resource files are expected under `resources/`.

## Repository map

```text
config.yaml                    one runtime configuration
config/routing.yaml             router class definitions
core/                           registry, dispatcher, stores, M5/M6 model logic
workflow/Snakefile              discovers tool rules and final targets
tools/normalise/                M1 input preparation (the prep-input stage)
tools/annovar/ tools/snpeff/    M2 annotation wrappers
tools/router/                   M3 consequence router
tools/cadd/                     CADD chr22 scoring
tools/alphamissense/            AlphaMissense chr22 scoring
tools/dbscsnv/                  dbscSNV chr22 scoring
tools/dbnsfp_adapter/           dbNSFP 4.2a feature extraction
tools/m5/                       M5 predictor calibration and baselines
tools/m6/                       M6 LightGBM fusion
tools/acmg/                     M7 deterministic ACMG evidence and review queue
tools/report/                   per-variant and cohort HTML reports
scripts/                        input preparation, report generation, demo
data/input/                     labelled chr22 VCF and label table (local inputs)
data/outputs/<tool>/<chrom>/    generated intermediate and final outputs
models/                         local M6 model artifacts; not tracked
resources/                       local predictor subsets; only the manifest is tracked
reports/                         evaluation, evidence, and generated cohort reports
docs/                            archived Phase 1 setup/execution documents
tests/                           focused pytest suite
```

## Module status

| Module | Purpose | Status |
|---|---|---|
| M1 | Input preparation and normalization | done and tested |
| M2 | ANNOVAR and SnpEff annotation | done and tested |
| M3 | Variant routing | done and tested |
| M4 | Predictor resources and score extraction | partial |
| M5 | Score calibration and weighted baselines | done and tested |
| M6 | LightGBM fusion and held-out evaluation | done and tested |
| M7 | Deterministic ACMG evidence and review queue | done and tested |
| M8 | Per-variant and cohort reports | done and tested |
| M9 | Evaluation metrics and bootstrap intervals | done and tested |
| LLM agent | Tool planning and generated clinical-style reasoning | not built |

VEP, liftover, multi-chromosome execution, and the 1000G demo are **not built (future work)**. The agent is not part of this deterministic pipeline; no LLM calls are made.

## Measured results

The current coverage, M9 held-out metrics, and ACMG evaluation below are generated from the existing reports rather than manually copied. Full tables and definitions are in [`reports/evaluation_summary.md`](reports/evaluation_summary.md), [`reports/phase3_m9_metrics.md`](reports/phase3_m9_metrics.md), and [`reports/phase4_acmg.md`](reports/phase4_acmg.md).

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

## Limitations

The primary benchmark is chr22/hg38; chr21 is an external chromosome scored with frozen chr22 models, not a prospective cohort. M4 has limited resource coverage; some records have no predictor score and some router groups are prior-only. The test set and positive-label counts are small in several groups. ClinVar-trained predictors introduce circularity; the VariationID split is a proxy for temporal separation, not a prospective cohort. PVS1 is automatic and not gene-checked, AF sources are old, and predictor annotations use dbNSFP 4.2a. VEP, multi-chromosome runs, and the LLM agent are not built.

**Research use only; not for clinical decisions.**
