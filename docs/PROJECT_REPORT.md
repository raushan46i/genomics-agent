# Genomics Agent: Project Report

## A deterministic genomic variant annotation and evidence-evaluation pipeline

**Project report covering system design, methodology, implementation, results, and future scope**

**Primary reference workflow:** GRCh38 / hg38, chromosome 22  
**Project type:** Bioinformatics workflow and research prototype  
**Primary output:** Reproducible annotations, calibrated predictor features, evidence tables, review queue, and HTML reports  
**Important notice:** This project is for research and educational use only. It is not a clinical diagnostic system and must not be used to make patient-care decisions.

---

## Abstract

Genomic variant interpretation involves several technically distinct tasks: normalizing variant representations, annotating consequences, gathering population and computational evidence, combining prediction scores, applying classification rules, and presenting the result in a form that can be inspected. A result from any one predictor is not, by itself, a clinical interpretation. This project implements a deterministic, modular workflow that makes these steps executable, traceable, and evaluable on a chromosome 22 ClinVar-derived cohort.

The pipeline uses Snakemake to discover and connect tool modules from metadata. Its main stages prepare and normalize input records, annotate variants with ANNOVAR and SnpEff, assign consequence-based router classes, extract predictor scores from CADD, AlphaMissense, dbscSNV, and dbNSFP, calibrate score direction and scale on training data, fit LightGBM fusion models, apply a configurable ACMG-style evidence point system, create a review queue, and generate evaluation and HTML reports. A small SQLite database records which tool produced which file; the biomedical data themselves are stored as VCF and tabular artifacts.

The main experiment uses hg38 chromosome 22. Project reports describe 95,318 feature-table rows and a held-out test split of 10,417 labelled records. The test split is based on ordered VariationID values and is intended as a proxy for temporal separation, not as a prospective or independent clinical cohort. In the held-out report, the M6 model variant that excludes ClinPred and AlphaMissense achieved an accuracy of 0.9892, Matthews correlation coefficient (MCC) of 0.9622, and area under the ROC curve (AUC) of 0.9964 when predictions were evaluated across all labelled test records. Its predictor-scored subset was smaller: 2,989 of 10,417 records (28.7%). The distinction between predictive performance and coverage is therefore essential. Among non-variant-of-uncertain-significance (non-VUS) test calls, the deterministic ACMG-style system reported accuracy 0.9890, sensitivity 0.9903, and specificity 0.9881 across 3,652 calls; these selective metrics do not describe all test records.

The findings demonstrate that a reproducible pipeline can integrate heterogeneous variant evidence and produce auditable research outputs. They do not establish clinical validity. Limitations include chromosome-specific scope, partial predictor coverage, small or prior-only router groups, reliance on ClinVar-derived training labels, potential circularity from predictor provenance, simplified and incompletely gene-aware ACMG rules, and the absence of prospective validation. Future work should prioritize independent cohorts and labels, more complete resource coverage, expanded chromosome validation, more faithful guideline implementation, data provenance, and human-factors evaluation before any clinical translation is considered.

**Keywords:** genomic variant, variant annotation, ClinVar, VCF, Snakemake, LightGBM, ACMG evidence, predictor calibration, reproducibility, research workflow

**Length note:** This report is approximately 11,200 words. In a typical academic layout (A4, 12-point text, and 1.5 line spacing), it is intended to render at roughly 35–40 pages. The exact page count depends on the Markdown-to-document export tool, margins, and diagram/table layout.

---

## Contents

1. [Chapter 1 — Introduction](#chapter-1--introduction)
2. [Chapter 2 — Background and research gap](#chapter-2--background-and-research-gap)
3. [Chapter 3 — System design and methodology](#chapter-3--system-design-and-methodology)
4. [Chapter 4 — Implementation](#chapter-4--implementation)
5. [Chapter 5 — Results and discussion](#chapter-5--results-and-discussion)
6. [Chapter 6 — Conclusion and future scope](#chapter-6--conclusion-and-future-scope)
7. [Appendices](#appendices)

---

# Chapter 1 — Introduction

## 1.1 Project context

Modern sequencing can identify large numbers of genetic variants, but each record needs contextual interpretation. A variant call file (VCF) represents alleles in a particular reference assembly and representation. Its position, reference allele, alternate allele, consequence, population frequency, and annotation provenance all affect downstream evidence. Separate databases and prediction tools contribute different forms of information, often with different input requirements, score ranges, and assumptions.

This project addresses the engineering problem of making a multi-stage variant-analysis workflow repeatable and inspectable. It combines upstream annotation and predictor tools with project-local calibration, model fusion, rule-based evidence scoring, and reporting. The workflow is deterministic for fixed inputs, resource versions, configuration, and software environment, subject to the behavior of upstream tools and machine-level reproducibility.

Despite the repository name, the implemented primary pipeline is not an autonomous language-model agent. No language-model call or agentic tool-planning step is part of the production workflow. The operational system is a deterministic Snakemake workflow that executes declared tools and writes structured artifacts.

## 1.2 Problem statement

The central problem is that raw variant records and isolated predictor outputs are not directly comparable or self-explanatory. A research workflow needs to:

1. prepare valid, indexed and consistently represented variant records;
2. attach transcript consequences and gene annotations;
3. classify variants into consequence groups with explicit precedence;
4. retrieve heterogeneous scores and identify records for which scores are absent;
5. calibrate predictors without using held-out labels;
6. combine evidence while accounting for missing predictors and data leakage risk;
7. apply transparent, configurable evidence rules and identify cases for review;
8. evaluate outputs using documented denominators, baselines, and uncertainty estimates; and
9. preserve enough provenance to reproduce or investigate an output.

Failure at an early stage can affect every later stage. For example, a genome-build mismatch can invalidate reference-based annotation, while allele normalization differences can prevent exact joins to external resources. Missing scores can also create biased estimates if they are treated as confidently benign rather than as unavailable.

## 1.3 Aim

The aim is to build and evaluate a modular, deterministic research pipeline for chromosome 22 variant annotation and evidence evaluation, with explicit stage contracts, train-only model fitting, coverage accounting, structured reports, and a documented set of limitations.

## 1.4 Objectives

The project objectives are to:

- prepare ClinVar-derived chromosome records for workflow execution;
- normalize variant records and preserve identifiers used for label joins;
- annotate variants using ANNOVAR and SnpEff;
- map annotated consequences to explicit router classes;
- extract predictor scores from selected reference resources;
- create a feature table with labels, split membership, score values, and missingness;
- harmonize predictor direction and fit score calibrators on training data only;
- compare predictor baselines and three LightGBM model configurations;
- apply a deterministic, configurable ACMG-style evidence point system;
- generate a review queue and HTML output for cohort and selected variants;
- measure predictive metrics, confidence intervals, coverage, and subgroup limitations;
- make workflow extension points and important resource assumptions visible.

## 1.5 Research questions

The work is organized around these practical research questions:

1. Can heterogeneous variant annotation and predictor stages be composed into a reproducible artifact workflow without hard-coding every individual tool into the workflow definition?
2. Does combining calibrated predictor features improve discrimination over a class-only baseline on the project's chromosome 22 holdout?
3. How do predictor coverage and router-group imbalance affect the interpretation of aggregate performance?
4. Can a rule-based evidence layer and review queue produce outputs that are inspectable independently of the predictive model?
5. What methodological and implementation limitations prevent the current prototype from supporting clinical use?

These are project-scoped questions. The reported results should not be generalized to all genomic loci, populations, clinical settings, or variant types.

## 1.6 Scope

### Included

- GRCh38 / hg38 as the primary genome build.
- Chromosome 22 as the principal training and evaluation scope.
- Input preparation, normalization, annotation, consequence routing, score extraction, M5 calibration, M6 fusion, ACMG-style scoring, evaluation, and HTML reporting.
- A chromosome 21 external-validation path that uses frozen chromosome 22 models, where required inputs and resources are available.
- Optional or conditional modules such as InterVar and liftover, which are not part of the default run.

### Excluded or not established

- Clinical diagnosis, treatment recommendations, or patient-level decisions.
- A general-purpose whole-genome pipeline validated across every chromosome.
- A built language-model agent or autonomous planning layer.
- A prospective clinical cohort study.
- Comprehensive gene-specific interpretation, penetrance assessment, phenotype matching, or segregation analysis.
- A complete implementation of every ACMG/AMP criterion.
- A validated interactive web application; the current user-facing output is generated HTML, not a deployed UI.

## 1.7 Intended users and expected use

The project is intended for software and bioinformatics researchers who need to inspect a variant-processing pipeline, reproduce a research analysis in the configured environment, or extend an annotation tool through the existing metadata contract. A user should review the data source, genome build, resource release, model provenance, and output coverage before interpreting any result.

The HTML report and review queue are research aids. They are not substitutes for expert review, laboratory confirmation, phenotype context, current evidence curation, or clinical laboratory procedures.

## 1.8 Report organization

Chapter 1 sets out the project purpose and scope. Chapter 2 explains the workflow concepts and identifies the research and engineering gap from evidence in the repository. Chapter 3 describes the architecture, data flow, technologies, diagram models, dataset handling, and algorithms. Chapter 4 maps those methods to the codebase and explains module behavior, test strategy, challenges, and outputs. Chapter 5 reports results and discusses their interpretation and limits. Chapter 6 summarizes the contribution and proposes staged future work.

---

# Chapter 2 — Background and research gap

## 2.1 Variant-analysis workflow concepts

### 2.1.1 Variant representation and normalization

A sequence variant can have more than one equivalent representation, especially for insertions and deletions in repetitive sequence. A consistent representation is necessary for joining a project record to a reference resource. Normalization generally includes splitting multiallelic records when needed and left-aligning indels against the reference sequence. This project also retains variant identifiers for label linkage, while many annotations are matched using chromosome, position, reference allele, and alternate allele.

Normalization is not a cosmetic transformation. If a record is represented differently from the version used by a resource, an otherwise valid score can be missed. If the reference assembly or contig naming convention differs, the match may be wrong or absent.

### 2.1.2 Functional annotation

Functional annotation describes a variant's relationship to transcripts, genes, and sequence consequences. SnpEff supplies consequence annotations in the VCF `ANN` field. ANNOVAR supplies gene-oriented annotations and a dbNSFP database interface. These annotations are distinct from clinical classification: a consequence such as `missense_variant` describes a possible molecular effect, not whether the variant causes disease in a specific patient.

### 2.1.3 Computational predictors

Predictors estimate one or more variant properties, such as potential functional impact or splice alteration. The project integrates selected numeric fields from:

- **CADD**, including raw and PHRED-like scores;
- **AlphaMissense**, restricted here to missense single-nucleotide variants;
- **dbscSNV**, including ADA and random-forest (RF) splice scores;
- **dbNSFP 4.2a**, from which selected fields include SIFT, PolyPhen-2, REVEL, ClinPred, DANN, FATHMM-MKL, and dbNSFP CADD channels.

These tools differ in their domain, score direction, score range, missingness, release, and training-data provenance. Their scores should not simply be concatenated and assumed to share a scale or meaning.

### 2.1.4 Population frequency

Population allele frequency can provide evidence about whether a variant is sufficiently rare or common for a proposed disease mechanism. The project joins gnomAD v4.1.1 chromosome-specific data and can fall back to selected ClinVar INFO frequency fields. A frequency is not always available, and a missing frequency is not equivalent to a frequency of zero.

### 2.1.5 Clinical interpretation evidence

The implementation applies a configurable point system inspired by ACMG-style evidence strengths. Evidence codes include PVS1, PM2, PP3, BP4, BS1, and BA1. The software maps configured evidence weights into a total score and a tier. This is a project-specific deterministic rule layer. It does not claim to implement every guideline nuance or gene-specific specification.

## 2.2 Research and engineering gap

The project gap is framed narrowly from the repository's implemented scope and its measured artifacts. It is not a claim that no comparable tool exists.

### Gap A — disconnected stages and limited end-to-end traceability

Variant annotation resources, predictors, model fitting, evidence scoring, and reporting are often separate operations. In a multi-tool research project, manual execution can make ordering and provenance difficult to reproduce. This repository addresses that engineering gap by describing each tool's inputs and outputs in `tool.yaml`, constructing a directed acyclic graph (DAG), and recording output artifacts in a local catalog.

### Gap B — heterogeneous scores need calibrated comparison

Predictors do not share a common direction or scale. For example, SIFT's direction is lower-is-more-deleterious, while several other project predictors use higher-is-more-pathogenic direction. Missing scores are common and tool applicability varies by variant class. The project therefore calibrates scores using training labels, preserves missing-score flags, and reports applicable-resource coverage.

### Gap C — model performance can obscure coverage and class composition

An aggregate accuracy can be high when most examples belong to a class that is easy to classify, or when some groups have very few positive examples. The project evaluates a class-only baseline, reports MCC and AUC in addition to accuracy, presents subgroup results, uses confidence intervals, and marks low-support groups as prior-only or counts-only.

### Gap D — label and predictor provenance can introduce circularity

The project uses ClinVar-derived labels. Some predictors or calibrations may have used ClinVar data in their development or validation. The repository documents ClinPred's ClinVar training provenance and AlphaMissense's ClinVar calibration context, and it includes an M6 configuration that excludes ClinPred and AlphaMissense. This reduces one source of predictor dependence but does not make the target labels independent or remove all possible leakage.

### Gap E — rule outputs need a review path and clear limits

Automated outputs can create false confidence if uncertain or conflicting evidence is hidden. The implementation adds flags, confidence labels, prioritization criteria, and a review queue. However, the rules are simplified and PVS1 is explicitly automatic and not gene-checked. A review queue is a safety-oriented reporting mechanism, not a clinical validation.

## 2.3 Evidence that motivates the gap

The repository includes audits that compare synopsis claims with the data-derived strict set. In the strict labelled set, the audit reports 8,752 records and finds that several stated proportions do not reproduce under the measured router-class or ClinVar consequence definitions. For example, the router missense class is 970 records (11.0832%) and the ClinVar `missense_variant` measure is 1,006 records (11.4945%); neither supports the synopsis claim of approximately 99 missense records out of 8,755. The audit explicitly avoids inferring a cause. This underscores the need to define denominators and consequence measures before interpreting summaries.

The resource audit also shows that a score being declared for a predictor does not imply full cohort coverage. In the strict-labelled set, AlphaMissense scores 821 of 960 eligible records (85.5208%) under its declared scope. CADD scores 6,544 of 8,703 eligible records (75.1925%). The dbscSNV match scope has 415 eligible records, all of which have numeric scores. These values illustrate why both all-record and eligible-record denominators are needed.

## 2.4 Contribution and novelty boundary

The project's contribution is primarily systems integration and evaluation methodology:

- metadata-driven tool discovery and DAG generation;
- a reproducible path from VCF preparation to reports;
- predictor metadata that records score scope and provenance;
- train-only score calibration and a no-ClinVar-predictor model variant;
- explicit treatment of prior-only classes and missing scores;
- a deterministic evidence layer with review flags;
- outputs that can be inspected as TSV, HTML, and evaluation reports.

The work should not be presented as a new biological predictor, a new clinical classification guideline, or a clinically validated diagnostic product. The meaningful research question is whether a transparent, assembled pipeline can perform and report consistently on the defined dataset, and what limitations remain.

---

# Chapter 3 — System design and methodology

## 3.1 Design principles

The design follows several principles:

1. **Explicit tool contracts:** Each tool declares consumed artifact types and produced filenames.
2. **File-based data flow:** Intermediate and final data are stored as VCF, TSV, JSON, or HTML artifacts.
3. **Automatic dependency construction:** A tool's declared inputs are connected to the tool that produces them.
4. **Train/test separation:** Calibration, model fitting, thresholds, and model selection use training data only.
5. **Missingness is data:** Unavailable predictor scores remain missing and are represented in feature tables rather than silently converted into a low score.
6. **Configuration over duplicated constants:** Runtime parameters are primarily collected in `config.yaml`, with routing classes in `config/routing.yaml`.
7. **Auditable outputs:** Evaluation reports include denominators and confidence intervals; ACMG outputs include evidence and flags.
8. **Safe scientific claims:** Coverage and scope are reported alongside metrics, and research-only limitations are repeated in documentation and reports.

## 3.2 High-level architecture

The system has five logical layers:

1. **Orchestration layer:** Snakemake reads configuration and builds the DAG from metadata.
2. **Execution layer:** The generic dispatcher loads and calls each tool module.
3. **Analysis layer:** Annotation, routing, score extraction, calibration, fusion, and evidence logic.
4. **Artifact and provenance layer:** Files are written under `data/outputs/<tool>/<chromosome>/`; SQLite records artifact metadata; registry JSON records tool metadata.
5. **Presentation and evaluation layer:** Scripts generate evaluation summaries, cohort reports, per-variant pages, and a review-queue index.

```mermaid
flowchart LR
    C[config.yaml] --> W[Snakemake workflow]
    Y[tools/*/tool.yaml] --> R[Tool registry]
    R --> W
    W --> D[core.dispatcher]
    D --> T[Tool run.py modules]
    T --> F[(VCF / TSV artifacts)]
    D --> S[(SQLite artifact catalog)]
    F --> E[Evaluation and report scripts]
    E --> H[HTML reports and TSV summaries]
    Y --> J[registry/tool_registry.json]
```

### 3.2.1 Core execution path

The workflow loads tool metadata, checks that each consumed artifact type has a producer, calculates final outputs as produced types that no downstream tool consumes, and creates a generic rule for each enabled tool. When a rule runs, the CLI requests a tool by name and chromosome. The dispatcher resolves input paths from producer metadata, loads the tool's `run.py`, passes inputs/output directory/parameters, verifies declared output files, and records the output paths.

This separates orchestration from tool-specific logic. The trade-off is that tool metadata must be correct: duplicate producers, missing producers, or undeclared output files cause workflow construction or execution errors.

## 3.3 Data-flow diagram

The following context diagram represents the system boundary. External tools and databases are invoked or read locally; the workflow itself manages project artifacts and does not provide direct clinical decisions.

```mermaid
flowchart LR
    User[Research user / operator] -->|Input VCF, configuration, resource paths| Pipeline[Genomic variant pipeline]
    Pipeline -->|Normalized records and annotations| Files[Local artifact files]
    Pipeline -->|Scores, evidence, metrics, review queue| Files
    Pipeline -->|Artifact metadata| Catalog[(SQLite catalog)]
    Resources[Reference genome, ANNOVAR, predictor resources, gnomAD] -->|Annotations and scores| Pipeline
    ClinVar[ClinVar source records and labels] -->|Input variants and benchmark labels| Pipeline
    Files -->|HTML and TSV reports| User
```

The next diagram expands the main analysis path.

```mermaid
flowchart TD
    A[Raw ClinVar VCF] --> B[Input preparation and labels]
    B --> C[Normalization]
    C --> D1[ANNOVAR]
    C --> D2[SnpEff]
    C --> D3[CADD]
    C --> D4[AlphaMissense]
    C --> D5[dbscSNV]
    D2 --> E[Consequence router]
    D1 --> F[dbNSFP adapter]
    E --> F
    C --> G[Feature-table construction]
    D3 --> G
    D4 --> G
    D5 --> G
    F --> G
    E --> G
    G --> H[M5 train-only calibration]
    H --> I[M6 LightGBM fusion and held-out predictions]
    H --> J[gnomAD population annotations]
    I --> K[ACMG-style evidence and review queue]
    J --> K
    D2 --> K
    K --> L[Evaluation summaries and HTML reports]
```

## 3.4 Component responsibilities

| Component | Responsibility | Main repository location |
|---|---|---|
| Configuration | Genome build, chromosome, paths, optional modes, thresholds, report settings | `config.yaml` |
| Routing rules | Consequence classes, precedence, fallback class | `config/routing.yaml` |
| Registry | Read metadata and map artifact types to producers | `core/registry.py` |
| Dispatcher | Resolve inputs, load tool module, invoke it, verify and catalog outputs | `core/dispatcher.py` |
| Workflow | Discover tools, build rules, select final targets, handle chromosome config | `workflow/Snakefile` |
| Normalization and annotation tools | Prepare normalized VCF and functional annotations | `tools/normalise/`, `tools/annovar/`, `tools/snpeff/` |
| Predictor tools | Query or adapt predictor sources | `tools/cadd/`, `tools/alphamissense/`, `tools/dbscsnv/`, `tools/dbnsfp_adapter/` |
| Modeling | Train-only calibration, baselines, M6 model fitting and evaluation | `core/m5_model.py`, `core/m6_model.py`, `tools/m5/`, `tools/m6/` |
| Evidence and reporting | Population frequency, deterministic evidence, review queue, HTML | `tools/gnomad/`, `tools/acmg/`, `tools/report/` |
| Tests | Verify parsing, routing, model safeguards, resources, reports, and registry | `tests/` |

## 3.5 Tool and technology stack

### 3.5.1 Workflow and programming environment

- **Python 3.11:** Tool wrappers, registry, dispatcher, model logic, report generation, and tests.
- **Snakemake 8 or later:** Dependency-aware workflow execution and incremental rebuilds.
- **Conda:** Reproducible environment declaration in `environment.yaml`.
- **PyYAML and JSON Schema:** Read configuration and validate the generated tool registry.
- **pytest:** Unit and integration-focused test suite.

### 3.5.2 Genomics utilities and annotation resources

- **bcftools and htslib:** VCF processing, bgzip compression, and tabix indexing.
- **SnpEff 5.4.0c with configured GRCh38 database 115:** Functional consequence annotations.
- **ANNOVAR:** Gene and database annotation; local installation and databases are external prerequisites.
- **CADD v1.7:** Chromosome-sliced SNV and indel scores.
- **AlphaMissense:** hg38 score table, selected to one transcript score per VariationID.
- **dbscSNV 11:** ADA and RF scores for matching splice-site SNVs.
- **dbNSFP 4.2a:** Predictor fields extracted via ANNOVAR output.
- **gnomAD v4.1.1:** Population frequency annotations.
- **CrossMap:** Declared for possible liftover use; liftover is conditional and is not the default path.

### 3.5.3 Machine-learning and analysis libraries

- **pandas and NumPy:** Feature table and numerical operations.
- **scikit-learn:** Stratified folds, grid search, isotonic calibration, and evaluation support.
- **LightGBM:** Gradient-boosted decision-tree fusion model.
- **joblib:** Local model artifact serialization.

Versions, data sources, and training-data notes should be taken from `environment.yaml`, resource manifests, individual tool metadata, and phase reports. External resource terms are not automatically determined by the project code; review each source's license and access conditions before redistribution.

## 3.6 Artifact and data model

The system is primarily a file-based pipeline, not a normalized relational database of patients, genes, and variants. VCF and TSV files hold the scientific records. The SQLite database is an artifact catalog.

### 3.6.1 Artifact catalog entities

The `artifacts` table records:

- an auto-incremented artifact record identifier;
- tool name;
- artifact type;
- file path;
- chromosome;
- source (`pipeline` or `existing`);
- creation timestamp.

This supports queries such as “what was the latest artifact of this type for chromosome 22?” It does not store a full immutable data snapshot, checksums, software environment, all input parameters, or a complete provenance graph. The file outputs and reports remain the primary scientific artifacts.

```mermaid
erDiagram
    TOOL ||--o{ ARTIFACT : produces
    ARTIFACT_TYPE ||--o{ ARTIFACT : classifies
    CHROMOSOME ||--o{ ARTIFACT : scopes
    TOOL {
        string name
        string metadata_path
    }
    ARTIFACT_TYPE {
        string type
        string expected_filename
    }
    CHROMOSOME {
        string identifier
    }
    ARTIFACT {
        integer id
        string tool
        string type
        string path
        string chrom
        string source
        datetime created_at
    }
```

The diagram is a conceptual view of the catalog, not a claim that `TOOL`, `ARTIFACT_TYPE`, and `CHROMOSOME` are separate SQLite tables. In implementation, these dimensions appear as columns and metadata values in the single `artifacts` table.

### 3.6.2 Variant feature record

The modeling feature table is keyed primarily by `VariationID` and includes:

- variant identity and normalized allele coordinates;
- router class and, for modeling, a grouped class;
- label fields and train/test split membership;
- predictor scores and calibrated feature columns;
- missing-score indicators;
- model prediction outputs in downstream tables.

Population annotations and evidence tables also use VariationID, while resource matches may use exact allele keys such as `(chrom, pos, ref, alt)`. The use of more than one key type is deliberate but requires validation: an ID-level label join and an allele-level population resource join are not interchangeable.

### 3.6.3 Important data contracts

1. A tool consumes declared artifact types, not arbitrary filenames.
2. Every produced type has one producer in the active registry.
3. Output filenames are declared in `tool.yaml`.
4. A tool must create each declared output or the dispatcher raises an error.
5. Existing external outputs can be supplied for supported single-output tools and are linked into expected output locations.
6. Variant labels are associated through VariationID; population-frequency joins use normalized allele identity.
7. A missing numeric score remains missing and should not be conflated with a benign score.

## 3.7 Workflow algorithm and scheduling

The workflow definition reads all `tools/*/tool.yaml` files, constructs an artifact-type-to-producer map, checks dependencies, and creates a generic Snakemake rule for each enabled tool. The final target set consists of artifacts that are produced but not consumed by another active tool, plus the generated tool registry. Snakemake then schedules each dependency once and can reuse outputs that are already up to date.

The registry build also uses tool metadata, routing configuration, M5 direction records, and a JSON Schema. This gives metadata a second use: it both schedules tools and supports a machine-readable inventory of the tool and predictor catalog.

Some tools are conditionally enabled. InterVar depends on configuration. Liftover is included for a GRCh37/hg19 input build. External-validation mode changes which prediction and reporting targets are active. Therefore “the pipeline” is not a single invariant DAG; it is a configured DAG with a documented default.

## 3.8 Dataset and preprocessing methodology

### 3.8.1 Source and scale

The main project source is ClinVar-derived chromosome 22 data. Reports describe 95,318 rows in the feature table, and the held-out test split contains 10,417 labelled records. The dataset audit reports 95,319 distinct VariationIDs in the raw ClinVar INFO VCF, while the feature-generation report describes 95,318 normalized feature rows. These counts refer to different processing artifacts and should not be silently treated as identical.

The strict labelled set used in one audit contains 8,752 records with exact Pathogenic or Benign labels. The feature preparation report also describes a broader labelled set of 34,723 scorable records used for the broad-label split. Labels, denominators, and filters therefore need to be stated alongside each metric.

### 3.8.2 Input preparation

The preparation script can handle UTF-16/UTF-8 input, CRLF line endings, files without a VCF header, chromosome filtering, contig naming normalization, compressed output, indexing, and label-table generation. Build detection can use ClinVar HGVS references; build values are also configured explicitly. GRCh37 data require liftover before the standard GRCh38 annotation path.

### 3.8.3 Normalized identity

Normalization creates a stable VCF representation for downstream tools and resource lookups. Multiallelic handling is important because some resources represent one value per alternate allele. The project preserves VariationID for label correspondence and uses normalized allele fields for exact population/resource matching. A single record's score can still be absent when the resource does not cover its variant type, class, coordinate, or allele.

### 3.8.4 Label policy and split

The repository's phase reports state that the broad-labelled scorable set contains 34,723 records. It sorts by numeric VariationID and assigns the oldest 70% (floor of 70%) to training and the newest 30% to test. The resulting broad-label test split contains 10,417 records: 1,802 pathogenic and 8,615 benign. This is a deterministic ordered-ID split, not a random split. It is described as a proxy for temporal separation, not a validated temporal cohort.

Twenty-three broad-labelled records without an alternate allele are marked not scorable and excluded from the split. Unlabelled records have no split value. The project also reports strict labels separately; broad and strict labels must not be mixed without explicit justification.

## 3.9 Router methodology

The router uses SnpEff consequence terms and configured INFO keys. It processes classes in order; an earlier class takes precedence. The configuration includes:

1. structural;
2. loss of function;
3. splice altering;
4. missense;
5. in-frame indel;
6. synonymous;
7. UTR/non-coding RNA;
8. intronic;
9. intergenic;
10. unclassified fallback.

Structural routing checks configured INFO keys such as `SVTYPE` and consequence terms. Symbolic alternate alleles can supply an inferred SVTYPE. An optional allele-length threshold exists but is disabled in the active configuration. Therefore allele length alone does not currently change routing.

Class assignment is deterministic, but it is a project-defined grouping and should not be interpreted as a complete transcript-aware or disease-mechanism classification. The router's output records the matched term or INFO key to support inspection.

## 3.10 Predictor feature methodology

The selected features include:

- SIFT score;
- PolyPhen-2 HDIV and HVAR scores;
- REVEL;
- ClinPred;
- dbNSFP CADD raw and PHRED channels;
- standalone CADD raw and PHRED channels;
- DANN;
- FATHMM-MKL coding score;
- AlphaMissense pathogenicity;
- dbscSNV ADA and RF scores.

The M5 code records each predictor's direction and candidate source fields. Some channels are explicitly marked as not included in the ensemble to avoid duplicate-method channels. The same apparent method can have different source columns. When multiple source columns are available for a predictor, the code follows an ordered fallback.

Tool metadata describes applicable classes and variant types. For instance, AlphaMissense is scoped to missense SNVs, while dbscSNV applies to SNVs that match its splice-site resource. A field's absence outside its applicability domain is not the same as a failed lookup inside the domain.

## 3.11 M5 calibration and baseline algorithms

M5 harmonizes predictor direction and scale using training examples. For a lower-is-more-pathogenic predictor, the value is direction-reversed before ranking. The method computes a training-derived rank-like value and uses isotonic regression to map scores to a calibrated pathogenicity probability when enough records are available. Calibration status is reported by group and predictor.

Key safeguards include:

- fit calibration using training records only;
- group-level calibration rather than assuming a single universal predictor distribution;
- explicit direction metadata;
- missing values kept as missing;
- minimum calibration record requirements;
- prior-only status for groups with too few pathogenic training records;
- diagnostic and baseline performance reports with scored-only and all-labelled views.

M5 also implements weighted predictor baselines. Calibration, ensemble weights, and thresholds are fit on training data. The code defines a no-ClinVar-predictor setting that excludes ClinPred and AlphaMissense. These are evaluation baselines and not independent clinical evidence.

For AUC with missing scores, missing-vs-scored pairs are treated as uninformative ties worth one-half pair credit rather than assigning a synthetic extremely low score. Scored records tied with each other also receive half credit. This corrects an earlier failure mode where missing values encoded as `-1` made the all-labelled AUC appear artificially poor.

## 3.12 M6 fusion-model algorithm

M6 trains three LightGBM binary classifiers:

- **M6 (i), with router:** Includes calibrated predictors and categorical router group.
- **M6 (ii), without router:** Includes calibrated predictors but omits router group.
- **M6 (iii), without ClinVar predictors:** Includes router group but excludes ClinPred and AlphaMissense.

For each configured predictor, the model feature frame includes the calibrated score and a missingness indicator. Missing numeric values are represented as `NaN`; missingness is separately encoded. Router group is categorical where included.

Training details in the project evaluation report:

- seed: `20250308`;
- five-fold shuffled stratified cross-validation;
- grid search scored by ROC AUC;
- class-weight balancing;
- deterministic, single-thread LightGBM;
- grid over `num_leaves`, `learning_rate`, `n_estimators`, and `min_child_samples`;
- out-of-fold predictions for isotonic calibration and threshold selection;
- MCC-based threshold selection on training out-of-fold data;
- held-out test labels are not used in model fitting, calibration, or threshold selection.

Groups with fewer than 30 TRAIN pathogenic records are prior-only. The evaluation report identifies intronic, synonymous, UTR/non-coding, and other groups among those that do not receive a fitted predictor model. For those groups, predictions use the training pathogenic prevalence. This is a deliberate guard against fitting unstable class-specific models, but it means all-record M6 metrics mix learned-model predictions with group-prior predictions.

Model artifacts are cached locally under `models/` and are not tracked as source. Reuse requires expected metadata and training metrics; missing or mismatched model artifacts raise errors rather than silently falling back to an alternate model.

## 3.13 ACMG-style evidence scoring algorithm

The evidence tool combines population-frequency data, annotations, and the selected M6 score with configured evidence rules. The default point strengths are:

| Evidence strength | Pathogenic points | Benign points |
|---|---:|---:|
| Very strong / standalone | +8 | -8 |
| Strong | +4 | -4 |
| Moderate | +2 | -2 |
| Supporting | +1 | -1 |

The active configuration includes:

- automatic PVS1-like consequence evidence for selected high-impact consequences;
- PM2-like rarity evidence when the selected AF is absent or below `0.0001`;
- BA1-like benign evidence above AF `0.05`, configured to force benign;
- BS1-like benign evidence above AF `0.01`;
- PP3/BP4-style computational evidence based on configured likelihood-ratio thresholds;
- tier boundaries for Pathogenic, Likely pathogenic, VUS, Likely benign, and Benign;
- review flags for boundary proximity, computational conflict, no predictor score, prior-only group, and no alternate allele;
- confidence labels based on flags and number/type of evidence categories.

Population frequency source priority is gnomAD first and ClinVar INFO fallback second. The selected gnomAD AF uses the configured population-maximum field. Missing frequency and a gnomAD entry with absent AF are separately recorded.

Important caveats:

- PVS1 is explicitly automatic and not gene-checked.
- PM2 may be triggered by an absent AF; the report warns that absent frequency is weak evidence.
- The project-specific points and boundaries are configurable and are not a complete reproduction of all ACMG/AMP guidance.
- M6-derived computational evidence can share dependencies with the training dataset and predictor provenance.
- Evidence categories and confidence labels are heuristic aids; they are not a substitute for expert interpretation.

## 3.14 Evaluation methodology

The held-out M9 evaluation uses 10,417 labelled test records and 1,000 stratified bootstrap replicates, with 95% percentile intervals and seed `20250308`. The test labels are kept out of calibration and model selection. Reports include:

- accuracy;
- Matthews correlation coefficient (MCC);
- ROC AUC;
- scored-only and all-labelled views;
- score coverage and unscored counts;
- per-group metrics when test support is adequate;
- counts-only status where minority-class counts are too small or the group is prior-only.

The ACMG evaluation is selective: accuracy, sensitivity, and specificity are computed among non-VUS evidence calls, where pathogenic and likely pathogenic are positive, and benign and likely benign are negative. VUS cases are not included in those classification metrics.

## 3.15 UML-style sequence diagram

```mermaid
sequenceDiagram
    participant SM as Snakemake
    participant DP as Dispatcher
    participant Tool as Tool module
    participant FS as Artifact files
    participant DB as SQLite catalog
    SM->>DP: run tool name + chromosome + config
    DP->>DP: load metadata and resolve dependencies
    DP->>FS: check required input artifacts
    DP->>Tool: run(inputs, output_directory, params)
    Tool->>FS: write declared outputs
    DP->>FS: verify expected outputs exist
    DP->>DB: record artifact type, path, chromosome, source
    DP-->>SM: return output paths
```

---

# Chapter 4 — Implementation

## 4.1 Repository structure

| Path | Important contents |
|---|---|
| `core/` | Registry, CLI, dispatcher, chromosome configuration, storage, router, M5 and M6 model logic |
| `tools/` | Self-contained tool packages, each with a `tool.yaml` and a `run.py` entry point |
| `workflow/Snakefile` | Dynamic tool-rule generation and final-target definition |
| `config.yaml` | Main runtime configuration and evidence thresholds |
| `config/routing.yaml` | Consequence-class routing rules |
| `registry/` | Generated JSON registry and validation schema |
| `scripts/` | ClinVar input preparation, feature building, report building, registry generation, and demo script |
| `resources/manifest.yaml` | Resource sources, versions, derived chromosome files, and recorded checksums |
| `data/input/` | Local input VCFs and label tables; machine/local data are not universally portable |
| `data/outputs/` | Generated intermediates and final outputs organized by tool and chromosome |
| `models/` | Local M6 model artifacts; not tracked as source |
| `reports/` | Dataset, coverage, evaluation, ACMG, resource, and phase reports |
| `tests/` | Unit and workflow-support tests |

The repo also contains archived or superseded database/output snapshots. They are not the authoritative source for a new run unless specifically selected in configuration.

## 4.2 Core modules

### 4.2.1 Registry (`core/registry.py`)

The registry scans `tools/*/tool.yaml`, loads each tool's declared name, consumed artifact types, produced artifact types, and directory, then builds a producer map. It rejects duplicate artifact producers and reports consumed types that lack a producer. This design makes adding a standalone tool largely metadata-driven.

### 4.2.2 Workflow (`workflow/Snakefile`)

The Snakefile:

1. loads `config.yaml`;
2. resolves chromosome-specific inputs and resources;
3. conditionally removes or modifies tools based on configuration;
4. validates dependencies;
5. creates the registry-generation rule;
6. defines `rule all` from active terminal artifacts; and
7. creates a rule per tool using metadata-defined inputs and outputs.

### 4.2.3 Dispatcher (`core/dispatcher.py`)

The dispatcher loads a tool module dynamically by metadata name, derives the expected output directory and filenames, resolves the producer for each consumed artifact, and ensures input files exist. It calls the common `run(inputs, out_dir, params)` contract. It then verifies every declared output and writes its artifact record into SQLite.

The `existing` configuration feature lets a researcher reuse a manually generated single-output artifact. The dispatcher links it into the expected output path and records its source as `existing`. This is a controlled interop feature, not a general mechanism for skipping arbitrary multi-output stages.

### 4.2.4 Store (`core/store.py`)

The store initializes a SQLite `artifacts` table and provides save, latest-artifact, and listing operations. It catalogs paths and execution metadata. It does not replace the VCF/TSV files and does not function as the system's primary variant database.

### 4.2.5 Router (`core/router_logic.py`)

The router parses the SnpEff ANN consequence terms, extracts INFO values, applies configured class precedence, derives symbolic `SVTYPE` where appropriate, and emits a TSV with class and `matched_by` fields. Malformed or no-allele records can be written to a rejected file. Structural length routing is optional and disabled by default.

## 4.3 Tool modules

### M1 — Input preparation and normalization

The ClinVar preparation script makes source records usable in the VCF pipeline. It handles encoding and line-ending variation, filters the requested chromosome, normalizes contig names, verifies supported contigs, prepares a header, creates compressed/indexed outputs, and extracts label fields. The normalise tool then creates the normalized VCF used by downstream tools.

The input and reference genome must agree. The default configuration is GRCh38; using GRCh37 inputs requires a correctly configured liftover path before downstream GRCh38 annotations.

### M2 — Functional annotation

ANNOVAR and SnpEff are separate tools that consume the normalized VCF. ANNOVAR produces a multi-annotation table using configured protocols. SnpEff annotates consequences and adds an ANN field that is consumed by the router and report generator. Their external installations, database files, and versions must be available locally.

### M3 — Consequence router

The router converts one or more SnpEff consequence terms into a project-defined class. Priority order is explicit in the routing config. Each record includes the chosen class, gene information when available, consequence terms, and the rule that matched.

### M4 — Predictor extraction and resource coverage

M4 is marked partial in project status because predictor coverage is incomplete. It includes:

- CADD score lookup from chromosome-sliced compressed tables;
- AlphaMissense lookup, choosing the highest numeric transcript score for a VariationID and applying deterministic tie-breaking;
- dbscSNV ADA/RF score lookup;
- dbNSFP field extraction from ANNOVAR output;
- coverage and no-ALT tables that expose unavailable records.

The resource manifest records releases and checksums for chromosome-specific resources. It also documents that large upstream databases are not necessarily checked into the repository.

### M5 — Calibration and baselines

M5 constructs the feature table, records direction rules, calibrates scores by group using training labels, handles insufficient-data groups as prior-only, and calculates benchmark baselines. It includes duplicate-channel handling and a no-ClinVar-predictor setting. The calibrated feature table retains missingness instead of treating absent scores as a numeric value.

### M6 — LightGBM fusion

M6 trains the three model variants described in Chapter 3. It caches models under `models/`, reports feature importance and selected parameters, calibrates OOF probabilities, chooses an OOF threshold, and evaluates the test split. Frozen models can be applied for external chromosome validation without refitting on that chromosome.

### M7 — ACMG-style evidence

The ACMG tool joins feature/model values with SnpEff effects and gnomAD annotations, applies configured rules, records point totals and tiers, and creates review flags and priorities. The separate review queue prioritizes conflicts, loss-of-function cases with benign evidence, and cases near tier boundaries under the configured policy.

### M8 — Reports

The report tool emits a cohort HTML report, an index of selected per-variant HTML pages, and supporting evaluation summaries. The current report generator is deterministic and based on prepared artifacts; it is not an interactive clinical application.

### M9 — Evaluation

Evaluation scripts calculate metrics and bootstrap intervals, summarize coverage, build comparison reports, and preserve counts-only indicators for unsupported subgroups. The project has dedicated reports for predictor coverage, model baselines, M6 metrics, ACMG metrics, InterVar comparison, gnomAD changes, and external chr21 checks.

### Optional modules

- **InterVar:** Optional comparison; `intervar_enabled` is false in the default configuration.
- **Liftover:** Conditional for GRCh37/hg19 input builds; not the ordinary GRCh38 workflow.
- **External validation report:** Used in the chromosome 21 frozen-model path.
- **Risk coverage:** Produces risk-coverage summaries for the primary report path.

The existence of a tool directory does not mean the tool is in the default run or validated for every input. Active workflow behavior is controlled by configuration and the Snakefile's conditional rules.

## 4.4 Important implementation logic

### 4.4.1 Tool metadata contract

A minimal tool declares a unique `name`, `consumes`, and `produces` mapping. Predictor tools can also declare scope, version, source references, license notes, and ClinVar/HGMD training status. The common execution entry point is:

```python
run(inputs, out_dir, params)
```

The returned mapping should agree with outputs declared in metadata, and every declared output must exist at the expected path when the function returns.

### 4.4.2 Feature assembly and keys

Feature creation joins source tables by VariationID where identity linkage is intended and preserves one row per expected feature-table record. Resource and population annotations use allele-level keys where appropriate. Tests cover feature-row uniqueness, score handling, and output shape. Input data with no ALT are retained in relevant tables where useful for accounting but excluded from scorable denominators.

### 4.4.3 Stable model behavior

The M6 classifier uses fixed random seeds, one LightGBM worker, deterministic configuration flags, stratified folds, and recorded model metadata. Cache reuse checks the seed, router inclusion, predictor list, and matching metrics. These checks reduce accidental reuse of a model trained under a different feature contract.

### 4.4.4 Report generation

The report generator escapes values inserted into HTML tables, creates cohort sections and selected variant pages, writes a TSV index, and includes warnings and evidence explanations. Report outputs are derived from the same tabular artifacts used by evaluation rather than an independent data store.

## 4.5 Technical challenges and solutions

| Challenge | Why it matters | Project solution | Remaining concern |
|---|---|---|---|
| Input encoding and line endings | Invalid text prevents VCF parsing | Detect UTF-16/UTF-8 and normalize line endings | Upstream format variations still require validation |
| Headerless or malformed source VCF | Tools expect a valid VCF structure | Preparation adds a VCF header and rejects malformed rows | Input-specific metadata may need more complete preservation |
| Genome build and contig naming | Wrong assembly invalidates coordinates | Build detection/configuration, chromosome normalization, GRCh38 lengths | A build label alone does not prove all records are assembly-consistent |
| Indel representation and multiallelic records | Equivalent alleles may not match resources | Normalize and split records before relevant joins | Resource representation and allele-specific annotations still need testing |
| Large external databases | Local execution can require substantial disk and setup | Chromosome slices, manifest checksums, explicit prerequisites | Full databases and access terms remain external dependencies |
| Partial predictor coverage | Missingness can bias conclusions | Score and eligibility coverage are reported; missing flags preserved | Coverage remains low for some model-facing outputs and groups |
| Inconsistent predictor scale/direction | Raw values are not directly comparable | Explicit direction harmonization and train-only calibration | Calibration remains dataset- and group-dependent |
| Imbalanced label distributions | Accuracy can look strong without useful discrimination | MCC, AUC, baselines, subgroup metrics, prior-only groups | Minority examples remain scarce in some groups |
| ClinVar-related circularity | Training labels and predictors may not be independent | M6 (iii) excludes ClinPred and AlphaMissense; provenance is documented | Outcome labels remain ClinVar-derived; other dependencies may remain |
| ACMG evidence complexity | Rules depend on context and gene-specific guidance | Configurable deterministic rules plus flags and review queue | Simplified rules, automatic PVS1, no clinical validation |
| Stale or incompatible model cache | Can silently invalidate evaluation | Check metadata and require model/report consistency | Users must preserve the corresponding model artifacts and reports |
| Machine-specific paths | Configuration may not run on another computer | Centralize paths in `config.yaml` and document setup | Local config still needs editing and resource checks |

## 4.6 Tests and verification approach

The test suite includes focused modules for:

- ACMG evidence and report behavior;
- dbNSFP adapter parsing;
- dispatcher and artifact handling;
- feature-table construction;
- gnomAD matching;
- InterVar and liftover integration;
- M5 calibration, score direction, missing values, and prior-only behavior;
- external resources;
- router behavior;
- tool registry generation and validation;
- VCF utility behavior.

Tests establish software invariants and regression behavior; they do not prove biological validity or clinical utility. A successful test suite does not establish that all input resources are current or that all external tool installations match the configured versions.

## 4.7 User-facing outputs and screenshots

There is no conventional interactive graphical user interface in the implemented workflow. The generated user-facing outputs are:

- cohort-level HTML report;
- selected per-variant HTML pages;
- a TSV index for selected pages;
- evidence table and review queue;
- evaluation and coverage reports.

The repository contains a generated cohort report at [`data/outputs/report/22/cohort.html`](../data/outputs/report/22/cohort.html). That HTML file is the most representative demonstration of the current output interface. No screenshot is embedded in this report: the project output is a generated HTML document rather than a standalone GUI, and no screenshot asset is supplied here. Screenshots can be added later if a browser capture is required for a presentation or thesis submission.

## 4.8 Reproducibility and operation

The repository README provides the operative setup instructions. In summary, a user should:

1. create and activate the Conda environment from `environment.yaml`;
2. install or obtain ANNOVAR and the required databases under applicable terms;
3. prepare reference and predictor resources and verify them against `resources/manifest.yaml`;
4. update all machine-specific paths in `config.yaml`;
5. run the focused test suite;
6. inspect the Snakemake dry-run DAG;
7. execute the workflow and inspect final outputs and reports.

Typical commands from the repository root are:

```bash
conda env create -f environment.yaml
conda activate genomics
pytest -q tests
snakemake -n --cores 4 --snakefile workflow/Snakefile
snakemake --cores 4 --snakefile workflow/Snakefile
```

The project defaults to chromosome 22. The README documents a separate chromosome 21 external-validation sequence that uses frozen chromosome 22 models and does not refit those models on chr21. A user should not infer multi-chromosome support or simultaneous chromosome execution from the existence of chromosome templates.

---

# Chapter 5 — Results and discussion

## 5.1 Results provenance and denominator policy

Results in this chapter are drawn from the repository's phase reports. The principal held-out model metrics are from `reports/phase3_m9_metrics.md`; ACMG metrics and tier counts are from `reports/phase4_acmg.md`; coverage scope is informed by the phase 2 and phase 5 reports. Every count must be interpreted with its source population and denominator.

The project contains multiple legitimate dataset counts because raw input, normalized feature rows, strict-labelled records, broad-labelled scorable records, test records, and predictor-eligible records are distinct sets. This report does not merge them into a single denominator.

## 5.2 Dataset composition

| Measure | Reported value | Meaning |
|---|---:|---|
| Raw ClinVar INFO VCF distinct VariationIDs | 95,319 | Audit count before using the feature-table row count |
| Feature table | 95,318 rows | M4/M5 feature artifact, one row per VariationID |
| Strict-labelled set | 8,752 | Exact Pathogenic or Benign labels in dataset audit |
| Broad-labelled scorable set | 34,723 | Broad labels after removing not-scorable no-ALT records |
| Held-out labelled test set | 10,417 | M9 and ACMG test evaluation |
| Test pathogenic / benign | 1,802 / 8,615 | Broad-label split class counts |

The difference between 95,319 raw VCF IDs and 95,318 feature rows is reported rather than silently reconciled. The available reports also describe one label VariationID absent from the normalized VCF. These details should be checked when regenerating the dataset or comparing report versions.

## 5.3 Predictor coverage

### 5.3.1 Union coverage

The M4 coverage report counts a record as scored if at least one selected numeric dbNSFP, CADD, AlphaMissense, or dbscSNV score is present. Categorical predictions do not count as numeric scores. No-ALT records are excluded from scorable denominators.

| Set | With at least one score | Without a score |
|---|---:|---:|
| All scorable records | 90,450 / 95,272 (94.9387%) | 4,822 |
| Strict-labelled records | 6,544 / 8,731 (74.9513%) | 2,187 |
| Broad-labelled records | 31,537 / 34,723 (90.8245%) | 3,186 |

The denominators are not identical to the full feature-table row count because no-ALT and not-scorable records are handled separately.

### 5.3.2 Applicable-scope coverage

| Tool / score | Eligible records | Scored / eligible | Eligible coverage |
|---|---:|---:|---:|
| AlphaMissense | 960 | 821 | 85.5208% |
| CADD PHRED | 8,703 | 6,544 | 75.1925% |
| dbNSFP REVEL | 960 | 931 | 96.9792% |
| dbNSFP ClinPred | 960 | 921 | 95.9375% |
| dbNSFP SIFT | 960 | 905 | 94.2708% |
| dbscSNV ADA | 415 | 415 | 100.0000% |
| dbscSNV RF | 415 | 415 | 100.0000% |

Some predictors have score values outside their declared scope in the extracted tables. The coverage report preserves those as data-quality signals rather than removing them from the all-record numerator. This is a useful audit feature, but it also means scope declarations and extraction behavior should be checked before interpreting downstream model input.

## 5.4 Held-out M6 and baseline metrics

### 5.4.1 Overall held-out results

The following results use 10,417 labelled test records. The scored-only view restricts evaluation to records covered by that model. The all-labelled view retains every test record; for M6, predictions for prior-only groups use training prevalence rather than a fitted predictor model.

| Model | View | Evaluated | Scored | Coverage | Accuracy (95% CI) | MCC (95% CI) | AUC (95% CI) |
|---|---|---:|---:|---:|---|---|---|
| Class-only baseline | all-labelled | 10,417 | 9,283 | 89.1139% | 0.9746 (0.9719–0.9774) | 0.9092 (0.8994–0.9197) | 0.9819 (0.9794–0.9843) |
| M6 (iii), without ClinVar predictors | scored-only | 2,989 | 2,989 | 28.6935% | 0.9762 (0.9709–0.9813) | 0.9407 (0.9272–0.9533) | 0.9958 (0.9940–0.9974) |
| M6 (iii), without ClinVar predictors | all-labelled | 10,417 | 2,989 | 28.6935% | 0.9892 (0.9872–0.9912) | 0.9622 (0.9550–0.9690) | 0.9964 (0.9952–0.9976) |

The class-only baseline's scored count reflects the evaluation report's predictor-score coverage column; its group-prior predictions can be evaluated across all test records. It is not a model that requires every row to have a predictor score.

### 5.4.2 Interpretation

On the reported test split, M6 (iii) has higher aggregate all-labelled MCC and AUC than the class-only baseline. Its all-labelled accuracy is also higher. This is an encouraging result for this specific dataset and split, but the result needs three qualifications:

1. **Coverage is much lower for M6's score-based predictions.** The M6 report lists 2,989 scored test records (28.6935%) for the M6 views, compared with 9,283 records with any predictor score in the broader score coverage column. These measures are not interchangeable.
2. **The all-labelled M6 view includes prior-only groups.** Several groups do not receive a fitted predictor model because their TRAIN pathogenic counts are below threshold. Their predictions use group prevalence.
3. **The split is not a prospective independent cohort.** VariationID order is used as a proxy for time; this does not guarantee independent evidence or eliminate dataset overlap in upstream predictor development.

The scored-only M6 result is more directly about the covered subset, but it is still affected by which records are scorable. It should not be interpreted as performance on a random or clinically representative subset.

### 5.4.3 Baseline behavior and class imbalance

The class-only baseline's confusion matrix is reported as 1,585 true positives, 48 false positives, 217 false negatives, and 8,567 true negatives. Its MCC is 0.9092. A high baseline accuracy is possible because the test set is imbalanced and because model groups have very different pathogenic prevalence. This is why the report includes MCC and AUC.

The class-only baseline has an especially limited interpretation within a group that contains only one observed class in the test set: the report assigns MCC 0 and AUC 0.5 in such cases. These values should not be mistaken for a well-powered estimate of model quality.

## 5.5 Group-level results and prior-only classes

The M9 training table identifies groups with fewer than 30 TRAIN pathogenic records as prior-only. These include:

| Modeling group | Train pathogenic | Train benign | Status |
|---|---:|---:|---|
| Intronic | 9 | 4,692 | Prior-only |
| Synonymous | 2 | 9,014 | Prior-only |
| UTR/non-coding | 11 | 2,294 | Prior-only |
| Other | 27 | 132 | Prior-only |

Missense, loss-of-function, and splice-altering groups have enough training pathogenic cases to fit their own model behavior under the implemented rule. Other small classes such as in-frame indels and intergenic variants have limited test support and are grouped under “other” in modeling.

For M6 (iii), reported scored-only subgroup results include:

| Group | Accuracy (95% CI) | MCC (95% CI) | AUC (95% CI) | Interpretation |
|---|---|---|---|---|
| Missense | 0.9659 (0.9571–0.9741) | 0.8194 (0.7717–0.8621) | 0.9870 (0.9807–0.9925) | Scored-only subgroup with 162 pathogenic and 1,311 benign test records |
| Splice-altering | 0.9891 (0.9830–0.9952) | 0.7586 (0.6116–0.8975) | 0.9755 (0.9462–0.9961) | Scored-only subgroup with 24 pathogenic and 852 benign test records |

The splice-altering MCC interval is notably wider than the overall interval because its minority class is much smaller. The high accuracy must be interpreted against that imbalance.

## 5.6 ACMG-style evaluation

### 5.6.1 Test-set tier distribution

| Tier | Test records | 95% bootstrap interval |
|---|---:|---:|
| Pathogenic | 423 | 390–459 |
| Likely pathogenic | 1,135 | 1,093–1,175 |
| VUS | 6,765 | 6,676–6,848 |
| Likely benign | 2,068 | 1,994–2,154 |
| Benign | 26 | 16–36 |
| No tier | 0 | 0 |

The system assigns a VUS tier to most test records. This is materially different from claiming that the system has made a decisive classification for all variants.

### 5.6.2 Selective non-VUS metrics

| Method | Non-VUS calls | Accuracy (95% CI) | Sensitivity (95% CI) | Specificity (95% CI) |
|---|---:|---|---|---|
| Project ACMG-style evidence rules | 3,652 | 0.9890 (0.9855–0.9923) | 0.9903 (0.9851–0.9948) | 0.9881 (0.9834–0.9924) |
| Class-only baseline, same subset | 3,652 | 0.9882 (0.9847–0.9915) | 0.9903 (0.9851–0.9948) | 0.9867 (0.9815–0.9919) |

Non-VUS coverage is 3,652 / 10,417 = 35.0581% (95% interval 34.2325–35.9029%). The classification metrics are conditional on being assigned a non-VUS tier. They are not whole-cohort sensitivity or accuracy and do not show whether VUS cases would later resolve correctly.

### 5.6.3 Evidence usage and AF availability

The ACMG report records 64,238 PM2 calls and 45,016 BP4 calls across the full set, while 23,281 records have no selected AF source. In the test split, 3,931 records (37.7364%) have no selected AF available. PM2 is applied when selected AF is absent or below the configured rare-frequency threshold, so the report explicitly notes the risk of treating absent population frequency as weak evidence.

The phase 4 report gives test-set evidence usage counts of:

| Evidence | Test records |
|---|---:|
| PVS1 | 1,618 |
| PM2 | 8,452 |
| PP3 | 802 |
| BP4 | 2,122 |
| BS1 | 41 |
| BA1 | 26 |

Evidence counts can overlap because one variant can satisfy multiple rules. They should not be summed as though they partition the cohort.

## 5.7 gnomAD change comparison

The repository's gnomAD comparison report compares the same test split before and after gnomAD v4.1.1 frequency integration; M5 and M6 were not retrained. With gnomAD, the test non-VUS count changes from 3,616 to 3,652. The reported non-VUS accuracy changes from 0.9887 to 0.9890, sensitivity from 0.9897 to 0.9903, and specificity from 0.9879 to 0.9881. The number of benign calls changes from 6 to 26, and PM2 test calls decrease from 10,103 to 8,452.

This comparison indicates that updated population-frequency information changes evidence assignments and tier distribution. It does not establish that the revised calls are clinically more accurate. The comparison remains tied to the same ClinVar-derived evaluation and simplified evidence rules.

## 5.8 Resource and tool comparison

The reports include InterVar comparisons and external chromosome 21 checks. These should be treated as additional consistency analyses rather than independent gold standards. InterVar can consume ClinVar-derived evidence criteria and shares dependencies with the broader annotation ecosystem. Chromosome 21 uses frozen chromosome 22 models, so it tests transfer to a different chromosome under a specific setup; it does not replace independent-cohort validation.

The resource inventory identifies future tools such as VEP, LOFTEE, SpliceAI, AnnotSV, gnomAD constraint metrics, newer dbNSFP scores, ESM1b, and StrVCTVRE. These are inventory/future options, not all active pipeline components.

## 5.9 Validation of results

The project provides several validation layers:

1. **Unit tests:** Test parsing, routing, feature formation, score calibration, registry constraints, and output logic.
2. **Workflow dry run:** Checks dependency resolution and target construction before execution.
3. **Output existence checks:** The dispatcher verifies that declared files were produced.
4. **Resource manifest:** Records source URLs, derivations, file sizes, and checksums for selected resources.
5. **Evaluation reports:** Give held-out metrics, CIs, denominators, and subgroup status.
6. **External chromosome analysis:** Provides a limited transfer experiment using frozen models.
7. **Audit reports:** Compare dataset composition and applicable predictor coverage against stated expectations.

These checks validate implementation behavior and internal consistency. They are not a clinical validation study. The split design, label provenance, class imbalance, coverage, and model provenance remain scientific limitations.

## 5.10 Performance metrics and operational performance

The repository's evaluation reports focus on statistical predictive metrics and coverage. They do not provide a complete benchmark of wall-clock runtime, peak memory, throughput per variant, or hardware scaling. Therefore this report does not claim a runtime or production-throughput result.

Operational performance depends on:

- local ANNOVAR and SnpEff installation and databases;
- reference and predictor data placement;
- disk I/O, especially for large databases;
- configured Snakemake core count;
- whether M6 cache artifacts exist and match;
- chromosome and resource scope.

Future performance reporting should measure end-to-end runtime and resource use under a documented machine profile, while separating one-time resource preparation from per-run compute.

## 5.11 Threats to validity

### Internal validity

- VariationID order is used as a proxy for time; it does not guarantee a true temporal split.
- Predictors may contain ClinVar-derived training or calibration signals.
- Feature coverage differs across model configurations and classes.
- Sparse classes rely on group priors rather than fitted predictor models.
- Missing AF may trigger PM2-like evidence under configured rules.
- Training and evaluation reports may refer to different artifact versions if regenerated independently.

### Construct validity

- The broad and strict label definitions are different.
- A router class is a consequence grouping, not a complete disease mechanism.
- The project evidence points are a simplified implementation, not a full guideline interpretation.
- Accuracy and non-VUS metrics are not synonymous with clinical utility.

### External validity

- The main analysis is chromosome 22 and hg38.
- The dataset is ClinVar-derived and may not represent a clinical testing population.
- Performance may change across ancestry, disease, gene, variant type, sequencing platform, or curation era.
- The chromosome 21 path is limited external validation, not a multi-population prospective cohort.

### Reproducibility validity

- Large resources and model artifacts are local and not all tracked.
- Some configuration values are machine-specific.
- A local file may differ despite matching a resource name; verify checksums and releases.
- Software and external database versions can change annotation outputs.

---

# Chapter 6 — Conclusion and future scope

## 6.1 Summary of work done

This project implements a deterministic genomics workflow that connects input preparation, normalization, annotation, consequence routing, predictor extraction, feature calibration, machine-learning fusion, evidence scoring, review prioritization, and reporting. A metadata-driven registry lets Snakemake construct tool dependencies from declared artifact types. The dispatcher applies a common tool execution contract, checks expected outputs, and records artifact paths in SQLite.

The analysis path includes four predictor resource families and selected dbNSFP scores, three M6 model variants, a class-only baseline, an ACMG-style evidence layer, and HTML/TSV outputs. The evaluation emphasizes training-only fitting, held-out metrics, bootstrap intervals, missingness, coverage, and group-level limitations.

## 6.2 Key findings

1. A metadata-driven workflow can make a multi-tool variant-analysis pipeline easier to extend without hard-coding every tool into the Snakefile.
2. Predictor direction, scale, applicability, and missingness need explicit treatment before score fusion.
3. On the repository's defined chromosome 22 holdout, M6 (iii) outperforms the class-only baseline in reported aggregate MCC and AUC, but predictor-scored coverage is limited.
4. Prior-only groups and class imbalance materially affect how all-record metrics should be read.
5. The evidence layer assigns many VUS tiers; non-VUS metrics cover only about 35% of the test set.
6. Population-frequency integration changes evidence and tier counts, while the measured metric changes are modest on the evaluated non-VUS subset.
7. The system's implementation and test results do not establish clinical validity.

## 6.3 Limitations

The principal limitations are:

- primary evaluation is chromosome 22 / hg38;
- M4 resource coverage is partial;
- M6 predictor-scored test coverage is 28.7% in the reported M6 evaluation view;
- several groups are prior-only due to low pathogenic training counts;
- broad and strict labels have different inclusion criteria;
- the test split is ordered by VariationID, not a prospective cohort;
- some predictor provenance is ClinVar-related;
- outcomes remain ClinVar-derived even in M6 (iii);
- automatic PVS1 is not gene-checked;
- missing population frequency can trigger weak evidence;
- the ACMG-style rules are simplified and configurable;
- no clinical laboratory validation, phenotype matching, or prospective utility study has been completed;
- the project does not include a built LLM agent or deployed interactive UI;
- runtime, scalability, and operational resource benchmarks are not fully documented.

## 6.4 Recommendations for future work

### Priority 1 — strengthen evaluation independence

- Build a split using explicit curation dates or a genuinely independent source cohort.
- Audit predictor and label provenance, including overlap and update dates.
- Preserve a frozen evaluation set that is never used for threshold selection or rule tuning.
- Report strict-label and broad-label results separately.
- Validate on additional chromosomes and, where possible, different cohorts and ancestry groups.

### Priority 2 — improve coverage and data quality

- Expand predictor resources with documented releases and licenses.
- Measure coverage against eligibility domains for every score.
- Track mismatches, multi-transcript selection, no-ALT records, and allele normalization failures.
- Add resource-level quality checks and routinely verify checksums.
- Add population-frequency data provenance and ancestry-specific considerations.

### Priority 3 — improve evidence implementation

- Implement gene- and disease-specific PVS1 rules, or disable unsupported automatic use.
- Review absent-AF handling and distinguish “not observed,” “not queried,” and “not available.”
- Expand evidence-code coverage only where assumptions and validation are documented.
- Compare against expert adjudication rather than relying only on database labels.
- Keep evidence rules versioned and include the exact rule configuration in each report.

### Priority 4 — improve provenance and reproducibility

- Record all input checksums, tool versions, model artifact checksums, and effective configuration per run.
- Add a run-level provenance entity linking outputs to exact upstream artifact IDs.
- Make outputs reproducible from a clean environment and versioned resource manifest.
- Add automated checks for stale or inconsistent report artifacts.

### Priority 5 — strengthen reporting and user experience

- Add a browser-captured report screenshot if needed for academic presentation, clearly marked as a research output.
- Provide exportable machine-readable summaries for every cohort report.
- State coverage denominators adjacent to each metric in the UI.
- Separate observed score, calibrated probability, rule-derived tier, and review priority visually.
- Require clear warnings wherever an output could be mistaken for a clinical interpretation.

### Priority 6 — measure scalability

- Benchmark wall time, peak memory, and disk usage on a named machine profile.
- Separate preprocessing cost from per-chromosome execution.
- Measure the effect of worker count and local versus network-mounted resources.
- Test repeated execution, partial invalidation, and cache recovery systematically.

## 6.5 Final conclusion

The repository provides a substantial research implementation of a reproducible variant evidence workflow. Its strongest engineering features are modular tool contracts, automatically assembled dependencies, explicit score calibration and missingness handling, testable deterministic components, and reporting that includes coverage and uncertainty. The results on chromosome 22 are promising as a software and dataset-specific experiment, but their predictive metrics are qualified by low M6 score coverage, prior-only groups, ClinVar-derived labels, and a non-prospective split.

Accordingly, the project should be described as a research prototype for annotation and evidence evaluation. It should not be described as a clinically validated variant interpretation system. The highest-value next step is independent, well-powered validation paired with improved provenance and more faithful, context-aware evidence rules.

---

# Appendices

## Appendix A — Abbreviations

| Abbreviation | Meaning |
|---|---|
| ACMG | American College of Medical Genetics and Genomics |
| AF | Allele frequency |
| AUC | Area under the receiver operating characteristic curve |
| BP4 | Benign computational evidence code (project use) |
| CADD | Combined Annotation Dependent Depletion |
| CI | Confidence interval |
| DAG | Directed acyclic graph |
| dbNSFP | Database for nonsynonymous functional predictions |
| dbscSNV | Database of potential splice sites in human SNVs |
| gnomAD | Genome Aggregation Database |
| GRCh37 / hg19 | Genome reference assembly 37 |
| GRCh38 / hg38 | Genome reference assembly 38 |
| LightGBM | Light Gradient Boosting Machine |
| MCC | Matthews correlation coefficient |
| MNV | Multi-nucleotide variant |
| OOF | Out-of-fold |
| PM2 | Population rarity evidence code (project use) |
| PP3 | Pathogenic computational evidence code (project use) |
| PVS1 | Very strong loss-of-function evidence code (project use) |
| RF | Random forest |
| SNV | Single-nucleotide variant |
| TSV | Tab-separated values |
| VCF | Variant call format |
| VUS | Variant of uncertain significance |

## Appendix B — Key repository references

- Project overview and run instructions: [`README.md`](../README.md)
- Current project summary: [`PROJECT_INFO.md`](../PROJECT_INFO.md)
- Main runtime configuration: [`config.yaml`](../config.yaml)
- Routing class configuration: [`config/routing.yaml`](../config/routing.yaml)
- Workflow definition: [`workflow/Snakefile`](../workflow/Snakefile)
- Dataset audit: [`reports/dataset_audit.md`](../reports/dataset_audit.md)
- Predictor coverage: [`reports/phase5_applicable_coverage.md`](../reports/phase5_applicable_coverage.md)
- M5/M6 evaluation: [`reports/phase3_m9_metrics.md`](../reports/phase3_m9_metrics.md)
- ACMG evidence evaluation: [`reports/phase4_acmg.md`](../reports/phase4_acmg.md)
- Resource manifest: [`resources/manifest.yaml`](../resources/manifest.yaml)
- Generated cohort report: [`data/outputs/report/22/cohort.html`](../data/outputs/report/22/cohort.html)

## Appendix C — Report interpretation checklist

Before quoting a metric or using an output in a research summary, record:

1. Which report and artifact version supplied it?
2. Which genome build and chromosome were used?
3. Is the denominator the full cohort, strict labels, broad labels, test split, scored subset, eligible subset, or non-VUS calls?
4. Does the metric include prior-only group predictions?
5. Were labels used to fit calibration, weights, thresholds, or rule settings?
6. Are predictor sources independent of the labels?
7. What fraction of the target set was scored?
8. Are confidence intervals wide because of limited minority-class counts?
9. Is the result being presented as research evidence rather than a clinical decision?

---

**End of report**  
**Use restriction:** Research and educational use only; not for clinical decisions.
