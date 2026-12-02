# Phase 9 inventory: remaining synopsis tools

Inventory only: no packages were installed and no resource files were downloaded. File sizes below are upstream-reported or HTTP `Content-Length` values where explicitly noted; an unknown size is not estimated. Effort estimates are rough engineering person-hours for a first integration and focused tests, not measured runtimes.

| Tool/resource | Version and official source | Required data, size and access | Install/integration route | Effort estimate |
|---|---|---|---|---:|
| Ensembl VEP + human GRCh38 cache | VEP/cache release 112. [Ensembl VEP cache documentation](https://may2024.archive.ensembl.org/info/docs/tools/vep/script/vep_cache.html); [release-112 cache directory](https://ftp.ensembl.org/pub/release-112/variation/indexed_vep_cache/). | Cache archive: [`homo_sapiens_vep_112_GRCh38.tar.gz`](https://ftp.ensembl.org/pub/release-112/variation/indexed_vep_cache/homo_sapiens_vep_112_GRCh38.tar.gz), **27,337,027,060 bytes** (HTTP HEAD). Indexed human cache is the relevant GRCh38 data. Public Ensembl distribution; retain release attribution and check Ensembl terms before redistribution. | Install VEP with Ensembl's `INSTALL.pl` and use the matching release-112 indexed cache; requires Perl and HTS/tabix support. No install performed. | 8–16 h |
| LOFTEE, GRCh38 branch | GRCh38 branch of [populationgenomics/loftee_38](https://github.com/populationgenomics/loftee_38/tree/grch38); [branch README](https://github.com/populationgenomics/loftee_38/blob/grch38/README.md). | The README requires a GERP conservation BigWig, ancestral sequence with its index, and a PhyloCSF database. The GRCh38 GERP BigWig (`gerp_conservation_scores.homo_sapiens.GRCh38.bw`) was **12,617,579,354 bytes**; the cited human ancestral FASTA was **885,231,320 bytes**, with `.fai` **736 bytes** and `.gzi` **764,520 bytes**; the PhyloCSF SQL database was **29,960,948 bytes** (HTTP HEAD checks). The README links to the required files. The sources do not state a unified redistribution license for the plugin and all these data files; verify each provider's terms before redistribution. | Clone the GRCh38 branch and configure it as a VEP plugin with the matching GRCh38 files; VEP is a prerequisite. No install performed. | 8–16 h, incremental to VEP |
| SpliceAI | v1.3.1. [Official Illumina repository/README](https://github.com/Illumina/SpliceAI/blob/master/README.md); [release tags](https://github.com/Illumina/SpliceAI/tags). | Precomputed annotations cover substitutions, 1-base insertions, and 1–4-base deletions within genes; the README links to the [Illumina BaseSpace download](https://basespace.illumina.com/s/otSPW8hnhaZR). Upstream does not state a file size there. Academic/not-for-profit use is permitted; commercial use requires an Illumina license. Source is PolyForm Strict 1.0.0; trained model files are CC BY-NC 4.0 for academic/non-commercial use. | `pip install spliceai` or the documented Bioconda route for local prediction; alternatively retrieve the precomputed annotations. The official documentation provides no throughput benchmark, so a runtime for 95,318 records cannot be responsibly estimated without benchmarking this machine and chosen mode. | 8–16 h for precomputed integration; 16–32 h for local inference, excluding an unmeasured runtime |
| AnnotSV + human annotations | AnnotSV 3.4.1 documentation is present in the [official repository](https://github.com/lgmgeo/AnnotSV). The [official annotation installer](https://github.com/lgmgeo/AnnotSV/blob/master/bin/INSTALL_annotations.sh) obtains separate human annotation data from the LBGI annotations host. | Human annotations are a separate download, passed using `-annotationsDir`. The versioned archive endpoint tested for 3.4.1 returned HTTP 404, so its exact working URL and size are **unconfirmed**; do not infer them from the installer template. The official source asks users to fetch annotations separately; applicable terms for those data were not established by the opened documentation. | Install AnnotSV from its official repository and run `bin/INSTALL_annotations.sh` for the required human annotation version, after confirming the supported archive endpoint. No install performed. | 8–16 h after archive availability is confirmed |
| gnomAD constraint metrics | gnomAD v4.1 gene-level constraint; [official v4 constraint page](https://gnomad.broadinstitute.org/data-v4-constraint). | Includes pLI and LOEUF gene-level metrics. The official page could not be opened from this environment; the exact v4.1 downloadable filename/URL, file size, and license/access terms are therefore **not confirmed here**. Do not substitute a third-party mirror or newer v4.1.x file without checking the intended release. | Retrieve the version-matched constraint table from the official gnomAD downloads interface once accessible; join gene identifiers to the required annotations. No download performed. | 4–8 h after source details are confirmed |
| dbNSFP | Target requested: v4.9a. [Official download page](https://www.dbnsfp.org/download/), [license page](https://www.dbnsfp.org/license/), [release notes](https://www.dbnsfp.org/releases/), and [legacy dbNSFP documentation](https://sites.google.com/site/jpopgen/dbNSFP). | The official download page reports approximately **50 GB** for the current full academic branch and requires institutional registration; that branch is CC BY-NC-ND 4.0 for academic/non-commercial use. The official license page says the legacy v4.x commercial branch does not require a commercial license. Neither size nor exact downloadable archive URL for v4.9a was confirmed. Official legacy documentation establishes the requested score families in the v4.x line: **ESM1b** was added in v4.5; **DANN** and **FATHMM-MKL** were added in v3.0a; **Eigen**, **GERP**, and **phyloP** are named in the legacy score documentation. Thus all six are carried in the documented legacy line; the exact v4.9a archive's column layout was not independently inspected. | Obtain the desired v4.9a archive using the official legacy download instructions, check its readme/column list, then use the local database with the existing adapter. No request, install, or download performed. | 4–8 h after source access |
| ESM1b missense scores | ESM-1b; [official ESM project](https://github.com/facebookresearch/esm) and [ESM1b score Space](https://huggingface.co/spaces/esm/ESM1b). | The Space listing previously exposed `ALL_hum_isoforms_ESM1b_LLR.zip` as **1.34 GB**. Access to that Space returned HTTP 401 during this pass, and the score archive's separate license terms were not explicit in the accessible official materials. Do not assume the model-weight license automatically covers the precomputed score archive. | Use the precomputed score archive if access/terms are confirmed; otherwise the official ESM package/model requires a separate scoring implementation. No install or download performed. | 8–16 h for a usable score integration; source access/terms may block it |
| StrVCTVRE | README describes StrVCTVRE v1.10. [Official repository and README](https://github.com/andrewSharo/StrVCTVRE/blob/master/README.md); [releases](https://github.com/andrewSharo/StrVCTVRE/releases). | Requires `hg38.phyloP100way.bw`, which the README reports as **9.2 GB**. The tool is for exonic deletions and duplications, and its README says the classifier was trained using ClinVar, gnomAD, and great-ape sequencing data. The repository includes an MIT license. The separate BigWig's exact direct URL and licensing terms were not confirmed in the opened README. | Clone the repository, install its Python requirements, and supply the hg38 BigWig at the configured path. No install or download performed. | 8–16 h; data access and suitability for the project's variant scope require review |

## dbNSFP requested field presence

| Field | Legacy dbNSFP support | Official documentation basis |
|---|---|---|
| ESM1b | Yes | Legacy changelog: added in v4.5, before v4.9a |
| DANN | Yes | Legacy changelog: added in v3.0a |
| Eigen | Yes | Named in the legacy score documentation |
| FATHMM-MKL | Yes | Legacy changelog: added in v3.0a |
| GERP | Yes | Named in the legacy score documentation |
| phyloP | Yes | Named in the legacy score documentation |

This confirms score-family support in the documented legacy line; the archive itself was not downloaded, so this is not a checksum or column-by-column audit of a particular v4.9a copy.

## Structural-length routing preview

`config/routing.yaml` now sets `structural_min_length: 50` with `structural_min_length_enabled: false`; no routes were changed by default. Joining normalized and routed records by `(chrom, pos, ref, alt)`, **160** currently non-structural chr22 records meet the threshold and would move if enabled. Three additional records meeting the threshold are already structural. The hypothetical moves by current router class are:

| Current router class | Records that would move |
|---|---:|
| inframe_indel | 31 |
| intergenic | 1 |
| intronic | 30 |
| loss_of_function | 86 |
| splice_altering | 4 |
| synonymous | 1 |
| unclassified | 3 |
| utr_ncrna | 4 |
| **Total** | **160** |

There are 46 normalized records without a routed allele-key match; these are no-ALT/rejected records and are not counted as class moves. The opt-in is off so the existing chr22 routing and frozen model outputs remain unchanged.

## Source-access limitations

GitHub/Ensembl/gnomAD/BaseSpace/Hugging Face fetches were not consistently reachable from this environment. Search results and the prior direct HTTP HEAD checks were used only where the source is identified above; a blocked or missing page is stated as unconfirmed rather than filled in with a guessed URL or size. No resources were downloaded.
