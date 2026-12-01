# ACMG evidence rules

This tool produces deterministic evidence calls from SnpEff annotations, population AF, the M6 (iii) calibrated probability, and router group. It does not use ClinVar assertion fields or assertion-derived evidence codes.

## Tavtigian points and tiers

- Very strong: 8; strong: 4; moderate: 2; supporting: 1.
- Stand-alone benign: -8; strong benign: -4; moderate benign: -2; supporting benign: -1.
- Pathogenic: >= 10; likely pathogenic: 6 to 9; VUS: 0 to 5; likely benign: -1 to -6; benign: <= -7.

## Evidence rules

- PVS1 very strong applies to SnpEff impact `HIGH` with stop_gained, frameshift_variant; canonical splice consequences splice_acceptor_variant, splice_donor_variant receive strong PVS1. Every PVS1 annotation is `auto, not gene-checked`. The sensitivity run caps PVS1 at 4 points.
- PM2 is supporting when the selected AF is absent or the highest available AF is strictly below 0.0001.
- BA1 applies when highest AF is strictly above 0.05; it contributes -8 and forces Benign. BS1 applies when AF is strictly above 0.01 and contributes -4. BA1 takes precedence over BS1.
- AF source priority is gnomAD v4.1.1 `AF_grpmax` (the release's highest-population AF, maximum across exomes and genomes), then the highest valid value among ClinVar INFO `AF_EXAC`, `AF_TGP`, `AF_ESP` only when no gnomAD allele entry exists. A gnomAD allele entry with missing AF does not fall back to ClinVar INFO. Missing AF is distinct from AF zero.
- Absence from gnomAD means the variant was not observed in the queried release; it is not proof that the variant is rare in every population.
- M6 (iii) PP3/BP4 likelihood ratio is odds(p) / odds(training prevalence). PP3 thresholds are >2.08 supporting, >4.33 moderate, and >18.7 strong. BP4 uses the inverse thresholds. Computational evidence is capped at moderate.
- Computational evidence is omitted for prior-only groups, groups without a fitted M6 model, and records without any calibrated score used by M6 (iii).
- M6 (iii) excludes ClinPred because its documentation states ClinVar was used as training data ([ClinPred, PubMed 30220433](https://pubmed.ncbi.nlm.nih.gov/30220433/)). It excludes AlphaMissense because the published scores were calibrated against a ClinVar validation set ([AlphaMissense, Science](https://www.science.org/doi/10.1126/science.adg7492)).

## Review queue

The `flags` column in acmg_table.tsv retains all evidence-review flags. The review_queue.tsv contains only high-priority records.
- Confidence is low for configured low-confidence flags; high requires at least 2 independent evidence types agreeing. A single-code call is medium; conflicting or otherwise nonconcordant multi-code calls remain medium unless a low-confidence flag applies.
- Computational-conflict flags use the configured opposing evidence pairs: PP3 vs PVS1, BA1, BS1; BP4 vs PVS1.
- Priority rules, in order: computational conflict; loss_of_function with any of BP4, BS1, BA1; or a call within 1 point(s) of configured thresholds 10, -7 with at least 2 evidence codes.
- Priority labels are P1, P2, P3. Queue reasons can overlap; the queue is sorted by the highest configured priority, then VariationID.

## Circular-evidence exclusion

The scoring path reads gnomAD AF fields, ClinVar INFO AF fields, SnpEff ANN, feature-table predictor scores, and router group only. It does not use ClinVar clinical assertions, review status, PP5, or BP6.
