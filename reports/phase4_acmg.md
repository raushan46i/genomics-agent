# Phase 4: ACMG evidence and review queue

- Test labelled records: 10417
- Bootstrap: 1000 stratified resamples; 95% percentile intervals (seed 20250308).
- Prior-only groups: intronic, other, synonymous, utr_ncrna.
- Class-only baseline is the training-split group majority, using the configured probability cutoff; its classification metrics use the same ACMG non-VUS records as the ACMG row.

## ClinVar INFO allele-frequency coverage

Distinct VariationIDs in the ClinVar INFO VCF: 95319. Each field count is the number of distinct records with a valid value.

| INFO field | Records with AF |
| --- | ---: |
| AF_EXAC | 21687 |
| AF_TGP | 10685 |
| AF_ESP | 9622 |

## Evidence-code usage

| Evidence code | All records | Test split |
| --- | ---: | ---: |
| PVS1 | 7632 | 1618 |
| PM2 | 64238 | 8452 |
| PP3 | 12000 | 802 |
| BP4 | 45016 | 2122 |
| BS1 | 2135 | 41 |
| BA1 | 3732 | 26 |

## Selected population AF source usage

| Selected AF source | All records | Test split |
| --- | ---: | ---: |
| gnomAD v4.1.1 AF_grpmax | 67872 | 6467 |
| ClinVar INFO fallback | 261 | 19 |
| gnomAD entry, AF missing | 3904 | 518 |
| No AF available | 23281 | 3413 |

PM2 was applied because no selected AF was available or the selected AF was below 0.0001. No selected AF was available for 27141 / 95318 records (28.4742% of all records; 42.2507% of PM2 calls). In the test split, this was 3931 / 10417 records (37.7364%; 46.5097% of test PM2 calls).

## Overall test-set tier counts

| Tier | Records | 95% CI |
| --- | ---: | --- |
| Pathogenic | 423 | [390.0000, 459.0000] |
| Likely pathogenic | 1135 | [1093.0000, 1175.0000] |
| VUS | 6765 | [6676.0000, 6848.0000] |
| Likely benign | 2068 | [1994.0000, 2154.0000] |
| Benign | 26 | [16.0000, 36.0000] |
| No tier | 0 | [0.0000, 0.0000] |

## Evidence-based coverage and classification

- Non-VUS share: 3652 / 10417 = 35.0581% (95% CI [34.2325, 35.9029]%).
- Accuracy, sensitivity, and specificity are calculated only among non-VUS calls. Pathogenic and Likely pathogenic are positive; Benign and Likely benign are negative.

| Method | Evaluated non-VUS calls | Accuracy | Accuracy 95% CI | Sensitivity | Sensitivity 95% CI | Specificity | Specificity 95% CI |
| --- | ---: | ---: | --- | ---: | --- | ---: | --- |
| ACMG | 3652 | 0.9890 | [0.9855, 0.9923] | 0.9903 | [0.9851, 0.9948] | 0.9881 | [0.9834, 0.9924] |
| Class-only baseline | 3652 | 0.9882 | [0.9847, 0.9915] | 0.9903 | [0.9851, 0.9948] | 0.9867 | [0.9815, 0.9919] |

## Test-set score coverage

| Score source | Scored records | Unscored records |
| --- | ---: | ---: |
| Any predictor | 9283 | 1134 |
| M6 (iii) calibrated features | 2989 | 7428 |

## Tier counts by modeling group

| Model group | Pathogenic | Benign | Tier | Records | 95% CI |
| --- | ---: | ---: | --- | ---: | --- |
| intronic | 13 | 1553 | Pathogenic | 0 | [0.0000, 0.0000] |
| intronic | 13 | 1553 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| intronic | 13 | 1553 | VUS | 1558 | [1552.0000, 1563.0000] |
| intronic | 13 | 1553 | Likely benign | 4 | [1.0000, 8.0000] |
| intronic | 13 | 1553 | Benign | 4 | [0.0000, 9.0000] |
| intronic | 13 | 1553 | No tier | 0 | [0.0000, 0.0000] |
| loss_of_function | 1585 | 48 | Pathogenic | 423 | [391.0000, 458.0000] |
| loss_of_function | 1585 | 48 | Likely pathogenic | 1135 | [1098.0000, 1169.0000] |
| loss_of_function | 1585 | 48 | VUS | 72 | [57.0000, 87.0000] |
| loss_of_function | 1585 | 48 | Likely benign | 2 | [0.0000, 5.0000] |
| loss_of_function | 1585 | 48 | Benign | 1 | [0.0000, 3.0000] |
| loss_of_function | 1585 | 48 | No tier | 0 | [0.0000, 0.0000] |
| missense | 162 | 1311 | Pathogenic | 0 | [0.0000, 0.0000] |
| missense | 162 | 1311 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| missense | 162 | 1311 | VUS | 212 | [196.0000, 228.0000] |
| missense | 162 | 1311 | Likely benign | 1250 | [1233.0000, 1267.0000] |
| missense | 162 | 1311 | Benign | 11 | [5.0000, 18.0000] |
| missense | 162 | 1311 | No tier | 0 | [0.0000, 0.0000] |
| synonymous | 0 | 4146 | Pathogenic | 0 | [0.0000, 0.0000] |
| synonymous | 0 | 4146 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| synonymous | 0 | 4146 | VUS | 4133 | [4125.0000, 4139.0000] |
| synonymous | 0 | 4146 | Likely benign | 8 | [3.0000, 13.0000] |
| synonymous | 0 | 4146 | Benign | 5 | [1.0000, 10.0000] |
| synonymous | 0 | 4146 | No tier | 0 | [0.0000, 0.0000] |
| splice_altering | 24 | 852 | Pathogenic | 0 | [0.0000, 0.0000] |
| splice_altering | 24 | 852 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| splice_altering | 24 | 852 | VUS | 74 | [61.0000, 90.0000] |
| splice_altering | 24 | 852 | Likely benign | 800 | [783.0000, 814.0000] |
| splice_altering | 24 | 852 | Benign | 2 | [0.0000, 5.0000] |
| splice_altering | 24 | 852 | No tier | 0 | [0.0000, 0.0000] |
| utr_ncrna | 11 | 692 | Pathogenic | 0 | [0.0000, 0.0000] |
| utr_ncrna | 11 | 692 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| utr_ncrna | 11 | 692 | VUS | 696 | [690.0000, 701.0000] |
| utr_ncrna | 11 | 692 | Likely benign | 4 | [0.0000, 8.0000] |
| utr_ncrna | 11 | 692 | Benign | 3 | [0.0000, 7.0000] |
| utr_ncrna | 11 | 692 | No tier | 0 | [0.0000, 0.0000] |
| other | 7 | 13 | Pathogenic | 0 | [0.0000, 0.0000] |
| other | 7 | 13 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| other | 7 | 13 | VUS | 20 | [20.0000, 20.0000] |
| other | 7 | 13 | Likely benign | 0 | [0.0000, 0.0000] |
| other | 7 | 13 | Benign | 0 | [0.0000, 0.0000] |
| other | 7 | 13 | No tier | 0 | [0.0000, 0.0000] |

## Within-group non-VUS metrics

Groups with fewer than 20 minority-label test records print `n too small` and counts only; prior-only groups also have counts only. Metrics are among non-VUS calls. The class-only baseline uses the same non-VUS subset as ACMG.

| Model group | Pathogenic | Benign | Minority | Non-VUS calls | Status |
| --- | ---: | ---: | ---: | ---: | --- |
| intronic | 13 | 1553 | 13 | 8 | n too small; prior-only |
| loss_of_function | 1585 | 48 | 48 | 1561 | evaluated |
| missense | 162 | 1311 | 162 | 1261 | evaluated |
| synonymous | 0 | 4146 | 0 | 13 | n too small; prior-only |
| splice_altering | 24 | 852 | 24 | 802 | evaluated |
| utr_ncrna | 11 | 692 | 11 | 7 | n too small; prior-only |
| other | 7 | 13 | 7 | 0 | n too small; prior-only |

| Model group | ACMG accuracy (95% CI) | ACMG sensitivity (95% CI) | ACMG specificity (95% CI) | Class-only accuracy (95% CI) | Class-only sensitivity (95% CI) | Class-only specificity (95% CI) |
| --- | --- | --- | --- | --- | --- | --- |
| loss_of_function | 0.9840 ([0.9821, 0.9859]) | 1.0000 ([1.0000, 1.0000]) | 0.1071 ([0.0000, 0.2143]) | 0.9821 ([0.9821, 0.9821]) | 1.0000 ([1.0000, 1.0000]) | 0.0000 ([0.0000, 0.0000]) |
| missense | 0.9913 ([0.9913, 0.9913]) | 0.0000 ([0.0000, 0.0000]) | 1.0000 ([1.0000, 1.0000]) | 0.9913 ([0.9913, 0.9913]) | 0.0000 ([0.0000, 0.0000]) | 1.0000 ([1.0000, 1.0000]) |
| splice_altering | 0.9950 ([0.9950, 0.9950]) | 0.0000 ([0.0000, 0.0000]) | 1.0000 ([1.0000, 1.0000]) | 0.9950 ([0.9950, 0.9950]) | 0.0000 ([0.0000, 0.0000]) | 1.0000 ([1.0000, 1.0000]) |

## Loss-of-function test records by predictor coverage

Accuracy is among non-VUS calls in each subset; tier-count confidence intervals use the label-stratified test bootstrap.

| Subset | Records | Non-VUS calls | Accuracy | Accuracy 95% CI | Tier counts (95% CI) |
| --- | ---: | ---: | ---: | --- | --- |
| predictor score | 696 | 663 | 0.9698 | [0.9653, 0.9759] | Pathogenic=423 ([398.0000, 447.0000]); Likely pathogenic=237 ([213.0000, 261.0000]); VUS=33 ([23.0000, 43.0000]); Likely benign=2 ([0.0000, 5.0000]); Benign=1 ([0.0000, 3.0000]); No tier=0 ([0.0000, 0.0000]) |
| no predictor score | 937 | 898 | 0.9944 | [0.9944, 0.9944] | Pathogenic=0 ([0.0000, 0.0000]); Likely pathogenic=898 ([885.0000, 909.0000]); VUS=39 ([28.0000, 52.0000]); Likely benign=0 ([0.0000, 0.0000]); Benign=0 ([0.0000, 0.0000]); No tier=0 ([0.0000, 0.0000]) |

Most ClinVar loss-of-function labels were themselves assigned with PVS1, so these results are not independent evidence.

## PVS1 sensitivity: cap at strong

PVS1 points are capped at 4 in this run; all other evidence and thresholds are unchanged.

| Tier | Default count (95% CI) | PVS1-capped count (95% CI) | Change (capped - default, 95% CI) |
| --- | --- | --- | --- |
| Pathogenic | 423 ([388.0000, 457.0000]) | 0 ([0.0000, 0.0000]) | -423 ([-457.0000, -389.0000]) |
| Likely pathogenic | 1135 ([1095.0000, 1176.0000]) | 642 ([602.0000, 679.0000]) | -493 ([-561.0000, -428.0000]) |
| VUS | 6765 ([6686.0000, 6852.0000]) | 7681 ([7599.0000, 7774.0000]) | 916 ([877.0000, 958.0000]) |
| Likely benign | 2068 ([1991.0000, 2143.0000]) | 2068 ([1991.0000, 2143.0000]) | 0 ([0.0000, 0.0000]) |
| Benign | 26 ([18.0000, 36.0000]) | 26 ([18.0000, 36.0000]) | 0 ([0.0000, 0.0000]) |
| No tier | 0 ([0.0000, 0.0000]) | 0 ([0.0000, 0.0000]) | 0 ([0.0000, 0.0000]) |

- Default non-VUS coverage: 35.0581%; PVS1-capped coverage: 26.2648%.
- Default non-VUS accuracy: 0.9890 (95% CI [0.9855, 0.9926]); PVS1-capped accuracy: 0.9916 (95% CI [0.9879, 0.9949]); paired change: 0.0026 (95% CI [0.0002, 0.0048]).

## Current flag counts

These flags remain in acmg_table.tsv; counts can overlap.

| Flag | Records | Percent of all records |
| --- | ---: | ---: |
| near_tier_boundary | 85535 | 89.7365% |
| computational_conflict | 4259 | 4.4682% |
| no_predictor_score | 4868 | 5.1071% |
| prior_only_group | 28738 | 30.1496% |
| no_alt | 46 | 0.0483% |

## High-priority review queue

- Queue size: 7963 / 95318 records (8.3541%).
- The high-priority queue is above the configured 5.00% warning level: 7963 / 95318 records (8.3541%). The largest overlapping reason is `tier_boundary_multiple_evidence_codes` with 5804 records (6.0891% of all records).
- Per-reason counts overlap when a record matches multiple priority rules; percentages use all feature-table records as the denominator.

| Priority reason | Priority | Records | Percent of all records |
| --- | --- | ---: | ---: |
| computational_conflict | P1 | 4259 | 4.4682% |
| loss_of_function_benign_evidence | P2 | 236 | 0.2476% |
| tier_boundary_multiple_evidence_codes | P3 | 5804 | 6.0891% |

| Tier | Queued records | Percent of all records |
| --- | ---: | ---: |
| Pathogenic | 2090 | 2.1927% |
| Likely pathogenic | 5172 | 5.4260% |
| VUS | 122 | 0.1280% |
| Likely benign | 548 | 0.5749% |
| Benign | 31 | 0.0325% |
| No tier | 0 | 0.0000% |

See [acmg_rules.md](./acmg_rules.md) for rule definitions and configured values.
