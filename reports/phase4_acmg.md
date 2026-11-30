# Phase 4: ACMG evidence and review queue

- Test labelled records: 10417
- Bootstrap: 1000 stratified resamples; 95% percentile intervals (seed 20250308).
- Prior-only groups: intronic, other, synonymous, utr_ncrna.
- Class-only baseline is the training-split group majority, using the configured probability cutoff; its classification metrics use the same ACMG non-VUS records as the ACMG row.

## Population allele-frequency coverage

Distinct VariationIDs in the AF VCF: 95319. Each field count is the number of distinct records with a valid value.

| INFO field | Records with AF |
| --- | ---: |
| AF_EXAC | 21687 |
| AF_TGP | 10685 |
| AF_ESP | 9622 |

## Overall test-set tier counts

| Tier | Records | 95% CI |
| --- | ---: | --- |
| Pathogenic | 426 | [393.0000, 462.0000] |
| Likely pathogenic | 1131 | [1088.0000, 1171.0000] |
| VUS | 6801 | [6712.0000, 6883.0000] |
| Likely benign | 2053 | [1977.0000, 2137.0000] |
| Benign | 6 | [2.0000, 11.0000] |
| No tier | 0 | [0.0000, 0.0000] |

## Evidence-based coverage and classification

- Non-VUS share: 3616 / 10417 = 34.7125% (95% CI [33.8869, 35.5861]%).
- Accuracy, sensitivity, and specificity are calculated only among non-VUS calls. Pathogenic and Likely pathogenic are positive; Benign and Likely benign are negative.

| Method | Evaluated non-VUS calls | Accuracy | Accuracy 95% CI | Sensitivity | Sensitivity 95% CI | Specificity | Specificity 95% CI |
| --- | ---: | ---: | --- | ---: | --- | ---: | --- |
| ACMG | 3616 | 0.9887 | [0.9851, 0.9920] | 0.9897 | [0.9845, 0.9942] | 0.9879 | [0.9831, 0.9923] |
| Class-only baseline | 3616 | 0.9884 | [0.9848, 0.9917] | 0.9903 | [0.9851, 0.9948] | 0.9869 | [0.9816, 0.9918] |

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
| intronic | 13 | 1553 | VUS | 1566 | [1566.0000, 1566.0000] |
| intronic | 13 | 1553 | Likely benign | 0 | [0.0000, 0.0000] |
| intronic | 13 | 1553 | Benign | 0 | [0.0000, 0.0000] |
| intronic | 13 | 1553 | No tier | 0 | [0.0000, 0.0000] |
| loss_of_function | 1585 | 48 | Pathogenic | 426 | [395.0000, 461.0000] |
| loss_of_function | 1585 | 48 | Likely pathogenic | 1131 | [1095.0000, 1163.0000] |
| loss_of_function | 1585 | 48 | VUS | 73 | [58.0000, 88.0000] |
| loss_of_function | 1585 | 48 | Likely benign | 2 | [0.0000, 5.0000] |
| loss_of_function | 1585 | 48 | Benign | 1 | [0.0000, 3.0000] |
| loss_of_function | 1585 | 48 | No tier | 0 | [0.0000, 0.0000] |
| missense | 162 | 1311 | Pathogenic | 0 | [0.0000, 0.0000] |
| missense | 162 | 1311 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| missense | 162 | 1311 | VUS | 217 | [200.0000, 233.0000] |
| missense | 162 | 1311 | Likely benign | 1252 | [1235.0000, 1269.0000] |
| missense | 162 | 1311 | Benign | 4 | [1.0000, 8.0000] |
| missense | 162 | 1311 | No tier | 0 | [0.0000, 0.0000] |
| synonymous | 0 | 4146 | Pathogenic | 0 | [0.0000, 0.0000] |
| synonymous | 0 | 4146 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| synonymous | 0 | 4146 | VUS | 4146 | [4146.0000, 4146.0000] |
| synonymous | 0 | 4146 | Likely benign | 0 | [0.0000, 0.0000] |
| synonymous | 0 | 4146 | Benign | 0 | [0.0000, 0.0000] |
| synonymous | 0 | 4146 | No tier | 0 | [0.0000, 0.0000] |
| splice_altering | 24 | 852 | Pathogenic | 0 | [0.0000, 0.0000] |
| splice_altering | 24 | 852 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| splice_altering | 24 | 852 | VUS | 77 | [63.0000, 93.0000] |
| splice_altering | 24 | 852 | Likely benign | 799 | [782.0000, 812.0000] |
| splice_altering | 24 | 852 | Benign | 0 | [0.0000, 0.0000] |
| splice_altering | 24 | 852 | No tier | 0 | [0.0000, 0.0000] |
| utr_ncrna | 11 | 692 | Pathogenic | 0 | [0.0000, 0.0000] |
| utr_ncrna | 11 | 692 | Likely pathogenic | 0 | [0.0000, 0.0000] |
| utr_ncrna | 11 | 692 | VUS | 702 | [700.0000, 703.0000] |
| utr_ncrna | 11 | 692 | Likely benign | 0 | [0.0000, 0.0000] |
| utr_ncrna | 11 | 692 | Benign | 1 | [0.0000, 3.0000] |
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
| intronic | 13 | 1553 | 13 | 0 | n too small; prior-only |
| loss_of_function | 1585 | 48 | 48 | 1560 | evaluated |
| missense | 162 | 1311 | 162 | 1256 | evaluated |
| synonymous | 0 | 4146 | 0 | 0 | n too small; prior-only |
| splice_altering | 24 | 852 | 24 | 799 | evaluated |
| utr_ncrna | 11 | 692 | 11 | 1 | n too small; prior-only |
| other | 7 | 13 | 7 | 0 | n too small; prior-only |

| Model group | ACMG accuracy (95% CI) | ACMG sensitivity (95% CI) | ACMG specificity (95% CI) | Class-only accuracy (95% CI) | Class-only sensitivity (95% CI) | Class-only specificity (95% CI) |
| --- | --- | --- | --- | --- | --- | --- |
| loss_of_function | 0.9833 ([0.9814, 0.9853]) | 0.9993 ([0.9980, 1.0000]) | 0.0741 ([0.0000, 0.1852]) | 0.9827 ([0.9827, 0.9827]) | 1.0000 ([1.0000, 1.0000]) | 0.0000 ([0.0000, 0.0000]) |
| missense | 0.9912 ([0.9912, 0.9912]) | 0.0000 ([0.0000, 0.0000]) | 1.0000 ([1.0000, 1.0000]) | 0.9912 ([0.9912, 0.9912]) | 0.0000 ([0.0000, 0.0000]) | 1.0000 ([1.0000, 1.0000]) |
| splice_altering | 0.9950 ([0.9950, 0.9950]) | 0.0000 ([0.0000, 0.0000]) | 1.0000 ([1.0000, 1.0000]) | 0.9950 ([0.9950, 0.9950]) | 0.0000 ([0.0000, 0.0000]) | 1.0000 ([1.0000, 1.0000]) |

## Loss-of-function test records by predictor coverage

Accuracy is among non-VUS calls in each subset; tier-count confidence intervals use the label-stratified test bootstrap.

| Subset | Records | Non-VUS calls | Accuracy | Accuracy 95% CI | Tier counts (95% CI) |
| --- | ---: | ---: | ---: | --- | --- |
| predictor score | 696 | 662 | 0.9683 | [0.9637, 0.9743] | Pathogenic=426 ([400.0000, 450.0000]); Likely pathogenic=233 ([209.0000, 257.0000]); VUS=34 ([25.0000, 44.0000]); Likely benign=2 ([0.0000, 5.0000]); Benign=1 ([0.0000, 3.0000]); No tier=0 ([0.0000, 0.0000]) |
| no predictor score | 937 | 898 | 0.9944 | [0.9944, 0.9944] | Pathogenic=0 ([0.0000, 0.0000]); Likely pathogenic=898 ([885.0000, 909.0000]); VUS=39 ([28.0000, 52.0000]); Likely benign=0 ([0.0000, 0.0000]); Benign=0 ([0.0000, 0.0000]); No tier=0 ([0.0000, 0.0000]) |

Most ClinVar loss-of-function labels were themselves assigned with PVS1, so these results are not independent evidence.

## PVS1 sensitivity: cap at strong

PVS1 points are capped at 4 in this run; all other evidence and thresholds are unchanged.

| Tier | Default count (95% CI) | PVS1-capped count (95% CI) | Change (capped - default, 95% CI) |
| --- | --- | --- | --- |
| Pathogenic | 426 ([391.0000, 460.0000]) | 0 ([0.0000, 0.0000]) | -426 ([-460.0000, -392.0000]) |
| Likely pathogenic | 1131 ([1090.0000, 1172.0000]) | 644 ([603.0000, 681.0000]) | -487 ([-555.0000, -422.0000]) |
| VUS | 6801 ([6724.0000, 6891.0000]) | 7714 ([7631.0000, 7806.0000]) | 913 ([874.0000, 955.0000]) |
| Likely benign | 2053 ([1972.0000, 2130.0000]) | 2053 ([1972.0000, 2130.0000]) | 0 ([0.0000, 0.0000]) |
| Benign | 6 ([2.0000, 10.0000]) | 6 ([2.0000, 10.0000]) | 0 ([0.0000, 0.0000]) |
| No tier | 0 ([0.0000, 0.0000]) | 0 ([0.0000, 0.0000]) | 0 ([0.0000, 0.0000]) |

- Default non-VUS coverage: 34.7125%; PVS1-capped coverage: 25.9480%.
- Default non-VUS accuracy: 0.9887 (95% CI [0.9853, 0.9923]); PVS1-capped accuracy: 0.9911 (95% CI [0.9874, 0.9945]); paired change: 0.0024 (95% CI [0.0000, 0.0048]).

## Review queue counts

Counts are across all feature-table records, and reasons can overlap.

| Reason | Records |
| --- | ---: |
| near_tier_boundary | 86025 |
| computational_conflict | 4251 |
| no_predictor_score | 4868 |
| prior_only_group | 28738 |
| no_alt | 46 |

See [acmg_rules.md](./acmg_rules.md) for rule definitions and configured values.
