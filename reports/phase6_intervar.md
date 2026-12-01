# Phase 6: InterVar comparison

InterVar version: `2.2.2 20210727`. Bootstrap resamples: 1000; seed: 20250308.

## Runtime and mapping

| Item | Value |
|---|---:|
| Validation slice records | 2000 |
| Validation runtime (seconds) | 314.98 |
| Estimated runtime for all eligible chr22 records (hours) | 4.1678 |
| Comparison run runtime (seconds) | 487.57 |
| Runtime limit (hours) | 2 |
| Run scope | test split and strict labelled set only |
| Requested records in run scope | 17750 |
| Labelled test records | 10417 |
| Strict labelled records | 8751 |
| Unique mapped VariationIDs | 17750 |
| Native InterVar output rows | 18007 |
| Native rows that could not be mapped to VariationID | 0 |
| Requested VariationIDs without a mapped call | 0 |

When one VariationID produced multiple InterVar gene rows, criterion flags were combined with OR. If those rows had conflicting five-tier calls, the variant-level call is VUS; the output records the source-row count and conflict flag.

## Test-split tier counts and VUS share

Confidence intervals use a label-stratified bootstrap on the test split.

| Method | Tier | Count | 95% CI |
|---|---|---:|---|
| InterVar | Pathogenic | 502 | [466.0000, 539.0000] |
| InterVar | Likely pathogenic | 995 | [955.0000, 1037.0000] |
| InterVar | VUS | 4448 | [4347.0000, 4543.0000] |
| InterVar | Likely benign | 4456 | [4370.0000, 4552.0000] |
| InterVar | Benign | 16 | [9.0000, 24.0000] |
| InterVar | No call | 0 | [0.0000, 0.0000] |
| Our ACMG layer | Pathogenic | 423 | [387.0000, 457.0000] |
| Our ACMG layer | Likely pathogenic | 1135 | [1095.0000, 1176.0000] |
| Our ACMG layer | VUS | 6765 | [6679.0000, 6845.0000] |
| Our ACMG layer | Likely benign | 2068 | [1994.0000, 2142.0000] |
| Our ACMG layer | Benign | 26 | [16.0000, 36.0000] |
| Our ACMG layer | No call | 0 | [0.0000, 0.0000] |

| Method | Calls with a tier | VUS share | 95% CI |
|---|---:|---:|---|
| InterVar | 10417 | 0.4270 | [0.4178, 0.4355] |
| Our ACMG layer | 10417 | 0.6494 | [0.6409, 0.6572] |

## Non-VUS classification metrics

| Method | Subset | Test records | Non-VUS calls | Accuracy | 95% CI | Sensitivity | 95% CI | Specificity | 95% CI |
|---|---|---:|---:|---:|---|---:|---|---:|---|
| InterVar | Overall | 10417 | 5969 | 0.9983 | [0.9973, 0.9993] | 0.9980 | [0.9959, 1.0000] | 0.9984 | [0.9971, 0.9995] |
| InterVar | intronic | 1566 | 5 | 0.8000 | [0.3333, 1.0000] | NA | NA | 0.8000 | [0.3333, 1.0000] |
| InterVar | loss_of_function | 1633 | 1497 | 0.9947 | [0.9907, 0.9980] | 0.9986 | [0.9966, 1.0000] | 0.7143 | [0.5000, 0.9000] |
| InterVar | missense | 1473 | 186 | 1.0000 | [1.0000, 1.0000] | 1.0000 | [1.0000, 1.0000] | 1.0000 | [1.0000, 1.0000] |
| InterVar | other | 20 | 0 | NA | NA | NA | NA | NA | NA |
| InterVar | splice_altering | 876 | 204 | 0.9951 | [0.9846, 1.0000] | 0.7500 | [0.0000, 1.0000] | 1.0000 | [1.0000, 1.0000] |
| InterVar | synonymous | 4146 | 4072 | 1.0000 | [1.0000, 1.0000] | NA | NA | 1.0000 | [1.0000, 1.0000] |
| InterVar | utr_ncrna | 703 | 5 | 1.0000 | [1.0000, 1.0000] | NA | NA | 1.0000 | [1.0000, 1.0000] |
| Our ACMG layer | Overall | 10417 | 3652 | 0.9890 | [0.9856, 0.9923] | 0.9903 | [0.9852, 0.9942] | 0.9881 | [0.9833, 0.9925] |
| Our ACMG layer | intronic | 1566 | 8 | 1.0000 | [1.0000, 1.0000] | NA | NA | 1.0000 | [1.0000, 1.0000] |
| Our ACMG layer | loss_of_function | 1633 | 1561 | 0.9840 | [0.9796, 0.9879] | 1.0000 | [1.0000, 1.0000] | 0.1071 | [0.0000, 0.2222] |
| Our ACMG layer | missense | 1473 | 1261 | 0.9913 | [0.9865, 0.9960] | 0.0000 | [0.0000, 0.0000] | 1.0000 | [1.0000, 1.0000] |
| Our ACMG layer | other | 20 | 0 | NA | NA | NA | NA | NA | NA |
| Our ACMG layer | splice_altering | 876 | 802 | 0.9950 | [0.9900, 0.9988] | 0.0000 | [0.0000, 0.0000] | 1.0000 | [1.0000, 1.0000] |
| Our ACMG layer | synonymous | 4146 | 13 | 1.0000 | [1.0000, 1.0000] | NA | NA | 1.0000 | [1.0000, 1.0000] |
| Our ACMG layer | utr_ncrna | 703 | 7 | 1.0000 | [1.0000, 1.0000] | NA | NA | 1.0000 | [1.0000, 1.0000] |

## Three-group agreement

Paired records: 10417. Cohen's kappa: 0.0795 (95% CI [0.0674, 0.0919]).

| InterVar \ ACMG | Pathogenic or likely pathogenic | VUS | Benign or likely benign |
|---|---:|---:|---:|
| Pathogenic or likely pathogenic | 1470 ([1437.0000, 1502.0000]) | 27 ([18.0000, 38.0000]) | 0 ([0.0000, 0.0000]) |
| VUS | 83 ([67.0000, 100.0000]) | 2661 ([2577.0000, 2749.0000]) | 1704 ([1631.0000, 1773.0000]) |
| Benign or likely benign | 5 ([1.0000, 10.0000]) | 4077 ([3989.0000, 4157.0000]) | 390 ([351.0000, 427.0000]) |

## InterVar criterion frequency

| Criterion | All analyzed variants | Test-split variants | Test-split count 95% CI |
|---|---:|---:|---|
| PVS1 | 3827 | 1519 | [1487.0000, 1550.0000] |
| PS1 | 3 | 2 | [0.0000, 5.0000] |
| PS2 | 0 | 0 | [0.0000, 0.0000] |
| PS3 | 0 | 0 | [0.0000, 0.0000] |
| PS4 | 1 | 0 | [0.0000, 0.0000] |
| PS5 | 0 | 0 | [0.0000, 0.0000] |
| PM1 | 1593 | 948 | [891.0000, 1005.0000] |
| PM2 | 11084 | 8380 | [8298.0000, 8458.0000] |
| PM3 | 0 | 0 | [0.0000, 0.0000] |
| PM4 | 71 | 20 | [12.0000, 29.0000] |
| PM5 | 23 | 13 | [6.0000, 20.0000] |
| PM6 | 0 | 0 | [0.0000, 0.0000] |
| PM7 | 0 | 0 | [0.0000, 0.0000] |
| PP1 | 0 | 0 | [0.0000, 0.0000] |
| PP2 | 80 | 27 | [17.0000, 38.0000] |
| PP3 | 1806 | 770 | [726.0000, 814.0000] |
| PP4 | 0 | 0 | [0.0000, 0.0000] |
| PP5 | 1121 | 6 | [2.0000, 12.0000] |
| PP6 | 0 | 0 | [0.0000, 0.0000] |
| BA1 | 2228 | 16 | [9.0000, 25.0000] |
| BS1 | 3833 | 70 | [54.0000, 87.0000] |
| BS2 | 0 | 0 | [0.0000, 0.0000] |
| BS3 | 0 | 0 | [0.0000, 0.0000] |
| BS4 | 0 | 0 | [0.0000, 0.0000] |
| BS5 | 0 | 0 | [0.0000, 0.0000] |
| BP1 | 457 | 214 | [187.0000, 242.0000] |
| BP2 | 0 | 0 | [0.0000, 0.0000] |
| BP3 | 28 | 13 | [6.0000, 20.0000] |
| BP4 | 6383 | 5179 | [5091.0000, 5268.0000] |
| BP5 | 0 | 0 | [0.0000, 0.0000] |
| BP6 | 1741 | 0 | [0.0000, 0.0000] |
| BP7 | 5306 | 4371 | [4278.0000, 4462.0000] |
| BP8 | 0 | 0 | [0.0000, 0.0000] |

InterVar uses ClinVar-derived evidence, including PS1, PP5 and BP6. Its agreement with ClinVar labels is therefore circular; InterVar is a reference method, not an independent benchmark.
