# gnomAD population-frequency change: test-set comparison

Comparison of the pre-gnomAD archived ACMG report with the current report. Both evaluate the same TEST split; M5 and M6 were not retrained.

## Tier counts

| Tier | Before: records (95% CI) | With gnomAD: records (95% CI) |
| --- | --- | --- |
| Pathogenic | 426 ([393.0000, 462.0000]) | 423 ([390.0000, 459.0000]) |
| Likely pathogenic | 1131 ([1088.0000, 1171.0000]) | 1135 ([1093.0000, 1175.0000]) |
| VUS | 6801 ([6712.0000, 6883.0000]) | 6765 ([6676.0000, 6848.0000]) |
| Likely benign | 2053 ([1977.0000, 2137.0000]) | 2068 ([1994.0000, 2154.0000]) |
| Benign | 6 ([2.0000, 11.0000]) | 26 ([16.0000, 36.0000]) |
| No tier | 0 ([0.0000, 0.0000]) | 0 ([0.0000, 0.0000]) |

## Non-VUS coverage

| Version | Non-VUS calls | Test records | Share (95% CI) |
| --- | ---: | ---: | --- |
| Before | 3616 | 10417 | [33.8869, 35.5861]% |
| With gnomAD | 3652 | 10417 | [34.2325, 35.9029]% |

## Classification metrics among non-VUS calls

| Group | Metric | Before (95% CI) | With gnomAD (95% CI) |
| --- | --- | --- | --- |
| overall | Accuracy | 0.9887 ([0.9851, 0.9920]) | 0.9890 ([0.9855, 0.9923]) |
| overall | Sensitivity | 0.9897 ([0.9845, 0.9942]) | 0.9903 ([0.9851, 0.9948]) |
| overall | Specificity | 0.9879 ([0.9831, 0.9923]) | 0.9881 ([0.9834, 0.9924]) |
| loss_of_function | Accuracy | 0.9833 ([0.9814, 0.9853]) | 0.9840 ([0.9821, 0.9859]) |
| loss_of_function | Sensitivity | 0.9993 ([0.9980, 1.0000]) | 1.0000 ([1.0000, 1.0000]) |
| loss_of_function | Specificity | 0.0741 ([0.0000, 0.1852]) | 0.1071 ([0.0000, 0.2143]) |
| missense | Accuracy | 0.9912 ([0.9912, 0.9912]) | 0.9913 ([0.9913, 0.9913]) |
| missense | Sensitivity | 0.0000 ([0.0000, 0.0000]) | 0.0000 ([0.0000, 0.0000]) |
| missense | Specificity | 1.0000 ([1.0000, 1.0000]) | 1.0000 ([1.0000, 1.0000]) |

## Evidence counts and review queue

| Measure | Before | With gnomAD |
| --- | ---: | ---: |
| PM2 calls, all records | 81497 / 95318 (85.5001%) | 64238 / 95318 (67.3934%) |
| PM2 calls, test split | 10103 / 10417 (96.9857%) | 8452 / 10417 (81.1366%) |
| PM2 calls with no selected AF, all records | 68740 / 95318 (72.1165%) | 27141 / 95318 (28.4742%) |
| PM2 calls with no selected AF, test split | 9238 / 10417 (88.6820%) | 3931 / 10417 (37.7364%) |
| BS1 calls, all / test | 1331 / 3 | 2135 / 41 |
| BA1 calls, all / test | 1981 / 6 | 3732 / 26 |
| High-priority review queue | 7710 / 95318 (8.0887%) | 7963 / 95318 (8.3541%) |

The PM2 missing-AF percentages above use all records or all test records as denominators; PM2-call shares are also recorded in reports/phase4_acmg.md.
