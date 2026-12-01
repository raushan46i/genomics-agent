# Evaluation summary

Scope: chromosome 22; test split size 10417.

## Coverage definitions

| Definition | Records | Percent of all records |
| --- | ---: | ---: |
| Any predictor score | 90450 / 95318 | 94.8929% |
| M6 model call | 62684 / 95318 | 65.7630% |
| ACMG tier assigned, including VUS | 95272 / 95318 | 99.9517% |
| ACMG non-VUS | 54387 / 95318 | 57.0585% |

## Class-only baseline

| View | Accuracy (95% CI) | MCC (95% CI) | AUC (95% CI) |
| --- | --- | --- | --- |
| All labelled | 0.9746 (0.9719-0.9774) | 0.9092 (0.8994-0.9197) | 0.9819 (0.9794-0.9843) |

## Uplift over class-only baseline

| Model | View | Delta MCC (95% CI) | Delta AUC (95% CI) |
| --- | --- | --- | --- |
| Task 9 weighted all | scored_only | 0.1106 (0.0916-0.1304) | 0.0235 (0.0205-0.0264) |
| Task 9 weighted all | all_labelled | -0.2954 ([-0.3199, -0.2728]) | -0.2480 ([-0.2611, -0.2368]) |
| Task 9 weighted no ClinVar | scored_only | 0.0941 (0.0745-0.1156) | 0.0231 (0.0201-0.0263) |
| Task 9 weighted no ClinVar | all_labelled | -0.3068 ([-0.3307, -0.2847]) | -0.2482 ([-0.2603, -0.2370]) |
| M6 (i) with router | scored_only | 0.1184 (0.0912-0.1451) | 0.0871 (0.0748-0.1003) |
| M6 (i) with router | all_labelled | 0.0469 (0.0358-0.0574) | 0.0147 (0.0126-0.0168) |
| M6 (ii) without router | scored_only | 0.1219 (0.0993-0.1487) | 0.0869 (0.0760-0.0990) |
| M6 (ii) without router | all_labelled | 0.0344 (0.0225-0.0456) | 0.0114 (0.0095-0.0133) |
| M6 (iii) without ClinVar predictors | scored_only | 0.1310 (0.1065-0.1554) | 0.0862 (0.0744-0.0984) |
| M6 (iii) without ClinVar predictors | all_labelled | 0.0529 (0.0442-0.0620) | 0.0145 (0.0126-0.0165) |

## Within-group results

| Model group | Model | Accuracy (95% CI) | MCC (95% CI) | AUC (95% CI) |
| --- | --- | --- | --- | --- |
| missense | Class-only baseline | 0.8910 (0.8910-0.8910) | 0.0000 (0.0000-0.0000) | 0.5000 (0.5000-0.5000) |
| missense | M6 (iii) without ClinVar predictors | 0.9659 (0.9571-0.9741) | 0.8194 (0.7717-0.8621) | 0.9870 (0.9807-0.9925) |
| splice_altering | Class-only baseline | 0.9745 (0.9745-0.9745) | 0.0000 (0.0000-0.0000) | 0.5000 (0.5000-0.5000) |
| splice_altering | M6 (iii) without ClinVar predictors | 0.9891 (0.9830-0.9952) | 0.7586 (0.6116-0.8975) | 0.9755 (0.9462-0.9961) |

## ACMG evidence evaluation

Non-VUS evidence coverage: 3652 / 10417 = 35.0581% (95% CI [34.2325, 35.9029]%).

| Method | Non-VUS calls | Accuracy (95% CI) | Sensitivity (95% CI) | Specificity (95% CI) |
| --- | ---: | --- | --- | --- |
| ACMG | 3652 | 0.9890 ([0.9855, 0.9923]) | 0.9903 ([0.9851, 0.9948]) | 0.9881 ([0.9834, 0.9924]) |
| Class-only baseline | 3652 | 0.9882 ([0.9847, 0.9915]) | 0.9903 ([0.9851, 0.9948]) | 0.9867 ([0.9815, 0.9919]) |

## Router-class counts

| Router class | All records | Test records |
| --- | ---: | ---: |
| inframe_indel | 775 | 19 |
| intergenic | 319 | 1 |
| intronic | 7853 | 1566 |
| loss_of_function | 7806 | 1633 |
| missense | 51543 | 1473 |
| splice_altering | 7185 | 876 |
| structural | 3 | 0 |
| synonymous | 14553 | 4146 |
| unclassified | 49 | 0 |
| utr_ncrna | 5232 | 703 |

## Limitations

- The class-only baseline test MCC is 0.9092; baseline performance is not evidence of variant-level discrimination.
- ClinVar-trained predictors introduce circularity; interpret their contribution cautiously.
- The VariationID time split is a proxy for temporal separation, not an independent prospective cohort.
- Tiny and prior-only groups have limited metric support.
- PVS1 is automatic and not gene-checked.
- AF annotations are from older population sources.
- Predictor annotations use dbNSFP 4.2a.
