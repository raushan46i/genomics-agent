# Task 10: Evaluation definition and M6 LightGBM fusion

## Split and prior-only groups

- Seed: 20250308
- Test labelled records: 10417
- Bootstrap: 1000 stratified resamples; 95% percentile intervals.
- All score calibration, M5 thresholds/weights, LightGBM CV, OOF calibration, and M6 thresholds use TRAIN only. All three M6 models and Task 9 baselines were fitted before held-out evaluation.
- A modeling group with fewer than 30 TRAIN pathogenic records is prior-only: use its TRAIN pathogenic rate; do not fit predictor calibrators, ensemble weights, or thresholds for that group.

| Model group | Train labelled | Train pathogenic | Train benign | Prior-only |
| --- | ---: | ---: | ---: | --- |
| intronic | 4701 | 9 | 4692 | yes |
| loss_of_function | 3653 | 3517 | 136 | no |
| missense | 2758 | 569 | 2189 | no |
| synonymous | 9016 | 2 | 9014 | yes |
| splice_altering | 1714 | 80 | 1634 | no |
| utr_ncrna | 2305 | 11 | 2294 | yes |
| other | 159 | 27 | 132 | yes |

## CADD_phred AUC diagnostic

- Direction: higher (higher = pathogenic).
- In the all-labelled AUC, an unscored record contributes 0.5 to each positive-negative pair involving it; it is not assigned an artificial low score. Scored records tied with each other also contribute 0.5, matching standard ROC AUC tie handling. The all-labelled prediction view still reports those records as not covered; missing score-based binary predictions are benign.
- The diagnostic uses raw CADD_phred (CADD output, falling back to dbNSFP CADD_phred), pooled across groups for the overall estimate. Per-group estimates are shown only when the group is not prior-only and has at least 20 minority-label test records.

| View | Test labelled | Scored | Unscored | AUC | 95% CI |
| --- | ---: | ---: | ---: | ---: | --- |
| scored_only | 10417 | 9283 | 1134 | 0.9896 | 0.9856-0.9931 |
| all_labelled | 10417 | 9283 | 1134 | 0.7277 | 0.7151-0.7393 |

### CADD_phred scored-only AUC by modeling group

| Model group | Pathogenic | Benign | Scored | Unscored | Status | AUC | 95% CI |
| --- | ---: | ---: | ---: | ---: | --- | ---: | --- |
| missense | 162 | 1311 | 1468 | 5 | scored-only | 0.9568 | 0.9460-0.9663 |
| synonymous | 0 | 4146 | 4145 | 1 | prior-only; counts only |  |  |
| splice_altering | 24 | 852 | 825 | 51 | scored-only | 0.9547 | 0.9066-0.9931 |
| loss_of_function | 1585 | 48 | 696 | 937 | scored-only | 0.9687 | 0.9228-0.9959 |
| intronic | 13 | 1553 | 1476 | 90 | prior-only; counts only |  |  |
| utr_ncrna | 11 | 692 | 661 | 42 | prior-only; counts only |  |  |
| other | 7 | 13 | 12 | 8 | prior-only; counts only |  |  |

The earlier all-labelled AUC of 0.4765 was caused by assigning every unscored CADD record the score -1, below every observed score. It was not caused by reversed direction, score ties, or pooling groups. The corrected all-labelled estimate treats missing-vs-scored pairs as uninformative, rather than as confidently benign.

## Class-only baseline confusion matrix

Predictions use each model group's TRAIN pathogenic rate, with a binary cutoff strictly above 0.5 (ties are benign). Counts below use every labelled test record.

| TP | FP | FN | TN | MCC | MCC 95% CI |
| ---: | ---: | ---: | ---: | ---: | --- |
| 1585 | 48 | 217 | 8567 | 0.9092 | 0.8973-0.9190 |

## M6 training and versions

- lightgbm: 4.7.0
- scikit-learn: 1.9.1
- Fixed parameter grid: num_leaves=[15, 31]; learning_rate=[0.05, 0.1]; n_estimators=[100, 200]; min_child_samples=[20, 50]
- Five-fold shuffled stratified CV uses TRAIN only, ROC AUC for parameter selection, class_weight=balanced, and deterministic single-thread LightGBM. Final probability calibration and MCC threshold selection use the same TRAIN out-of-fold predictions.
- Features are the calibrated score columns plus one missing-score flag per predictor; absent scores remain NaN. Router group is categorical in M6 (i) and (iii).
- M6 (i) includes router group as a categorical feature; M6 (ii) omits that feature; M6 (iii) includes router group and omits ClinPred and AlphaMissense.
- ClinPred documentation states it used ClinVar labels for training ([ClinPred, PubMed 30220433](https://pubmed.ncbi.nlm.nih.gov/30220433/)). AlphaMissense documentation states released scores were calibrated against a ClinVar validation set ([AlphaMissense, Science](https://www.science.org/doi/10.1126/science.adg7492)).

| Model | Selected parameters | Train CV AUC | OOF train AUC | OOF train MCC | OOF threshold | Saved model |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| M6 (i) with router | learning_rate=0.05, min_child_samples=50, n_estimators=100, num_leaves=15 | 0.993685 | 0.993047 | 0.95311139 | 0.5 | `models/m6_with_router.joblib` |
| M6 (ii) without router | learning_rate=0.05, min_child_samples=20, n_estimators=100, num_leaves=15 | 0.988365 | 0.987751 | 0.94009382 | 0.514285714286 | `models/m6_without_router.joblib` |
| M6 (iii) without ClinVar predictors | learning_rate=0.1, min_child_samples=20, n_estimators=100, num_leaves=15 | 0.991803 | 0.991252 | 0.93603105 | 0.627906976744 | `models/m6_without_clinvar.joblib` |

## Overall held-out test metrics

The class-only baseline is listed beside every model. `scored_only` uses that model's covered records; `all_labelled` includes every labelled test record and reports predictor coverage separately. Every metric includes a 95% bootstrap CI.

| Model | View | Test labelled | Evaluated | Scored | Unscored | Coverage % | Accuracy | Accuracy 95% CI | MCC | MCC 95% CI | AUC | AUC 95% CI |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | ---: | --- |
| Class-only baseline | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9734 | 0.9705-0.9764 | 0.8319 | 0.8127-0.8519 | 0.9686 | 0.9634-0.9731 |
| Class-only baseline | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.9746 | 0.9719-0.9774 | 0.9092 | 0.8994-0.9197 | 0.9819 | 0.9794-0.9843 |
| CADD_phred baseline | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9815 | 0.9788-0.9842 | 0.8923 | 0.8766-0.9079 | 0.9872 | 0.9836-0.9909 |
| CADD_phred baseline | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.8928 | 0.8885-0.8970 | 0.5753 | 0.5546-0.5953 | 0.7311 | 0.7198-0.7424 |
| Task 9 weighted all | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9904 | 0.9884-0.9921 | 0.9425 | 0.9303-0.9530 | 0.9921 | 0.9888-0.9951 |
| Task 9 weighted all | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.9007 | 0.8964-0.9051 | 0.6138 | 0.5938-0.6336 | 0.7339 | 0.7215-0.7460 |
| Task 9 weighted no ClinVar | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9877 | 0.9855-0.9898 | 0.9260 | 0.9125-0.9387 | 0.9917 | 0.9885-0.9947 |
| Task 9 weighted no ClinVar | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.8983 | 0.8942-0.9024 | 0.6024 | 0.5829-0.6207 | 0.7337 | 0.7229-0.7447 |
| M6 (i) with router | scored_only | 10417 | 2989 | 2989 | 7428 | 28.6935 | 0.9699 | 0.9635-0.9759 | 0.9281 | 0.9138-0.9422 | 0.9968 | 0.9945-0.9984 |
| M6 (i) with router | all_labelled | 10417 | 10417 | 2989 | 7428 | 28.6935 | 0.9873 | 0.9852-0.9893 | 0.9562 | 0.9489-0.9632 | 0.9966 | 0.9953-0.9977 |
| M6 (ii) without router | scored_only | 10417 | 2989 | 2989 | 7428 | 28.6935 | 0.9716 | 0.9655-0.9772 | 0.9317 | 0.9176-0.9446 | 0.9965 | 0.9945-0.9980 |
| M6 (ii) without router | all_labelled | 10417 | 10417 | 2989 | 7428 | 28.6935 | 0.9835 | 0.9810-0.9860 | 0.9436 | 0.9352-0.9519 | 0.9933 | 0.9915-0.9950 |
| M6 (iii) without ClinVar predictors | scored_only | 10417 | 2989 | 2989 | 7428 | 28.6935 | 0.9762 | 0.9709-0.9813 | 0.9407 | 0.9272-0.9533 | 0.9958 | 0.9940-0.9974 |
| M6 (iii) without ClinVar predictors | all_labelled | 10417 | 10417 | 2989 | 7428 | 28.6935 | 0.9892 | 0.9872-0.9912 | 0.9622 | 0.9550-0.9690 | 0.9964 | 0.9952-0.9976 |

## Within-group scored-only test metrics

Groups with fewer than 20 minority-label test records are labelled `n too small`; their counts are shown without AUC or MCC. Prior-only groups are counts-only regardless of test counts.

| Model | Model group | Pathogenic | Benign | Minority-label records | Scored | Unscored | Status | Accuracy | Accuracy 95% CI | MCC | MCC 95% CI | AUC | AUC 95% CI |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | ---: | --- | ---: | --- |
| Class-only baseline | intronic | 13 | 1553 | 13 | 1476 | 90 | prior-only; counts only |  |  |  |  |  |  |
| CADD_phred baseline | intronic | 13 | 1553 | 13 | 1476 | 90 | prior-only; counts only |  |  |  |  |  |  |
| Task 9 weighted all | intronic | 13 | 1553 | 13 | 1476 | 90 | prior-only; counts only |  |  |  |  |  |  |
| Task 9 weighted no ClinVar | intronic | 13 | 1553 | 13 | 1476 | 90 | prior-only; counts only |  |  |  |  |  |  |
| M6 (i) with router | intronic | 13 | 1553 | 13 | 0 | 1566 | prior-only; counts only |  |  |  |  |  |  |
| M6 (ii) without router | intronic | 13 | 1553 | 13 | 0 | 1566 | prior-only; counts only |  |  |  |  |  |  |
| M6 (iii) without ClinVar predictors | intronic | 13 | 1553 | 13 | 0 | 1566 | prior-only; counts only |  |  |  |  |  |  |
| Class-only baseline | loss_of_function | 1585 | 48 | 48 | 696 | 937 | scored-only | 0.9382 | 0.9382-0.9382 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| CADD_phred baseline | loss_of_function | 1585 | 48 | 48 | 696 | 937 | scored-only | 0.9813 | 0.9713-0.9899 | 0.8407 | 0.7526-0.9166 | 0.9687 | 0.9201-0.9958 |
| Task 9 weighted all | loss_of_function | 1585 | 48 | 48 | 696 | 937 | scored-only | 0.9784 | 0.9670-0.9885 | 0.8121 | 0.7181-0.8989 | 0.9778 | 0.9512-0.9967 |
| Task 9 weighted no ClinVar | loss_of_function | 1585 | 48 | 48 | 696 | 937 | scored-only | 0.9784 | 0.9684-0.9885 | 0.8162 | 0.7309-0.9009 | 0.9714 | 0.9380-0.9947 |
| M6 (i) with router | loss_of_function | 1585 | 48 | 48 | 696 | 937 | scored-only | 0.9828 | 0.9727-0.9914 | 0.8436 | 0.7484-0.9234 | 0.9850 | 0.9691-0.9961 |
| M6 (ii) without router | loss_of_function | 1585 | 48 | 48 | 696 | 937 | scored-only | 0.9828 | 0.9727-0.9914 | 0.8436 | 0.7520-0.9235 | 0.9848 | 0.9694-0.9960 |
| M6 (iii) without ClinVar predictors | loss_of_function | 1585 | 48 | 48 | 696 | 937 | scored-only | 0.9828 | 0.9727-0.9914 | 0.8457 | 0.7484-0.9243 | 0.9720 | 0.9260-0.9962 |
| Class-only baseline | missense | 162 | 1311 | 162 | 1468 | 5 | scored-only | 0.8910 | 0.8910-0.8910 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| CADD_phred baseline | missense | 162 | 1311 | 162 | 1468 | 5 | scored-only | 0.9176 | 0.9026-0.9305 | 0.6498 | 0.5984-0.7000 | 0.9568 | 0.9458-0.9670 |
| Task 9 weighted all | missense | 162 | 1311 | 162 | 1468 | 5 | scored-only | 0.9707 | 0.9619-0.9789 | 0.8552 | 0.8156-0.8936 | 0.9900 | 0.9843-0.9946 |
| Task 9 weighted no ClinVar | missense | 162 | 1311 | 162 | 1468 | 5 | scored-only | 0.9564 | 0.9455-0.9653 | 0.7755 | 0.7210-0.8219 | 0.9818 | 0.9751-0.9876 |
| M6 (i) with router | missense | 162 | 1311 | 162 | 1468 | 5 | scored-only | 0.9550 | 0.9441-0.9653 | 0.8112 | 0.7734-0.8488 | 0.9934 | 0.9888-0.9972 |
| M6 (ii) without router | missense | 162 | 1311 | 162 | 1468 | 5 | scored-only | 0.9571 | 0.9469-0.9666 | 0.8146 | 0.7760-0.8513 | 0.9925 | 0.9876-0.9962 |
| M6 (iii) without ClinVar predictors | missense | 162 | 1311 | 162 | 1468 | 5 | scored-only | 0.9659 | 0.9571-0.9741 | 0.8194 | 0.7717-0.8621 | 0.9870 | 0.9807-0.9925 |
| Class-only baseline | synonymous | 0 | 4146 | 0 | 4145 | 1 | prior-only; counts only |  |  |  |  |  |  |
| CADD_phred baseline | synonymous | 0 | 4146 | 0 | 4145 | 1 | prior-only; counts only |  |  |  |  |  |  |
| Task 9 weighted all | synonymous | 0 | 4146 | 0 | 4145 | 1 | prior-only; counts only |  |  |  |  |  |  |
| Task 9 weighted no ClinVar | synonymous | 0 | 4146 | 0 | 4145 | 1 | prior-only; counts only |  |  |  |  |  |  |
| M6 (i) with router | synonymous | 0 | 4146 | 0 | 0 | 4146 | prior-only; counts only |  |  |  |  |  |  |
| M6 (ii) without router | synonymous | 0 | 4146 | 0 | 0 | 4146 | prior-only; counts only |  |  |  |  |  |  |
| M6 (iii) without ClinVar predictors | synonymous | 0 | 4146 | 0 | 0 | 4146 | prior-only; counts only |  |  |  |  |  |  |
| Class-only baseline | splice_altering | 24 | 852 | 24 | 825 | 51 | scored-only | 0.9745 | 0.9745-0.9745 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| CADD_phred baseline | splice_altering | 24 | 852 | 24 | 825 | 51 | scored-only | 0.9818 | 0.9721-0.9903 | 0.6757 | 0.5222-0.8141 | 0.9547 | 0.9049-0.9938 |
| Task 9 weighted all | splice_altering | 24 | 852 | 24 | 825 | 51 | scored-only | 0.9903 | 0.9830-0.9964 | 0.7961 | 0.6469-0.9253 | 0.9659 | 0.9189-0.9981 |
| Task 9 weighted no ClinVar | splice_altering | 24 | 852 | 24 | 825 | 51 | scored-only | 0.9855 | 0.9770-0.9927 | 0.7347 | 0.6131-0.8622 | 0.9660 | 0.9171-0.9981 |
| M6 (i) with router | splice_altering | 24 | 852 | 24 | 825 | 51 | scored-only | 0.9855 | 0.9770-0.9927 | 0.7206 | 0.5673-0.8608 | 0.9611 | 0.9007-0.9968 |
| M6 (ii) without router | splice_altering | 24 | 852 | 24 | 825 | 51 | scored-only | 0.9879 | 0.9806-0.9952 | 0.7557 | 0.6080-0.8987 | 0.9603 | 0.9006-0.9962 |
| M6 (iii) without ClinVar predictors | splice_altering | 24 | 852 | 24 | 825 | 51 | scored-only | 0.9891 | 0.9830-0.9952 | 0.7586 | 0.6116-0.8975 | 0.9755 | 0.9462-0.9961 |
| Class-only baseline | utr_ncrna | 11 | 692 | 11 | 661 | 42 | prior-only; counts only |  |  |  |  |  |  |
| CADD_phred baseline | utr_ncrna | 11 | 692 | 11 | 661 | 42 | prior-only; counts only |  |  |  |  |  |  |
| Task 9 weighted all | utr_ncrna | 11 | 692 | 11 | 661 | 42 | prior-only; counts only |  |  |  |  |  |  |
| Task 9 weighted no ClinVar | utr_ncrna | 11 | 692 | 11 | 661 | 42 | prior-only; counts only |  |  |  |  |  |  |
| M6 (i) with router | utr_ncrna | 11 | 692 | 11 | 0 | 703 | prior-only; counts only |  |  |  |  |  |  |
| M6 (ii) without router | utr_ncrna | 11 | 692 | 11 | 0 | 703 | prior-only; counts only |  |  |  |  |  |  |
| M6 (iii) without ClinVar predictors | utr_ncrna | 11 | 692 | 11 | 0 | 703 | prior-only; counts only |  |  |  |  |  |  |
| Class-only baseline | other | 7 | 13 | 7 | 12 | 8 | prior-only; counts only |  |  |  |  |  |  |
| CADD_phred baseline | other | 7 | 13 | 7 | 12 | 8 | prior-only; counts only |  |  |  |  |  |  |
| Task 9 weighted all | other | 7 | 13 | 7 | 12 | 8 | prior-only; counts only |  |  |  |  |  |  |
| Task 9 weighted no ClinVar | other | 7 | 13 | 7 | 12 | 8 | prior-only; counts only |  |  |  |  |  |  |
| M6 (i) with router | other | 7 | 13 | 7 | 0 | 20 | prior-only; counts only |  |  |  |  |  |  |
| M6 (ii) without router | other | 7 | 13 | 7 | 0 | 20 | prior-only; counts only |  |  |  |  |  |  |
| M6 (iii) without ClinVar predictors | other | 7 | 13 | 7 | 0 | 20 | prior-only; counts only |  |  |  |  |  |  |

## Uplift over class-only baseline

Deltas are paired on the same test records, with a stratified bootstrap CI. Scored-only deltas use each candidate model's covered subset; all-labelled deltas use all labels.

| Model | View | Delta MCC | Delta MCC 95% CI | Delta AUC | Delta AUC 95% CI |
| --- | --- | ---: | --- | ---: | --- |
| Task 9 weighted all | scored_only | 0.1106 | 0.0916-0.1304 | 0.0235 | 0.0205-0.0264 |
| Task 9 weighted all | all_labelled | -0.2954 | [-0.3199, -0.2728] | -0.2480 | [-0.2611, -0.2368] |
| Task 9 weighted no ClinVar | scored_only | 0.0941 | 0.0745-0.1156 | 0.0231 | 0.0201-0.0263 |
| Task 9 weighted no ClinVar | all_labelled | -0.3068 | [-0.3307, -0.2847] | -0.2482 | [-0.2603, -0.2370] |
| M6 (i) with router | scored_only | 0.1184 | 0.0912-0.1451 | 0.0871 | 0.0748-0.1003 |
| M6 (i) with router | all_labelled | 0.0469 | 0.0358-0.0574 | 0.0147 | 0.0126-0.0168 |
| M6 (ii) without router | scored_only | 0.1219 | 0.0993-0.1487 | 0.0869 | 0.0760-0.0990 |
| M6 (ii) without router | all_labelled | 0.0344 | 0.0225-0.0456 | 0.0114 | 0.0095-0.0133 |
| M6 (iii) without ClinVar predictors | scored_only | 0.1310 | 0.1065-0.1554 | 0.0862 | 0.0744-0.0984 |
| M6 (iii) without ClinVar predictors | all_labelled | 0.0529 | 0.0442-0.0620 | 0.0145 | 0.0126-0.0165 |

## Test-set predictor coverage

| Model | Scored records | Unscored records | Coverage % |
| --- | ---: | ---: | ---: |
| Class-only baseline | 9283 | 1134 | 89.1139 |
| CADD_phred baseline | 9283 | 1134 | 89.1139 |
| Task 9 weighted all | 9283 | 1134 | 89.1139 |
| Task 9 weighted no ClinVar | 9283 | 1134 | 89.1139 |
| M6 (i) with router | 2989 | 7428 | 28.6935 |
| M6 (ii) without router | 2989 | 7428 | 28.6935 |
| M6 (iii) without ClinVar predictors | 2989 | 7428 | 28.6935 |

## M6 feature importance (LightGBM gain)

### M6 (i) with router

| Feature | Gain |
| --- | ---: |
| cal_cadd_raw | 84847.40858197 |
| cal_clinpred | 13101.79635692 |
| router_group | 2677.97797143 |
| cal_revel | 1697.46820092 |
| cal_fathmm_mkl | 538.81491113 |
| cal_alphamissense | 512.39729834 |
| cal_dbscsnv_rf | 321.63929033 |
| cal_dbnsfp_cadd_raw | 305.39385355 |
| cal_dbscsnv_ada | 269.83256948 |
| cal_dann | 184.08966053 |
| cal_sift | 151.69065917 |
| cal_polyphen2_hvar | 137.72237015 |
| cal_cadd | 93.33533049 |
| cal_dbnsfp_cadd_phred | 49.78514004 |
| cal_polyphen2_hdiv | 24.89555025 |
| missing_sift | 0.00000000 |
| missing_polyphen2_hdiv | 0.00000000 |
| missing_polyphen2_hvar | 0.00000000 |
| missing_revel | 0.00000000 |
| missing_clinpred | 0.00000000 |
| missing_dbnsfp_cadd_raw | 0.00000000 |
| missing_dbnsfp_cadd_phred | 0.00000000 |
| missing_cadd_raw | 0.00000000 |
| missing_cadd | 0.00000000 |
| missing_dann | 0.00000000 |
| missing_fathmm_mkl | 0.00000000 |
| missing_alphamissense | 0.00000000 |
| missing_dbscsnv_ada | 0.00000000 |
| missing_dbscsnv_rf | 0.00000000 |
### M6 (ii) without router

| Feature | Gain |
| --- | ---: |
| cal_cadd_raw | 83563.42969060 |
| cal_clinpred | 12771.88916171 |
| cal_revel | 1379.07760906 |
| cal_dbnsfp_cadd_raw | 780.88832867 |
| cal_fathmm_mkl | 671.18338299 |
| cal_alphamissense | 592.30615783 |
| cal_dbscsnv_ada | 431.45706141 |
| cal_dbscsnv_rf | 243.87291777 |
| cal_sift | 242.59333122 |
| cal_dann | 212.53843963 |
| cal_polyphen2_hdiv | 113.86417007 |
| cal_polyphen2_hvar | 112.15342927 |
| cal_dbnsfp_cadd_phred | 47.23577023 |
| cal_cadd | 32.00490069 |
| missing_polyphen2_hdiv | 8.43679047 |
| missing_sift | 0.00000000 |
| missing_polyphen2_hvar | 0.00000000 |
| missing_revel | 0.00000000 |
| missing_clinpred | 0.00000000 |
| missing_dbnsfp_cadd_raw | 0.00000000 |
| missing_dbnsfp_cadd_phred | 0.00000000 |
| missing_cadd_raw | 0.00000000 |
| missing_cadd | 0.00000000 |
| missing_dann | 0.00000000 |
| missing_fathmm_mkl | 0.00000000 |
| missing_alphamissense | 0.00000000 |
| missing_dbscsnv_ada | 0.00000000 |
| missing_dbscsnv_rf | 0.00000000 |
### M6 (iii) without ClinVar predictors

| Feature | Gain |
| --- | ---: |
| cal_cadd_raw | 43872.11923441 |
| cal_revel | 5217.96426794 |
| router_group | 2023.96967971 |
| cal_fathmm_mkl | 542.17260697 |
| cal_dbnsfp_cadd_raw | 421.88925096 |
| cal_dann | 300.18589535 |
| cal_polyphen2_hvar | 251.48123893 |
| cal_sift | 237.35031477 |
| cal_dbscsnv_ada | 224.75296518 |
| cal_dbscsnv_rf | 180.82664344 |
| cal_polyphen2_hdiv | 95.80698401 |
| cal_dbnsfp_cadd_phred | 87.90772033 |
| cal_cadd | 82.98822090 |
| missing_sift | 0.00000000 |
| missing_polyphen2_hdiv | 0.00000000 |
| missing_polyphen2_hvar | 0.00000000 |
| missing_revel | 0.00000000 |
| missing_dbnsfp_cadd_raw | 0.00000000 |
| missing_dbnsfp_cadd_phred | 0.00000000 |
| missing_cadd_raw | 0.00000000 |
| missing_cadd | 0.00000000 |
| missing_dann | 0.00000000 |
| missing_fathmm_mkl | 0.00000000 |
| missing_dbscsnv_ada | 0.00000000 |
| missing_dbscsnv_rf | 0.00000000 |
