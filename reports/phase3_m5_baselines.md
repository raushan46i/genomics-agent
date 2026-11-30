# M5 calibration and baseline evaluation

## Split and model groups

- Train labelled records: 24306
- Test labelled records: 10417
- Train VariationID range: 51-2793288
- Test VariationID range: 2793317-4796737
- Boundary midpoint: 2,793,302.5 (between train max 2793288 and test min 2793317)
- Train contains the oldest 70% of broad-labelled, scorable IDs; test contains the newest 30%.
- For modelling only, structural, inframe_indel, intergenic, and unclassified are merged into `other`.
- Prior-only groups (<30 train pathogenic records): intronic, other, synonymous, utr_ncrna.

| split | model_group | labelled_records | pathogenic | benign |
| --- | --- | --- | --- | --- |
| train | intronic | 4701 | 9 | 4692 |
| train | loss_of_function | 3653 | 3517 | 136 |
| train | missense | 2758 | 569 | 2189 |
| train | synonymous | 9016 | 2 | 9014 |
| train | splice_altering | 1714 | 80 | 1634 |
| train | utr_ncrna | 2305 | 11 | 2294 |
| train | other | 159 | 27 | 132 |
| train | total | 24306 | 4215 | 20091 |
| test | intronic | 1566 | 13 | 1553 |
| test | loss_of_function | 1633 | 1585 | 48 |
| test | missense | 1473 | 162 | 1311 |
| test | synonymous | 4146 | 0 | 4146 |
| test | splice_altering | 876 | 24 | 852 |
| test | utr_ncrna | 703 | 11 | 692 |
| test | other | 20 | 7 | 13 |
| test | total | 10417 | 1802 | 8615 |

## Train-only score harmonisation and calibration

Each score is converted to an empirical midrank on [0, 1] using training-split score values only. SIFT is negated before ranking because lower values indicate greater deleteriousness. An isotonic model is fitted per predictor and model group on broad-labelled training records with that score; prior-only groups skip calibration, and other groups with fewer than 100 scored records receive blank calibrated values.

Every numeric CADD field is harmonised and calibrated. The ensemble uses one canonical CADD channel, CADD_phred (standalone CADD, falling back to dbNSFP CADD_phred); the separate CADD raw and dbNSFP CADD raw/phred calibrated columns are not added as duplicate ensemble weights.

Calibration status (`skipped_lt100` means no model was fitted):

| model_group | predictor | labelled_train_scored | status |
| --- | --- | --- | --- |
| intronic | sift | 0 | prior_only |
| intronic | polyphen2_hdiv | 0 | prior_only |
| intronic | polyphen2_hvar | 0 | prior_only |
| intronic | revel | 0 | prior_only |
| intronic | clinpred | 0 | prior_only |
| intronic | dbnsfp_cadd_raw | 0 | prior_only |
| intronic | dbnsfp_cadd_phred | 0 | prior_only |
| intronic | cadd_raw | 4578 | prior_only |
| intronic | cadd | 4578 | prior_only |
| intronic | dann | 0 | prior_only |
| intronic | fathmm_mkl | 0 | prior_only |
| intronic | alphamissense | 0 | prior_only |
| intronic | dbscsnv_ada | 373 | prior_only |
| intronic | dbscsnv_rf | 373 | prior_only |
| loss_of_function | sift | 35 | skipped_lt100 |
| loss_of_function | polyphen2_hdiv | 28 | skipped_lt100 |
| loss_of_function | polyphen2_hvar | 28 | skipped_lt100 |
| loss_of_function | revel | 39 | skipped_lt100 |
| loss_of_function | clinpred | 176 | fit |
| loss_of_function | dbnsfp_cadd_raw | 1631 | fit |
| loss_of_function | dbnsfp_cadd_phred | 1631 | fit |
| loss_of_function | cadd_raw | 1887 | fit |
| loss_of_function | cadd | 1887 | fit |
| loss_of_function | dann | 1631 | fit |
| loss_of_function | fathmm_mkl | 1631 | fit |
| loss_of_function | alphamissense | 8 | skipped_lt100 |
| loss_of_function | dbscsnv_ada | 657 | fit |
| loss_of_function | dbscsnv_rf | 657 | fit |
| missense | sift | 2362 | fit |
| missense | polyphen2_hdiv | 2004 | fit |
| missense | polyphen2_hvar | 2004 | fit |
| missense | revel | 2468 | fit |
| missense | clinpred | 2414 | fit |
| missense | dbnsfp_cadd_raw | 2485 | fit |
| missense | dbnsfp_cadd_phred | 2485 | fit |
| missense | cadd_raw | 2742 | fit |
| missense | cadd | 2742 | fit |
| missense | dann | 2484 | fit |
| missense | fathmm_mkl | 2484 | fit |
| missense | alphamissense | 2045 | fit |
| missense | dbscsnv_ada | 14 | skipped_lt100 |
| missense | dbscsnv_rf | 14 | skipped_lt100 |
| synonymous | sift | 12 | prior_only |
| synonymous | polyphen2_hdiv | 0 | prior_only |
| synonymous | polyphen2_hvar | 0 | prior_only |
| synonymous | revel | 12 | prior_only |
| synonymous | clinpred | 12 | prior_only |
| synonymous | dbnsfp_cadd_raw | 13 | prior_only |
| synonymous | dbnsfp_cadd_phred | 13 | prior_only |
| synonymous | cadd_raw | 9012 | prior_only |
| synonymous | cadd | 9012 | prior_only |
| synonymous | dann | 13 | prior_only |
| synonymous | fathmm_mkl | 13 | prior_only |
| synonymous | alphamissense | 0 | prior_only |
| synonymous | dbscsnv_ada | 7 | prior_only |
| synonymous | dbscsnv_rf | 7 | prior_only |
| splice_altering | sift | 122 | fit |
| splice_altering | polyphen2_hdiv | 95 | skipped_lt100 |
| splice_altering | polyphen2_hvar | 95 | skipped_lt100 |
| splice_altering | revel | 124 | fit |
| splice_altering | clinpred | 123 | fit |
| splice_altering | dbnsfp_cadd_raw | 126 | fit |
| splice_altering | dbnsfp_cadd_phred | 126 | fit |
| splice_altering | cadd_raw | 1646 | fit |
| splice_altering | cadd | 1646 | fit |
| splice_altering | dann | 125 | fit |
| splice_altering | fathmm_mkl | 125 | fit |
| splice_altering | alphamissense | 97 | skipped_lt100 |
| splice_altering | dbscsnv_ada | 1233 | fit |
| splice_altering | dbscsnv_rf | 1233 | fit |
| utr_ncrna | sift | 2 | prior_only |
| utr_ncrna | polyphen2_hdiv | 2 | prior_only |
| utr_ncrna | polyphen2_hvar | 2 | prior_only |
| utr_ncrna | revel | 2 | prior_only |
| utr_ncrna | clinpred | 2 | prior_only |
| utr_ncrna | dbnsfp_cadd_raw | 2 | prior_only |
| utr_ncrna | dbnsfp_cadd_phred | 2 | prior_only |
| utr_ncrna | cadd_raw | 2257 | prior_only |
| utr_ncrna | cadd | 2257 | prior_only |
| utr_ncrna | dann | 2 | prior_only |
| utr_ncrna | fathmm_mkl | 2 | prior_only |
| utr_ncrna | alphamissense | 1 | prior_only |
| utr_ncrna | dbscsnv_ada | 126 | prior_only |
| utr_ncrna | dbscsnv_rf | 126 | prior_only |
| other | sift | 0 | prior_only |
| other | polyphen2_hdiv | 0 | prior_only |
| other | polyphen2_hvar | 0 | prior_only |
| other | revel | 0 | prior_only |
| other | clinpred | 0 | prior_only |
| other | dbnsfp_cadd_raw | 0 | prior_only |
| other | dbnsfp_cadd_phred | 0 | prior_only |
| other | cadd_raw | 132 | prior_only |
| other | cadd | 132 | prior_only |
| other | dann | 0 | prior_only |
| other | fathmm_mkl | 0 | prior_only |
| other | alphamissense | 0 | prior_only |
| other | dbscsnv_ada | 0 | prior_only |
| other | dbscsnv_rf | 0 | prior_only |

Train-derived ensemble weights use `max(train AUC - 0.5, 0)` per predictor and group. If all available weights are zero, available predictors receive equal weights. CADD and ensemble decision thresholds are selected per model group on training data to maximise MCC; MCC ties select the largest threshold (the more benign decision). Prior-only groups use their train pathogenic rate and have no predictor weights or fitted thresholds.

### Train-derived thresholds

| baseline | model_group | threshold |
| --- | --- | --- |
| cadd_phred | loss_of_function | 17.22 |
| cadd_phred | missense | 24.5 |
| cadd_phred | splice_altering | 20.4 |
| weighted_all | loss_of_function | 0.705347500934 |
| weighted_all | missense | 0.458724371973 |
| weighted_all | splice_altering | 0.498222289278 |
| weighted_no_clinvar | loss_of_function | 0.8 |
| weighted_no_clinvar | missense | 0.465889575009 |
| weighted_no_clinvar | splice_altering | 0.414589432096 |

### Train-derived predictor weights

| ensemble | model_group | predictor | labelled_train_scored | train_auc | weight |
| --- | --- | --- | --- | --- | --- |
| weighted_all | loss_of_function | sift | 0 | NA | 0.00000000 |
| weighted_all | loss_of_function | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_all | loss_of_function | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_all | loss_of_function | revel | 0 | NA | 0.00000000 |
| weighted_all | loss_of_function | clinpred | 176 | 0.996443 | 0.49644309 |
| weighted_all | loss_of_function | cadd | 1887 | 0.952132 | 0.45213220 |
| weighted_all | loss_of_function | dann | 1631 | 0.837330 | 0.33733020 |
| weighted_all | loss_of_function | fathmm_mkl | 1631 | 0.871125 | 0.37112504 |
| weighted_all | loss_of_function | alphamissense | 0 | NA | 0.00000000 |
| weighted_all | loss_of_function | dbscsnv_ada | 657 | 0.666667 | 0.16666667 |
| weighted_all | loss_of_function | dbscsnv_rf | 657 | 0.704429 | 0.20442908 |
| weighted_all | missense | sift | 2362 | 0.854085 | 0.35408463 |
| weighted_all | missense | polyphen2_hdiv | 2004 | 0.903068 | 0.40306841 |
| weighted_all | missense | polyphen2_hvar | 2004 | 0.920419 | 0.42041897 |
| weighted_all | missense | revel | 2468 | 0.971217 | 0.47121684 |
| weighted_all | missense | clinpred | 2414 | 0.988693 | 0.48869277 |
| weighted_all | missense | cadd | 2742 | 0.938011 | 0.43801115 |
| weighted_all | missense | dann | 2484 | 0.853705 | 0.35370499 |
| weighted_all | missense | fathmm_mkl | 2484 | 0.873774 | 0.37377399 |
| weighted_all | missense | alphamissense | 2045 | 0.965258 | 0.46525833 |
| weighted_all | missense | dbscsnv_ada | 0 | NA | 0.00000000 |
| weighted_all | missense | dbscsnv_rf | 0 | NA | 0.00000000 |
| weighted_all | splice_altering | sift | 122 | 0.832143 | 0.33214286 |
| weighted_all | splice_altering | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_all | splice_altering | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_all | splice_altering | revel | 124 | 0.969744 | 0.46974432 |
| weighted_all | splice_altering | clinpred | 123 | 0.993605 | 0.49360465 |
| weighted_all | splice_altering | cadd | 1646 | 0.971339 | 0.47133915 |
| weighted_all | splice_altering | dann | 125 | 0.852273 | 0.35227273 |
| weighted_all | splice_altering | fathmm_mkl | 125 | 0.904882 | 0.40488215 |
| weighted_all | splice_altering | alphamissense | 0 | NA | 0.00000000 |
| weighted_all | splice_altering | dbscsnv_ada | 1233 | 0.960278 | 0.46027836 |
| weighted_all | splice_altering | dbscsnv_rf | 1233 | 0.970854 | 0.47085365 |
| weighted_no_clinvar | loss_of_function | sift | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | revel | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | cadd | 1887 | 0.952132 | 0.45213220 |
| weighted_no_clinvar | loss_of_function | dann | 1631 | 0.837330 | 0.33733020 |
| weighted_no_clinvar | loss_of_function | fathmm_mkl | 1631 | 0.871125 | 0.37112504 |
| weighted_no_clinvar | loss_of_function | dbscsnv_ada | 657 | 0.666667 | 0.16666667 |
| weighted_no_clinvar | loss_of_function | dbscsnv_rf | 657 | 0.704429 | 0.20442908 |
| weighted_no_clinvar | missense | sift | 2362 | 0.854085 | 0.35408463 |
| weighted_no_clinvar | missense | polyphen2_hdiv | 2004 | 0.903068 | 0.40306841 |
| weighted_no_clinvar | missense | polyphen2_hvar | 2004 | 0.920419 | 0.42041897 |
| weighted_no_clinvar | missense | revel | 2468 | 0.971217 | 0.47121684 |
| weighted_no_clinvar | missense | cadd | 2742 | 0.938011 | 0.43801115 |
| weighted_no_clinvar | missense | dann | 2484 | 0.853705 | 0.35370499 |
| weighted_no_clinvar | missense | fathmm_mkl | 2484 | 0.873774 | 0.37377399 |
| weighted_no_clinvar | missense | dbscsnv_ada | 0 | NA | 0.00000000 |
| weighted_no_clinvar | missense | dbscsnv_rf | 0 | NA | 0.00000000 |
| weighted_no_clinvar | splice_altering | sift | 122 | 0.832143 | 0.33214286 |
| weighted_no_clinvar | splice_altering | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_no_clinvar | splice_altering | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_no_clinvar | splice_altering | revel | 124 | 0.969744 | 0.46974432 |
| weighted_no_clinvar | splice_altering | cadd | 1646 | 0.971339 | 0.47133915 |
| weighted_no_clinvar | splice_altering | dann | 125 | 0.852273 | 0.35227273 |
| weighted_no_clinvar | splice_altering | fathmm_mkl | 125 | 0.904882 | 0.40488215 |
| weighted_no_clinvar | splice_altering | dbscsnv_ada | 1233 | 0.960278 | 0.46027836 |
| weighted_no_clinvar | splice_altering | dbscsnv_rf | 1233 | 0.970854 | 0.47085365 |

The feature table contains each fitted calibrated score in its `cal_*` column. For all-labelled evaluation, missing score-based predictions are assigned benign (0), while each positive-negative pair involving an unscored AUC value contributes 0.5 (no ranking information). Scored score ties also receive 0.5 as in standard ROC AUC. Scored-only metrics use the covered subset. Class-only probabilities are the group train pathogenic rates, thresholded at 0.5 (ties benign); coverage is the share with at least one usable predictor score.

## ClinVar-dependent predictor exclusion

The no-ClinVar ensemble excludes ClinPred because its paper states ClinVar was used as training data ([ClinPred, PubMed 30220433](https://pubmed.ncbi.nlm.nih.gov/30220433/)). It also excludes AlphaMissense conservatively: the model paper says released scores were calibrated using a ClinVar validation set; this is calibration leakage rather than direct model training ([AlphaMissense, Science](https://www.science.org/doi/10.1126/science.adg7492)). The full ensemble includes both.

## Test-set baselines

Test metrics were evaluated once after all train-only fitting. Confidence intervals are 95% percentile intervals from 1000 deterministic stratified bootstrap resamples (seed 20250308). Coverage is `scored_records / test_labelled_records`; the scored-only view calculates metrics only on covered records, while all-labelled includes every test label and treats missing score-based predictions as benign.

| baseline | model_group | view | test_labelled_records | evaluated_records | scored_records | unscored_records | coverage_pct | accuracy | accuracy_ci95 | mcc | mcc_ci95 | auc | auc_ci95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| class_only | loss_of_function | scored_only | 1633 | 696 | 696 | 937 | 42.6209 | 0.9382 | 0.9382-0.9382 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | loss_of_function | all_labelled | 1633 | 1633 | 696 | 937 | 42.6209 | 0.9706 | 0.9706-0.9706 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | missense | scored_only | 1473 | 1468 | 1468 | 5 | 99.6606 | 0.8910 | 0.8910-0.8910 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | missense | all_labelled | 1473 | 1473 | 1468 | 5 | 99.6606 | 0.8900 | 0.8900-0.8900 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | splice_altering | scored_only | 876 | 825 | 825 | 51 | 94.1781 | 0.9745 | 0.9745-0.9745 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | splice_altering | all_labelled | 876 | 876 | 825 | 51 | 94.1781 | 0.9726 | 0.9726-0.9726 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | total | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9734 | 0.9703-0.9763 | 0.8319 | 0.8108-0.8514 | 0.9686 | 0.9632-0.9732 |
| class_only | total | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.9746 | 0.9719-0.9772 | 0.9092 | 0.8994-0.9187 | 0.9819 | 0.9790-0.9844 |
| cadd_phred | loss_of_function | scored_only | 1633 | 696 | 696 | 937 | 42.6209 | 0.9813 | 0.9713-0.9899 | 0.8407 | 0.7544-0.9142 | 0.9687 | 0.9270-0.9960 |
| cadd_phred | loss_of_function | all_labelled | 1633 | 1633 | 696 | 937 | 42.6209 | 0.4213 | 0.3980-0.4446 | 0.0975 | 0.0617-0.1242 | 0.6730 | 0.6461-0.6966 |
| cadd_phred | missense | scored_only | 1473 | 1468 | 1468 | 5 | 99.6606 | 0.9176 | 0.9040-0.9319 | 0.6498 | 0.6007-0.7046 | 0.9568 | 0.9463-0.9672 |
| cadd_phred | missense | all_labelled | 1473 | 1473 | 1468 | 5 | 99.6606 | 0.9165 | 0.9016-0.9294 | 0.6446 | 0.5909-0.6924 | 0.9501 | 0.9378-0.9621 |
| cadd_phred | splice_altering | scored_only | 876 | 825 | 825 | 51 | 94.1781 | 0.9818 | 0.9733-0.9903 | 0.6757 | 0.5346-0.8141 | 0.9547 | 0.9065-0.9925 |
| cadd_phred | splice_altering | all_labelled | 876 | 876 | 825 | 51 | 94.1781 | 0.9795 | 0.9703-0.9886 | 0.6300 | 0.4752-0.7759 | 0.8754 | 0.8096-0.9340 |
| cadd_phred | total | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9815 | 0.9786-0.9842 | 0.8923 | 0.8761-0.9074 | 0.9872 | 0.9833-0.9909 |
| cadd_phred | total | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.8928 | 0.8883-0.8970 | 0.5753 | 0.5535-0.5951 | 0.7311 | 0.7199-0.7420 |
| weighted_all | loss_of_function | scored_only | 1633 | 696 | 696 | 937 | 42.6209 | 0.9784 | 0.9670-0.9885 | 0.8121 | 0.7159-0.8976 | 0.9778 | 0.9488-0.9962 |
| weighted_all | loss_of_function | all_labelled | 1633 | 1633 | 696 | 937 | 42.6209 | 0.4201 | 0.3980-0.4446 | 0.0830 | 0.0465-0.1208 | 0.6764 | 0.6543-0.6973 |
| weighted_all | missense | scored_only | 1473 | 1468 | 1468 | 5 | 99.6606 | 0.9707 | 0.9619-0.9789 | 0.8552 | 0.8133-0.8938 | 0.9900 | 0.9842-0.9945 |
| weighted_all | missense | all_labelled | 1473 | 1473 | 1468 | 5 | 99.6606 | 0.9695 | 0.9599-0.9783 | 0.8490 | 0.8051-0.8917 | 0.9828 | 0.9711-0.9916 |
| weighted_all | splice_altering | scored_only | 876 | 825 | 825 | 51 | 94.1781 | 0.9903 | 0.9830-0.9964 | 0.7961 | 0.6469-0.9253 | 0.9659 | 0.9071-0.9976 |
| weighted_all | splice_altering | all_labelled | 876 | 876 | 825 | 51 | 94.1781 | 0.9874 | 0.9806-0.9932 | 0.7431 | 0.5819-0.8669 | 0.8847 | 0.8097-0.9463 |
| weighted_all | total | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9904 | 0.9884-0.9924 | 0.9425 | 0.9302-0.9541 | 0.9921 | 0.9888-0.9950 |
| weighted_all | total | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.9007 | 0.8964-0.9048 | 0.6138 | 0.5936-0.6322 | 0.7339 | 0.7227-0.7450 |
| weighted_no_clinvar | loss_of_function | scored_only | 1633 | 696 | 696 | 937 | 42.6209 | 0.9784 | 0.9684-0.9885 | 0.8162 | 0.7273-0.8989 | 0.9714 | 0.9411-0.9952 |
| weighted_no_clinvar | loss_of_function | all_labelled | 1633 | 1633 | 696 | 937 | 42.6209 | 0.4201 | 0.3974-0.4440 | 0.0901 | 0.0524-0.1234 | 0.6740 | 0.6481-0.6937 |
| weighted_no_clinvar | missense | scored_only | 1473 | 1468 | 1468 | 5 | 99.6606 | 0.9564 | 0.9462-0.9653 | 0.7755 | 0.7206-0.8216 | 0.9818 | 0.9746-0.9880 |
| weighted_no_clinvar | missense | all_labelled | 1473 | 1473 | 1468 | 5 | 99.6606 | 0.9552 | 0.9450-0.9654 | 0.7699 | 0.7167-0.8246 | 0.9747 | 0.9625-0.9845 |
| weighted_no_clinvar | splice_altering | scored_only | 876 | 825 | 825 | 51 | 94.1781 | 0.9855 | 0.9770-0.9927 | 0.7347 | 0.6072-0.8608 | 0.9660 | 0.9181-0.9970 |
| weighted_no_clinvar | splice_altering | all_labelled | 876 | 876 | 825 | 51 | 94.1781 | 0.9829 | 0.9749-0.9897 | 0.6852 | 0.5362-0.8198 | 0.8848 | 0.8107-0.9454 |
| weighted_no_clinvar | total | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9877 | 0.9852-0.9898 | 0.9260 | 0.9115-0.9388 | 0.9917 | 0.9883-0.9947 |
| weighted_no_clinvar | total | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.8983 | 0.8940-0.9026 | 0.6024 | 0.5819-0.6221 | 0.7337 | 0.7230-0.7453 |
