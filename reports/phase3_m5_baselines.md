# M5 calibration and baseline evaluation

## Split and model groups

- Train labelled records: 24306
- Test labelled records: 10417
- Train VariationID range: 51-2793288
- Test VariationID range: 2793317-4796737
- Boundary midpoint: 2,793,302.5 (between train max 2793288 and test min 2793317)
- Train contains the oldest 70% of broad-labelled, scorable IDs; test contains the newest 30%.
- For modelling only, structural, inframe_indel, intergenic, and unclassified are merged into `other`.

| split | model_group | labelled_records | pathogenic | benign |
| --- | --- | --- | --- | --- |
| train | other | 159 | 27 | 132 |
| train | loss_of_function | 3653 | 3517 | 136 |
| train | splice_altering | 1714 | 80 | 1634 |
| train | missense | 2758 | 569 | 2189 |
| train | synonymous | 9016 | 2 | 9014 |
| train | utr_ncrna | 2305 | 11 | 2294 |
| train | intronic | 4701 | 9 | 4692 |
| train | total | 24306 | 4215 | 20091 |
| test | other | 20 | 7 | 13 |
| test | loss_of_function | 1633 | 1585 | 48 |
| test | splice_altering | 876 | 24 | 852 |
| test | missense | 1473 | 162 | 1311 |
| test | synonymous | 4146 | 0 | 4146 |
| test | utr_ncrna | 703 | 11 | 692 |
| test | intronic | 1566 | 13 | 1553 |
| test | total | 10417 | 1802 | 8615 |

## Train-only score harmonisation and calibration

Each score is converted to an empirical midrank on [0, 1] using training-split score values only. SIFT is negated before ranking because lower values indicate greater deleteriousness. An isotonic model is fitted per predictor and model group on broad-labelled training records with that score; groups with fewer than 100 such records are skipped and receive blank calibrated values.

Every numeric CADD field is harmonised and calibrated. The ensemble uses one canonical CADD channel, CADD_phred (standalone CADD, falling back to dbNSFP CADD_phred); the separate CADD raw and dbNSFP CADD raw/phred calibrated columns are not added as duplicate ensemble weights.

Calibration status (`skipped_lt100` means no model was fitted):

| model_group | predictor | labelled_train_scored | status |
| --- | --- | --- | --- |
| other | sift | 0 | skipped_lt100 |
| other | polyphen2_hdiv | 0 | skipped_lt100 |
| other | polyphen2_hvar | 0 | skipped_lt100 |
| other | revel | 0 | skipped_lt100 |
| other | clinpred | 0 | skipped_lt100 |
| other | dbnsfp_cadd_raw | 0 | skipped_lt100 |
| other | dbnsfp_cadd_phred | 0 | skipped_lt100 |
| other | cadd_raw | 132 | fit |
| other | cadd | 132 | fit |
| other | dann | 0 | skipped_lt100 |
| other | fathmm_mkl | 0 | skipped_lt100 |
| other | alphamissense | 0 | skipped_lt100 |
| other | dbscsnv_ada | 0 | skipped_lt100 |
| other | dbscsnv_rf | 0 | skipped_lt100 |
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
| synonymous | sift | 12 | skipped_lt100 |
| synonymous | polyphen2_hdiv | 0 | skipped_lt100 |
| synonymous | polyphen2_hvar | 0 | skipped_lt100 |
| synonymous | revel | 12 | skipped_lt100 |
| synonymous | clinpred | 12 | skipped_lt100 |
| synonymous | dbnsfp_cadd_raw | 13 | skipped_lt100 |
| synonymous | dbnsfp_cadd_phred | 13 | skipped_lt100 |
| synonymous | cadd_raw | 9012 | fit |
| synonymous | cadd | 9012 | fit |
| synonymous | dann | 13 | skipped_lt100 |
| synonymous | fathmm_mkl | 13 | skipped_lt100 |
| synonymous | alphamissense | 0 | skipped_lt100 |
| synonymous | dbscsnv_ada | 7 | skipped_lt100 |
| synonymous | dbscsnv_rf | 7 | skipped_lt100 |
| utr_ncrna | sift | 2 | skipped_lt100 |
| utr_ncrna | polyphen2_hdiv | 2 | skipped_lt100 |
| utr_ncrna | polyphen2_hvar | 2 | skipped_lt100 |
| utr_ncrna | revel | 2 | skipped_lt100 |
| utr_ncrna | clinpred | 2 | skipped_lt100 |
| utr_ncrna | dbnsfp_cadd_raw | 2 | skipped_lt100 |
| utr_ncrna | dbnsfp_cadd_phred | 2 | skipped_lt100 |
| utr_ncrna | cadd_raw | 2257 | fit |
| utr_ncrna | cadd | 2257 | fit |
| utr_ncrna | dann | 2 | skipped_lt100 |
| utr_ncrna | fathmm_mkl | 2 | skipped_lt100 |
| utr_ncrna | alphamissense | 1 | skipped_lt100 |
| utr_ncrna | dbscsnv_ada | 126 | fit |
| utr_ncrna | dbscsnv_rf | 126 | fit |
| intronic | sift | 0 | skipped_lt100 |
| intronic | polyphen2_hdiv | 0 | skipped_lt100 |
| intronic | polyphen2_hvar | 0 | skipped_lt100 |
| intronic | revel | 0 | skipped_lt100 |
| intronic | clinpred | 0 | skipped_lt100 |
| intronic | dbnsfp_cadd_raw | 0 | skipped_lt100 |
| intronic | dbnsfp_cadd_phred | 0 | skipped_lt100 |
| intronic | cadd_raw | 4578 | fit |
| intronic | cadd | 4578 | fit |
| intronic | dann | 0 | skipped_lt100 |
| intronic | fathmm_mkl | 0 | skipped_lt100 |
| intronic | alphamissense | 0 | skipped_lt100 |
| intronic | dbscsnv_ada | 373 | fit |
| intronic | dbscsnv_rf | 373 | fit |

Train-derived ensemble weights use `max(train AUC - 0.5, 0)` per predictor and group. If all available weights are zero, available predictors receive equal weights. CADD and ensemble decision thresholds are selected per model group on training data to maximise MCC; MCC ties select the largest threshold (the more benign decision).

### Train-derived thresholds

| baseline | model_group | threshold |
| --- | --- | --- |
| cadd_phred | intronic | 32 |
| cadd_phred | loss_of_function | 17.22 |
| cadd_phred | missense | 24.5 |
| cadd_phred | other | 17.87 |
| cadd_phred | splice_altering | 20.4 |
| cadd_phred | synonymous | 6.158 |
| cadd_phred | utr_ncrna | 23.6 |
| weighted_all | intronic | 0.644314712805 |
| weighted_all | loss_of_function | 0.705347500934 |
| weighted_all | missense | 0.458724371973 |
| weighted_all | other | 0.3 |
| weighted_all | splice_altering | 0.498222289278 |
| weighted_all | synonymous | 0.000247586036148 |
| weighted_all | utr_ncrna | 0.5 |
| weighted_no_clinvar | intronic | 0.644314712805 |
| weighted_no_clinvar | loss_of_function | 0.8 |
| weighted_no_clinvar | missense | 0.465889575009 |
| weighted_no_clinvar | other | 0.3 |
| weighted_no_clinvar | splice_altering | 0.414589432096 |
| weighted_no_clinvar | synonymous | 0.000247586036148 |
| weighted_no_clinvar | utr_ncrna | 0.5 |

### Train-derived predictor weights

| ensemble | model_group | predictor | labelled_train_scored | train_auc | weight |
| --- | --- | --- | --- | --- | --- |
| weighted_all | other | sift | 0 | NA | 0.00000000 |
| weighted_all | other | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_all | other | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_all | other | revel | 0 | NA | 0.00000000 |
| weighted_all | other | clinpred | 0 | NA | 0.00000000 |
| weighted_all | other | cadd | 132 | 0.920472 | 0.42047244 |
| weighted_all | other | dann | 0 | NA | 0.00000000 |
| weighted_all | other | fathmm_mkl | 0 | NA | 0.00000000 |
| weighted_all | other | alphamissense | 0 | NA | 0.00000000 |
| weighted_all | other | dbscsnv_ada | 0 | NA | 0.00000000 |
| weighted_all | other | dbscsnv_rf | 0 | NA | 0.00000000 |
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
| weighted_all | synonymous | sift | 0 | NA | 0.00000000 |
| weighted_all | synonymous | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_all | synonymous | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_all | synonymous | revel | 0 | NA | 0.00000000 |
| weighted_all | synonymous | clinpred | 0 | NA | 0.00000000 |
| weighted_all | synonymous | cadd | 9012 | 0.775941 | 0.27594052 |
| weighted_all | synonymous | dann | 0 | NA | 0.00000000 |
| weighted_all | synonymous | fathmm_mkl | 0 | NA | 0.00000000 |
| weighted_all | synonymous | alphamissense | 0 | NA | 0.00000000 |
| weighted_all | synonymous | dbscsnv_ada | 0 | NA | 0.00000000 |
| weighted_all | synonymous | dbscsnv_rf | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | sift | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | revel | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | clinpred | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | cadd | 2257 | 0.950145 | 0.45014451 |
| weighted_all | utr_ncrna | dann | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | fathmm_mkl | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | alphamissense | 0 | NA | 0.00000000 |
| weighted_all | utr_ncrna | dbscsnv_ada | 126 | NA | 0.00000000 |
| weighted_all | utr_ncrna | dbscsnv_rf | 126 | NA | 0.00000000 |
| weighted_all | intronic | sift | 0 | NA | 0.00000000 |
| weighted_all | intronic | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_all | intronic | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_all | intronic | revel | 0 | NA | 0.00000000 |
| weighted_all | intronic | clinpred | 0 | NA | 0.00000000 |
| weighted_all | intronic | cadd | 4578 | 0.887722 | 0.38772237 |
| weighted_all | intronic | dann | 0 | NA | 0.00000000 |
| weighted_all | intronic | fathmm_mkl | 0 | NA | 0.00000000 |
| weighted_all | intronic | alphamissense | 0 | NA | 0.00000000 |
| weighted_all | intronic | dbscsnv_ada | 373 | 0.995957 | 0.49595687 |
| weighted_all | intronic | dbscsnv_rf | 373 | 0.997978 | 0.49797844 |
| weighted_no_clinvar | other | sift | 0 | NA | 0.00000000 |
| weighted_no_clinvar | other | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_no_clinvar | other | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_no_clinvar | other | revel | 0 | NA | 0.00000000 |
| weighted_no_clinvar | other | cadd | 132 | 0.920472 | 0.42047244 |
| weighted_no_clinvar | other | dann | 0 | NA | 0.00000000 |
| weighted_no_clinvar | other | fathmm_mkl | 0 | NA | 0.00000000 |
| weighted_no_clinvar | other | dbscsnv_ada | 0 | NA | 0.00000000 |
| weighted_no_clinvar | other | dbscsnv_rf | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | sift | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | revel | 0 | NA | 0.00000000 |
| weighted_no_clinvar | loss_of_function | cadd | 1887 | 0.952132 | 0.45213220 |
| weighted_no_clinvar | loss_of_function | dann | 1631 | 0.837330 | 0.33733020 |
| weighted_no_clinvar | loss_of_function | fathmm_mkl | 1631 | 0.871125 | 0.37112504 |
| weighted_no_clinvar | loss_of_function | dbscsnv_ada | 657 | 0.666667 | 0.16666667 |
| weighted_no_clinvar | loss_of_function | dbscsnv_rf | 657 | 0.704429 | 0.20442908 |
| weighted_no_clinvar | splice_altering | sift | 122 | 0.832143 | 0.33214286 |
| weighted_no_clinvar | splice_altering | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_no_clinvar | splice_altering | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_no_clinvar | splice_altering | revel | 124 | 0.969744 | 0.46974432 |
| weighted_no_clinvar | splice_altering | cadd | 1646 | 0.971339 | 0.47133915 |
| weighted_no_clinvar | splice_altering | dann | 125 | 0.852273 | 0.35227273 |
| weighted_no_clinvar | splice_altering | fathmm_mkl | 125 | 0.904882 | 0.40488215 |
| weighted_no_clinvar | splice_altering | dbscsnv_ada | 1233 | 0.960278 | 0.46027836 |
| weighted_no_clinvar | splice_altering | dbscsnv_rf | 1233 | 0.970854 | 0.47085365 |
| weighted_no_clinvar | missense | sift | 2362 | 0.854085 | 0.35408463 |
| weighted_no_clinvar | missense | polyphen2_hdiv | 2004 | 0.903068 | 0.40306841 |
| weighted_no_clinvar | missense | polyphen2_hvar | 2004 | 0.920419 | 0.42041897 |
| weighted_no_clinvar | missense | revel | 2468 | 0.971217 | 0.47121684 |
| weighted_no_clinvar | missense | cadd | 2742 | 0.938011 | 0.43801115 |
| weighted_no_clinvar | missense | dann | 2484 | 0.853705 | 0.35370499 |
| weighted_no_clinvar | missense | fathmm_mkl | 2484 | 0.873774 | 0.37377399 |
| weighted_no_clinvar | missense | dbscsnv_ada | 0 | NA | 0.00000000 |
| weighted_no_clinvar | missense | dbscsnv_rf | 0 | NA | 0.00000000 |
| weighted_no_clinvar | synonymous | sift | 0 | NA | 0.00000000 |
| weighted_no_clinvar | synonymous | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_no_clinvar | synonymous | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_no_clinvar | synonymous | revel | 0 | NA | 0.00000000 |
| weighted_no_clinvar | synonymous | cadd | 9012 | 0.775941 | 0.27594052 |
| weighted_no_clinvar | synonymous | dann | 0 | NA | 0.00000000 |
| weighted_no_clinvar | synonymous | fathmm_mkl | 0 | NA | 0.00000000 |
| weighted_no_clinvar | synonymous | dbscsnv_ada | 0 | NA | 0.00000000 |
| weighted_no_clinvar | synonymous | dbscsnv_rf | 0 | NA | 0.00000000 |
| weighted_no_clinvar | utr_ncrna | sift | 0 | NA | 0.00000000 |
| weighted_no_clinvar | utr_ncrna | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_no_clinvar | utr_ncrna | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_no_clinvar | utr_ncrna | revel | 0 | NA | 0.00000000 |
| weighted_no_clinvar | utr_ncrna | cadd | 2257 | 0.950145 | 0.45014451 |
| weighted_no_clinvar | utr_ncrna | dann | 0 | NA | 0.00000000 |
| weighted_no_clinvar | utr_ncrna | fathmm_mkl | 0 | NA | 0.00000000 |
| weighted_no_clinvar | utr_ncrna | dbscsnv_ada | 126 | NA | 0.00000000 |
| weighted_no_clinvar | utr_ncrna | dbscsnv_rf | 126 | NA | 0.00000000 |
| weighted_no_clinvar | intronic | sift | 0 | NA | 0.00000000 |
| weighted_no_clinvar | intronic | polyphen2_hdiv | 0 | NA | 0.00000000 |
| weighted_no_clinvar | intronic | polyphen2_hvar | 0 | NA | 0.00000000 |
| weighted_no_clinvar | intronic | revel | 0 | NA | 0.00000000 |
| weighted_no_clinvar | intronic | cadd | 4578 | 0.887722 | 0.38772237 |
| weighted_no_clinvar | intronic | dann | 0 | NA | 0.00000000 |
| weighted_no_clinvar | intronic | fathmm_mkl | 0 | NA | 0.00000000 |
| weighted_no_clinvar | intronic | dbscsnv_ada | 373 | 0.995957 | 0.49595687 |
| weighted_no_clinvar | intronic | dbscsnv_rf | 373 | 0.997978 | 0.49797844 |

The feature table contains each fitted calibrated score in its `cal_*` column. For all-labelled evaluation, missing score-based predictions are assigned benign (0), and their AUC score is placed below observed scores. Scored-only metrics use the covered subset. Class-only predictions use the training majority (ties benign); its coverage is still the share with at least one numeric predictor score.

## ClinVar-dependent predictor exclusion

The no-ClinVar ensemble excludes ClinPred because its paper states ClinVar was used as training data ([ClinPred, PubMed 30220433](https://pubmed.ncbi.nlm.nih.gov/30220433/)). It also excludes AlphaMissense conservatively: the model paper says released scores were calibrated using a ClinVar validation set; this is calibration leakage rather than direct model training ([AlphaMissense, Science](https://www.science.org/doi/10.1126/science.adg7492)). The full ensemble includes both.

## Test-set baselines

Test metrics were evaluated once after all train-only fitting. Confidence intervals are 95% percentile intervals from 1000 deterministic stratified bootstrap resamples (seed 20250308). Coverage is `scored_records / test_labelled_records`; the scored-only view calculates metrics only on covered records, while all-labelled includes every test label and treats missing score-based predictions as benign.

| baseline | model_group | view | test_labelled_records | evaluated_records | scored_records | unscored_records | coverage_pct | accuracy | accuracy_ci95 | mcc | mcc_ci95 | auc | auc_ci95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| class_only | other | scored_only | 20 | 12 | 12 | 8 | 60.0000 | 0.7500 | 0.7500-0.7500 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | other | all_labelled | 20 | 20 | 12 | 8 | 60.0000 | 0.6500 | 0.6500-0.6500 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | loss_of_function | scored_only | 1633 | 696 | 696 | 937 | 42.6209 | 0.9382 | 0.9382-0.9382 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | loss_of_function | all_labelled | 1633 | 1633 | 696 | 937 | 42.6209 | 0.9706 | 0.9706-0.9706 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | splice_altering | scored_only | 876 | 825 | 825 | 51 | 94.1781 | 0.9745 | 0.9745-0.9745 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | splice_altering | all_labelled | 876 | 876 | 825 | 51 | 94.1781 | 0.9726 | 0.9726-0.9726 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | missense | scored_only | 1473 | 1468 | 1468 | 5 | 99.6606 | 0.8910 | 0.8910-0.8910 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | missense | all_labelled | 1473 | 1473 | 1468 | 5 | 99.6606 | 0.8900 | 0.8900-0.8900 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | synonymous | scored_only | 4146 | 4145 | 4145 | 1 | 99.9759 | 1.0000 | 1.0000-1.0000 | 0.0000 | 0.0000-0.0000 | NA | NA |
| class_only | synonymous | all_labelled | 4146 | 4146 | 4145 | 1 | 99.9759 | 1.0000 | 1.0000-1.0000 | 0.0000 | 0.0000-0.0000 | NA | NA |
| class_only | utr_ncrna | scored_only | 703 | 661 | 661 | 42 | 94.0256 | 0.9849 | 0.9849-0.9849 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | utr_ncrna | all_labelled | 703 | 703 | 661 | 42 | 94.0256 | 0.9844 | 0.9844-0.9844 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | intronic | scored_only | 1566 | 1476 | 1476 | 90 | 94.2529 | 0.9932 | 0.9932-0.9932 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | intronic | all_labelled | 1566 | 1566 | 1476 | 90 | 94.2529 | 0.9917 | 0.9917-0.9917 | 0.0000 | 0.0000-0.0000 | 0.5000 | 0.5000-0.5000 |
| class_only | total | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.9734 | 0.9703-0.9763 | 0.8319 | 0.8108-0.8514 | 0.8784 | 0.8637-0.8921 |
| class_only | total | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.9746 | 0.9719-0.9772 | 0.9092 | 0.8994-0.9187 | 0.9370 | 0.9292-0.9440 |
| cadd_phred | other | scored_only | 20 | 12 | 12 | 8 | 60.0000 | 0.5000 | 0.2500-0.7500 | -0.0976 | -0.5774-0.4880 | 0.4815 | 0.1481-0.8148 |
| cadd_phred | other | all_labelled | 20 | 20 | 12 | 8 | 60.0000 | 0.5000 | 0.3000-0.6500 | -0.1816 | -0.5385-0.2568 | 0.3626 | 0.1154-0.6209 |
| cadd_phred | loss_of_function | scored_only | 1633 | 696 | 696 | 937 | 42.6209 | 0.9813 | 0.9713-0.9899 | 0.8407 | 0.7544-0.9142 | 0.9687 | 0.9270-0.9960 |
| cadd_phred | loss_of_function | all_labelled | 1633 | 1633 | 696 | 937 | 42.6209 | 0.4213 | 0.3980-0.4446 | 0.0975 | 0.0617-0.1242 | 0.4310 | 0.3939-0.4664 |
| cadd_phred | splice_altering | scored_only | 876 | 825 | 825 | 51 | 94.1781 | 0.9818 | 0.9733-0.9903 | 0.6757 | 0.5346-0.8141 | 0.9547 | 0.9065-0.9925 |
| cadd_phred | splice_altering | all_labelled | 876 | 876 | 825 | 51 | 94.1781 | 0.9795 | 0.9703-0.9886 | 0.6300 | 0.4752-0.7759 | 0.8411 | 0.7139-0.9536 |
| cadd_phred | missense | scored_only | 1473 | 1468 | 1468 | 5 | 99.6606 | 0.9176 | 0.9040-0.9319 | 0.6498 | 0.6007-0.7046 | 0.9568 | 0.9463-0.9672 |
| cadd_phred | missense | all_labelled | 1473 | 1473 | 1468 | 5 | 99.6606 | 0.9165 | 0.9016-0.9294 | 0.6446 | 0.5909-0.6924 | 0.9451 | 0.9259-0.9622 |
| cadd_phred | synonymous | scored_only | 4146 | 4145 | 4145 | 1 | 99.9759 | 0.5112 | 0.4955-0.5257 | 0.0000 | 0.0000-0.0000 | NA | NA |
| cadd_phred | synonymous | all_labelled | 4146 | 4146 | 4145 | 1 | 99.9759 | 0.5113 | 0.4949-0.5258 | 0.0000 | 0.0000-0.0000 | NA | NA |
| cadd_phred | utr_ncrna | scored_only | 703 | 661 | 661 | 42 | 94.0256 | 0.9849 | 0.9803-0.9879 | 0.2188 | -0.0068-0.5109 | 0.9087 | 0.7839-0.9745 |
| cadd_phred | utr_ncrna | all_labelled | 703 | 703 | 661 | 42 | 94.0256 | 0.9844 | 0.9801-0.9886 | 0.2085 | -0.0083-0.5192 | 0.8337 | 0.6161-0.9670 |
| cadd_phred | intronic | scored_only | 1566 | 1476 | 1476 | 90 | 94.2529 | 0.9932 | 0.9932-0.9932 | 0.0000 | 0.0000-0.0000 | 0.7513 | 0.5825-0.8924 |
| cadd_phred | intronic | all_labelled | 1566 | 1566 | 1476 | 90 | 94.2529 | 0.9917 | 0.9917-0.9917 | 0.0000 | 0.0000-0.0000 | 0.5951 | 0.3714-0.7965 |
| cadd_phred | total | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.7629 | 0.7536-0.7715 | 0.4195 | 0.4057-0.4331 | 0.9896 | 0.9854-0.9934 |
| cadd_phred | total | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.6980 | 0.6897-0.7064 | 0.1622 | 0.1416-0.1814 | 0.4765 | 0.4536-0.4977 |
| weighted_all | other | scored_only | 20 | 12 | 12 | 8 | 60.0000 | 0.5000 | 0.1667-0.7500 | -0.0976 | -0.5774-0.5556 | 0.4259 | 0.0926-0.8148 |
| weighted_all | other | all_labelled | 20 | 20 | 12 | 8 | 60.0000 | 0.5000 | 0.3000-0.7000 | -0.1816 | -0.5385-0.2789 | 0.3462 | 0.1154-0.5989 |
| weighted_all | loss_of_function | scored_only | 1633 | 696 | 696 | 937 | 42.6209 | 0.9784 | 0.9670-0.9885 | 0.8121 | 0.7159-0.8976 | 0.9778 | 0.9488-0.9962 |
| weighted_all | loss_of_function | all_labelled | 1633 | 1633 | 696 | 937 | 42.6209 | 0.4201 | 0.3980-0.4446 | 0.0830 | 0.0465-0.1208 | 0.4344 | 0.4006-0.4692 |
| weighted_all | splice_altering | scored_only | 876 | 825 | 825 | 51 | 94.1781 | 0.9903 | 0.9830-0.9964 | 0.7961 | 0.6469-0.9253 | 0.9659 | 0.9071-0.9976 |
| weighted_all | splice_altering | all_labelled | 876 | 876 | 825 | 51 | 94.1781 | 0.9874 | 0.9806-0.9932 | 0.7431 | 0.5819-0.8669 | 0.8504 | 0.6963-0.9647 |
| weighted_all | missense | scored_only | 1473 | 1468 | 1468 | 5 | 99.6606 | 0.9707 | 0.9619-0.9789 | 0.8552 | 0.8133-0.8938 | 0.9900 | 0.9842-0.9945 |
| weighted_all | missense | all_labelled | 1473 | 1473 | 1468 | 5 | 99.6606 | 0.9695 | 0.9599-0.9783 | 0.8490 | 0.8051-0.8917 | 0.9778 | 0.9561-0.9926 |
| weighted_all | synonymous | scored_only | 4146 | 4145 | 4145 | 1 | 99.9759 | 0.5112 | 0.4953-0.5257 | 0.0000 | 0.0000-0.0000 | NA | NA |
| weighted_all | synonymous | all_labelled | 4146 | 4146 | 4145 | 1 | 99.9759 | 0.5113 | 0.4959-0.5263 | 0.0000 | 0.0000-0.0000 | NA | NA |
| weighted_all | utr_ncrna | scored_only | 703 | 661 | 661 | 42 | 94.0256 | 0.9849 | 0.9803-0.9894 | 0.2188 | -0.0068-0.5448 | 0.9010 | 0.8121-0.9721 |
| weighted_all | utr_ncrna | all_labelled | 703 | 703 | 661 | 42 | 94.0256 | 0.9844 | 0.9801-0.9886 | 0.2085 | -0.0083-0.5192 | 0.8271 | 0.6560-0.9635 |
| weighted_all | intronic | scored_only | 1566 | 1476 | 1476 | 90 | 94.2529 | 0.9932 | 0.9932-0.9932 | 0.0000 | 0.0000-0.0000 | 0.7275 | 0.5686-0.8881 |
| weighted_all | intronic | all_labelled | 1566 | 1566 | 1476 | 90 | 94.2529 | 0.9917 | 0.9917-0.9917 | 0.0000 | 0.0000-0.0000 | 0.5778 | 0.3880-0.7653 |
| weighted_all | total | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.7718 | 0.7628-0.7801 | 0.4370 | 0.4245-0.4500 | 0.9925 | 0.9885-0.9961 |
| weighted_all | total | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.7060 | 0.6973-0.7143 | 0.1765 | 0.1560-0.1968 | 0.4778 | 0.4553-0.5005 |
| weighted_no_clinvar | other | scored_only | 20 | 12 | 12 | 8 | 60.0000 | 0.5000 | 0.2500-0.7500 | -0.0976 | -0.5774-0.5556 | 0.4259 | 0.0741-0.8148 |
| weighted_no_clinvar | other | all_labelled | 20 | 20 | 12 | 8 | 60.0000 | 0.5000 | 0.3000-0.7000 | -0.1816 | -0.5241-0.2789 | 0.3462 | 0.1264-0.6264 |
| weighted_no_clinvar | loss_of_function | scored_only | 1633 | 696 | 696 | 937 | 42.6209 | 0.9784 | 0.9684-0.9885 | 0.8162 | 0.7273-0.8989 | 0.9714 | 0.9411-0.9952 |
| weighted_no_clinvar | loss_of_function | all_labelled | 1633 | 1633 | 696 | 937 | 42.6209 | 0.4201 | 0.3974-0.4440 | 0.0901 | 0.0524-0.1234 | 0.4321 | 0.3987-0.4692 |
| weighted_no_clinvar | splice_altering | scored_only | 876 | 825 | 825 | 51 | 94.1781 | 0.9855 | 0.9770-0.9927 | 0.7347 | 0.6072-0.8608 | 0.9660 | 0.9181-0.9970 |
| weighted_no_clinvar | splice_altering | all_labelled | 876 | 876 | 825 | 51 | 94.1781 | 0.9829 | 0.9749-0.9897 | 0.6852 | 0.5362-0.8198 | 0.8504 | 0.7110-0.9632 |
| weighted_no_clinvar | missense | scored_only | 1473 | 1468 | 1468 | 5 | 99.6606 | 0.9564 | 0.9462-0.9653 | 0.7755 | 0.7206-0.8216 | 0.9818 | 0.9746-0.9880 |
| weighted_no_clinvar | missense | all_labelled | 1473 | 1473 | 1468 | 5 | 99.6606 | 0.9552 | 0.9450-0.9654 | 0.7699 | 0.7167-0.8246 | 0.9697 | 0.9494-0.9854 |
| weighted_no_clinvar | synonymous | scored_only | 4146 | 4145 | 4145 | 1 | 99.9759 | 0.5112 | 0.4953-0.5267 | 0.0000 | 0.0000-0.0000 | NA | NA |
| weighted_no_clinvar | synonymous | all_labelled | 4146 | 4146 | 4145 | 1 | 99.9759 | 0.5113 | 0.4959-0.5273 | 0.0000 | 0.0000-0.0000 | NA | NA |
| weighted_no_clinvar | utr_ncrna | scored_only | 703 | 661 | 661 | 42 | 94.0256 | 0.9849 | 0.9803-0.9894 | 0.2188 | -0.0084-0.5448 | 0.9010 | 0.8082-0.9699 |
| weighted_no_clinvar | utr_ncrna | all_labelled | 703 | 703 | 661 | 42 | 94.0256 | 0.9844 | 0.9801-0.9886 | 0.2085 | -0.0083-0.5192 | 0.8271 | 0.6406-0.9595 |
| weighted_no_clinvar | intronic | scored_only | 1566 | 1476 | 1476 | 90 | 94.2529 | 0.9932 | 0.9932-0.9932 | 0.0000 | 0.0000-0.0000 | 0.7275 | 0.5645-0.8863 |
| weighted_no_clinvar | intronic | all_labelled | 1566 | 1566 | 1476 | 90 | 94.2529 | 0.9917 | 0.9917-0.9917 | 0.0000 | 0.0000-0.0000 | 0.5778 | 0.3632-0.7697 |
| weighted_no_clinvar | total | scored_only | 10417 | 9283 | 9283 | 1134 | 89.1139 | 0.7691 | 0.7606-0.7774 | 0.4244 | 0.4096-0.4369 | 0.9921 | 0.9879-0.9955 |
| weighted_no_clinvar | total | all_labelled | 10417 | 10417 | 9283 | 1134 | 89.1139 | 0.7036 | 0.6957-0.7119 | 0.1679 | 0.1481-0.1890 | 0.4777 | 0.4561-0.5000 |
