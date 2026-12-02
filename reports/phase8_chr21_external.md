# Phase 8: chr21 external validation

The final external-scoring run applied M5 transforms from chr22 TRAIN only and reused the saved M6 artifacts. M6 thresholds, isotonic calibration, and group priors were not refit or changed. Chr21 labels were joined only after the final frozen predictions existed.

A prior intermediate attempt omitted the external-validation override and generated a discarded M5 fit using chr21 labels. That output was overwritten before M6 ran. In this final run the calibrated chr21 feature table has no label or split values; M6 reused the frozen chr22 artifacts and did not read chr21 labels.

## Dataset and processing

- ClinVar records entering preparation: 51937
- Strict-labelled records: 4643
- Broad-labelled records: 21265
- Normalized indels: 3598 (6.9276% of normalized records)
- Records after normalization: 51937
- SnpEff-annotated records: 51915
- ANNOVAR rows: 51915
- Routed records: 51915
- Chr21 is an independent chromosome, not a prospective cohort.

| Pipeline stage | Runtime |
| --- | ---: |
| run_normalise | 1s |
| run_dbscsnv | 2s |
| run_alphamissense | 11s |
| run_snpeff | 116s |
| run_cadd | 116s |
| run_router | 3s |
| run_annovar | 291s |
| run_dbnsfp_adapter | 9s |
| run_m5 | 50s |
| run_gnomad | 2s |
| run_m6 | 8s |
| run_acmg | 15s |
| run_phase8_report | 849s |

## Router-group label counts

| Cohort | Modeling group | Pathogenic | Benign |
| --- | --- | ---: | ---: |
| chr22 test | intronic | 13 | 1553 |
| chr22 test | loss_of_function | 1585 | 48 |
| chr22 test | missense | 162 | 1311 |
| chr22 test | other | 7 | 13 |
| chr22 test | splice_altering | 24 | 852 |
| chr22 test | synonymous | 0 | 4146 |
| chr22 test | utr_ncrna | 11 | 692 |
| chr21 |  | 0 | 21 |
| chr21 | intronic | 15 | 4427 |
| chr21 | loss_of_function | 2851 | 102 |
| chr21 | missense | 574 | 2235 |
| chr21 | other | 27 | 133 |
| chr21 | splice_altering | 92 | 1361 |
| chr21 | synonymous | 0 | 8174 |
| chr21 | utr_ncrna | 11 | 1242 |

## Overall external evaluation

All 95% confidence intervals use 1,000 class-stratified bootstrap resamples. The scored-only view evaluates covered records; all-labelled evaluates every broad-labelled record using the model's frozen probability output. The all-labelled AURC additionally uses the chr22 TRAIN group prior for model-unscored records, as defined in the risk-coverage specification. AURC is trapezoidal area under risk versus coverage; ties in confidence are entered as one block. Risk at coverage 1 was checked against the error rate of the same predictions.

| Model | View | Cohort | Evaluated | Scored | MCC [95% CI] | AUC [95% CI] | AURC [95% CI] | Risk at 100% coverage / error rate |
| --- | --- | --- | ---: | ---: | --- | --- | --- | --- |
| Class-only baseline | scored_only | chr22 test | 9283 | 9283 | 0.8319 [0.8121, 0.8512] | 0.9686 [0.9637, 0.9733] | 0.00465371 [0.00394466, 0.00542943] | 0.02660778 / 0.02660778 |
| Class-only baseline | all_labelled | chr22 test | 10417 | 9283 | 0.9092 [0.8998, 0.9198] | 0.9819 [0.9794, 0.9845] | 0.00483124 [0.00408873, 0.00570634] | 0.02543919 / 0.02543919 |
| M6 (i) with router | scored_only | chr22 test | 2989 | 2989 | 0.9281 [0.9138, 0.9422] | 0.9968 [0.9946, 0.9984] | 0.00182634 [0.00101523, 0.00288713] | 0.03011040 / 0.03011040 |
| M6 (i) with router | all_labelled | chr22 test | 10417 | 2989 | 0.9562 [0.9495, 0.9629] | 0.9966 [0.9954, 0.9977] | 0.00116971 [0.00078925, 0.00159455] | 0.01257560 / 0.01257560 |
| M6 (ii) without router | scored_only | chr22 test | 2989 | 2989 | 0.9317 [0.9185, 0.9453] | 0.9965 [0.9944, 0.9981] | 0.00196745 [0.00109244, 0.00309364] | 0.02843760 / 0.02843760 |
| M6 (ii) without router | all_labelled | chr22 test | 10417 | 2989 | 0.9436 [0.9361, 0.9516] | 0.9933 [0.9915, 0.9952] | 0.00151622 [0.00100627, 0.00206253] | 0.01209561 / 0.01209561 |
| M6 (iii) without ClinVar predictors | scored_only | chr22 test | 2989 | 2989 | 0.9407 [0.9274, 0.9533] | 0.9958 [0.9940, 0.9974] | 0.00192522 [0.00118600, 0.00288253] | 0.02375376 / 0.02375376 |
| M6 (iii) without ClinVar predictors | all_labelled | chr22 test | 10417 | 2989 | 0.9622 [0.9543, 0.9696] | 0.9964 [0.9950, 0.9975] | 0.00122964 [0.00084883, 0.00163877] | 0.01075166 / 0.01075166 |
| Class-only baseline | scored_only | chr21 | 19434 | 19434 | 0.7848 [0.7704, 0.7986] | 0.9689 [0.9663, 0.9714] | 0.00486970 [0.00442687, 0.00533421] | 0.03884944 / 0.03884944 |
| Class-only baseline | all_labelled | chr21 | 21265 | 19434 | 0.8569 [0.8475, 0.8663] | 0.9785 [0.9768, 0.9802] | 0.00507164 [0.00461248, 0.00557035] | 0.03860804 / 0.03860804 |
| M6 (i) with router | scored_only | chr21 | 5701 | 5701 | 0.9331 [0.9236, 0.9428] | 0.9938 [0.9922, 0.9954] | 0.00337438 [0.00241601, 0.00450393] | 0.03157341 / 0.03157341 |
| M6 (i) with router | all_labelled | chr21 | 21265 | 5701 | 0.9536 [0.9482, 0.9589] | 0.9964 [0.9956, 0.9972] | 0.00107075 [0.00084276, 0.00131803] | 0.01297907 / 0.01297907 |
| M6 (ii) without router | scored_only | chr21 | 5701 | 5701 | 0.9358 [0.9252, 0.9446] | 0.9937 [0.9919, 0.9954] | 0.00357404 [0.00257146, 0.00473811] | 0.03017015 / 0.03017015 |
| M6 (ii) without router | all_labelled | chr21 | 21265 | 5701 | 0.9482 [0.9423, 0.9539] | 0.9948 [0.9938, 0.9960] | 0.00121233 [0.00093065, 0.00151364] | 0.01260287 / 0.01260287 |
| M6 (iii) without ClinVar predictors | scored_only | chr21 | 5701 | 5701 | 0.9205 [0.9095, 0.9307] | 0.9901 [0.9876, 0.9923] | 0.00582222 [0.00429530, 0.00757431] | 0.03683564 / 0.03683564 |
| M6 (iii) without ClinVar predictors | all_labelled | chr21 | 21265 | 5701 | 0.9481 [0.9423, 0.9539] | 0.9953 [0.9940, 0.9963] | 0.00167504 [0.00115097, 0.00243654] | 0.01438984 / 0.01438984 |

### Chr21 minus chr22 point-estimate differences

| Model | View | Delta MCC | Delta AUC | Delta AURC |
| --- | --- | ---: | ---: | ---: |
| Class-only baseline | scored_only | -0.0471 | 0.0003 | 0.000216 |
| Class-only baseline | all_labelled | -0.0523 | -0.0034 | 0.000240 |
| M6 (i) with router | scored_only | 0.0050 | -0.0030 | 0.001548 |
| M6 (i) with router | all_labelled | -0.0026 | -0.0002 | -0.000099 |
| M6 (ii) without router | scored_only | 0.0041 | -0.0028 | 0.001607 |
| M6 (ii) without router | all_labelled | 0.0046 | 0.0015 | -0.000304 |
| M6 (iii) without ClinVar predictors | scored_only | -0.0202 | -0.0057 | 0.003897 |
| M6 (iii) without ClinVar predictors | all_labelled | -0.0141 | -0.0011 | 0.000445 |

The measured chromosome differences should be interpreted alongside the label counts, router-group counts, and coverage tables above. No additional causal explanation is assigned.

## Uplift over class-only baseline

| Model | View | Cohort | Delta MCC [95% CI] |
| --- | --- | --- | --- |
| M6 (i) with router | scored_only | chr22 test | 0.1184 [0.0946, 0.1438] |
| M6 (i) with router | all_labelled | chr22 test | 0.0469 [0.0359, 0.0571] |
| M6 (ii) without router | scored_only | chr22 test | 0.1219 [0.0965, 0.1473] |
| M6 (ii) without router | all_labelled | chr22 test | 0.0344 [0.0226, 0.0461] |
| M6 (iii) without ClinVar predictors | scored_only | chr22 test | 0.1310 [0.1090, 0.1534] |
| M6 (iii) without ClinVar predictors | all_labelled | chr22 test | 0.0529 [0.0432, 0.0619] |
| M6 (i) with router | scored_only | chr21 | 0.2042 [0.1858, 0.2240] |
| M6 (i) with router | all_labelled | chr21 | 0.0967 [0.0875, 0.1066] |
| M6 (ii) without router | scored_only | chr21 | 0.2069 [0.1883, 0.2246] |
| M6 (ii) without router | all_labelled | chr21 | 0.0913 [0.0823, 0.1005] |
| M6 (iii) without ClinVar predictors | scored_only | chr21 | 0.1916 [0.1745, 0.2083] |
| M6 (iii) without ClinVar predictors | all_labelled | chr21 | 0.0912 [0.0819, 0.0997] |

## Within-group scored-only evaluation

| Model | Group | Cohort | Pathogenic | Benign | Scored | Status | Accuracy [95% CI] | MCC [95% CI] | AUC [95% CI] |
| --- | --- | --- | ---: | ---: | ---: | --- | --- | --- | --- |
| Class-only baseline | missense | chr22 test | 162 | 1311 | 1468 | scored-only | 0.8910 [0.8910, 0.8910] | 0.0000 [0.0000, 0.0000] | 0.5000 [0.5000, 0.5000] |
| M6 (i) with router | missense | chr22 test | 162 | 1311 | 1468 | scored-only | 0.9550 [0.9441, 0.9653] | 0.8112 [0.7734, 0.8488] | 0.9934 [0.9882, 0.9971] |
| M6 (ii) without router | missense | chr22 test | 162 | 1311 | 1468 | scored-only | 0.9571 [0.9462, 0.9666] | 0.8146 [0.7760, 0.8524] | 0.9925 [0.9879, 0.9963] |
| M6 (iii) without ClinVar predictors | missense | chr22 test | 162 | 1311 | 1468 | scored-only | 0.9659 [0.9578, 0.9741] | 0.8194 [0.7739, 0.8641] | 0.9870 [0.9810, 0.9921] |
| Class-only baseline | loss_of_function | chr22 test | 1585 | 48 | 696 | scored-only | 0.9382 [0.9382, 0.9382] | 0.0000 [0.0000, 0.0000] | 0.5000 [0.5000, 0.5000] |
| M6 (i) with router | loss_of_function | chr22 test | 1585 | 48 | 696 | scored-only | 0.9828 [0.9741, 0.9914] | 0.8436 [0.7571, 0.9234] | 0.9850 [0.9709, 0.9960] |
| M6 (ii) without router | loss_of_function | chr22 test | 1585 | 48 | 696 | scored-only | 0.9828 [0.9741, 0.9914] | 0.8436 [0.7546, 0.9234] | 0.9848 [0.9693, 0.9965] |
| M6 (iii) without ClinVar predictors | loss_of_function | chr22 test | 1585 | 48 | 696 | scored-only | 0.9828 [0.9727, 0.9914] | 0.8457 [0.7571, 0.9235] | 0.9720 [0.9303, 0.9961] |
| Class-only baseline | splice_altering | chr22 test | 24 | 852 | 825 | scored-only | 0.9745 [0.9745, 0.9745] | 0.0000 [0.0000, 0.0000] | 0.5000 [0.5000, 0.5000] |
| M6 (i) with router | splice_altering | chr22 test | 24 | 852 | 825 | scored-only | 0.9855 [0.9770, 0.9927] | 0.7206 [0.5551, 0.8534] | 0.9611 [0.8987, 0.9977] |
| M6 (ii) without router | splice_altering | chr22 test | 24 | 852 | 825 | scored-only | 0.9879 [0.9806, 0.9952] | 0.7557 [0.5942, 0.9023] | 0.9603 [0.8997, 0.9958] |
| M6 (iii) without ClinVar predictors | splice_altering | chr22 test | 24 | 852 | 825 | scored-only | 0.9891 [0.9830, 0.9952] | 0.7586 [0.6080, 0.8975] | 0.9755 [0.9440, 0.9964] |
| Class-only baseline | missense | chr21 | 574 | 2235 | 2789 | scored-only | 0.7974 [0.7974, 0.7974] | 0.0000 [0.0000, 0.0000] | 0.5000 [0.5000, 0.5000] |
| M6 (i) with router | missense | chr21 | 574 | 2235 | 2789 | scored-only | 0.9541 [0.9462, 0.9616] | 0.8688 [0.8479, 0.8894] | 0.9891 [0.9850, 0.9924] |
| M6 (ii) without router | missense | chr21 | 574 | 2235 | 2789 | scored-only | 0.9566 [0.9487, 0.9638] | 0.8733 [0.8514, 0.8939] | 0.9881 [0.9840, 0.9914] |
| M6 (iii) without ClinVar predictors | missense | chr21 | 574 | 2235 | 2789 | scored-only | 0.9480 [0.9398, 0.9552] | 0.8361 [0.8115, 0.8582] | 0.9775 [0.9707, 0.9838] |
| Class-only baseline | loss_of_function | chr21 | 2851 | 102 | 1517 | scored-only | 0.9499 [0.9499, 0.9499] | 0.0000 [0.0000, 0.0000] | 0.5000 [0.5000, 0.5000] |
| M6 (i) with router | loss_of_function | chr21 | 2851 | 102 | 1517 | scored-only | 0.9822 [0.9756, 0.9882] | 0.8096 [0.7336, 0.8765] | 0.9541 [0.9217, 0.9790] |
| M6 (ii) without router | loss_of_function | chr21 | 2851 | 102 | 1517 | scored-only | 0.9822 [0.9750, 0.9881] | 0.8096 [0.7329, 0.8713] | 0.9643 [0.9363, 0.9835] |
| M6 (iii) without ClinVar predictors | loss_of_function | chr21 | 2851 | 102 | 1517 | scored-only | 0.9769 [0.9703, 0.9835] | 0.7531 [0.6765, 0.8238] | 0.9425 [0.9048, 0.9715] |
| Class-only baseline | splice_altering | chr21 | 92 | 1361 | 1395 | scored-only | 0.9398 [0.9398, 0.9398] | 0.0000 [0.0000, 0.0000] | 0.5000 [0.5000, 0.5000] |
| M6 (i) with router | splice_altering | chr21 | 92 | 1361 | 1395 | scored-only | 0.9821 [0.9749, 0.9885] | 0.8425 [0.7823, 0.8987] | 0.9809 [0.9588, 0.9961] |
| M6 (ii) without router | splice_altering | chr21 | 92 | 1361 | 1395 | scored-only | 0.9828 [0.9763, 0.9892] | 0.8480 [0.7922, 0.9028] | 0.9813 [0.9611, 0.9957] |
| M6 (iii) without ClinVar predictors | splice_altering | chr21 | 92 | 1361 | 1395 | scored-only | 0.9785 [0.9713, 0.9850] | 0.7990 [0.7282, 0.8649] | 0.9789 [0.9621, 0.9931] |

## ACMG results

| Cohort | Group | Pathogenic / Likely pathogenic / VUS / Likely benign / Benign / No tier | Non-VUS calls | Non-VUS share [95% CI] | Accuracy [95% CI] | Sensitivity [95% CI] | Specificity [95% CI] |
| --- | --- | --- | ---: | --- | --- | --- | --- |
| chr22 test | overall | 423 / 1135 / 6765 / 2068 / 26 / 0 | 3652 | 0.3506 [0.3426, 0.3592] | 0.9890 [0.9857, 0.9923] | 0.9903 [0.9853, 0.9948] | 0.9881 [0.9832, 0.9924] |
| chr22 test | missense | 0 / 0 / 212 / 1250 / 11 / 0 | 1261 | 0.8561 [0.8439, 0.8669] | 0.9913 [0.9858, 0.9960] | 0.0000 [0.0000, 0.0000] | 1.0000 [1.0000, 1.0000] |
| chr22 test | loss_of_function | 423 / 1135 / 72 / 2 / 1 / 0 | 1561 | 0.9559 [0.9467, 0.9651] | 0.9840 [0.9801, 0.9884] | 1.0000 [1.0000, 1.0000] | 0.1071 [0.0000, 0.2334] |
| chr22 test | splice_altering | 0 / 0 / 74 / 800 / 2 / 0 | 802 | 0.9155 [0.8984, 0.9315] | 0.9950 [0.9901, 0.9988] | 0.0000 [0.0000, 0.0000] | 1.0000 [1.0000, 1.0000] |
| chr21 | overall | 891 / 1942 / 12627 / 4033 / 1751 / 21 | 8617 | 0.4052 [0.3992, 0.4117] | 0.9854 [0.9827, 0.9879] | 0.9795 [0.9743, 0.9845] | 0.9883 [0.9853, 0.9910] |
| chr21 | missense | 0 / 0 / 646 / 1987 / 176 / 0 | 2163 | 0.7700 [0.7611, 0.7789] | 0.9801 [0.9743, 0.9853] | 0.0000 [0.0000, 0.0000] | 1.0000 [1.0000, 1.0000] |
| chr21 | loss_of_function | 891 / 1940 / 103 / 10 / 9 / 0 | 2850 | 0.9651 [0.9580, 0.9712] | 0.9744 [0.9710, 0.9779] | 0.9982 [0.9967, 0.9996] | 0.1707 [0.0897, 0.2471] |
| chr21 | splice_altering | 0 / 0 / 149 / 1261 / 43 / 0 | 1304 | 0.8975 [0.8858, 0.9085] | 0.9923 [0.9878, 0.9962] | 0.0000 [0.0000, 0.0000] | 1.0000 [1.0000, 1.0000] |

### Chr21 ACMG tier counts

| Cohort | Tier | Count | 95% CI |
| --- | --- | ---: | --- |
| chr22 test | Pathogenic | 423 | [387.9750, 457.0000] |
| chr22 test | Likely pathogenic | 1135 | [1098.0000, 1176.0250] |
| chr22 test | VUS | 6765 | [6675.0000, 6848.0250] |
| chr22 test | Likely benign | 2068 | [1991.9500, 2145.0000] |
| chr22 test | Benign | 26 | [16.0000, 37.0000] |
| chr22 test | No tier | 0 | [0.0000, 0.0000] |
| chr21 | Pathogenic | 891 | [841.0000, 943.0000] |
| chr21 | Likely pathogenic | 1942 | [1882.9750, 2002.0000] |
| chr21 | VUS | 12627 | [12492.9250, 12755.0500] |
| chr21 | Likely benign | 4033 | [3922.9750, 4144.0250] |
| chr21 | Benign | 1751 | [1677.0000, 1824.0250] |
| chr21 | No tier | 21 | [12.0000, 30.0250] |

## Four coverage definitions

| Cohort | Scope | Definition | Records | Covered | Coverage % |
| --- | --- | --- | ---: | ---: | ---: |
| chr22 | all records | Any predictor score | 95318 | 90450 | 94.8929 |
| chr22 | all records | M6 (iii) model call | 95318 | 62684 | 65.7630 |
| chr22 | all records | ACMG tier assigned | 95318 | 95272 | 99.9517 |
| chr22 | all records | ACMG non-VUS | 95318 | 54387 | 57.0585 |
| chr22 | test split only | Any predictor score | 10417 | 9283 | 89.1139 |
| chr22 | test split only | M6 (iii) model call | 10417 | 2989 | 28.6935 |
| chr22 | test split only | ACMG tier assigned | 10417 | 10417 | 100.0000 |
| chr22 | test split only | ACMG non-VUS | 10417 | 3652 | 35.0581 |
| chr21 | all records | Any predictor score | 51937 | 49246 | 94.8187 |
| chr21 | all records | M6 (iii) model call | 51937 | 32436 | 62.4526 |
| chr21 | all records | ACMG tier assigned | 51937 | 51915 | 99.9576 |
| chr21 | all records | ACMG non-VUS | 51937 | 29656 | 57.0999 |
| chr21 | broad-labelled | Any predictor score | 21265 | 19434 | 91.3896 |
| chr21 | broad-labelled | M6 (iii) model call | 21265 | 5701 | 26.8093 |
| chr21 | broad-labelled | ACMG tier assigned | 21265 | 21244 | 99.9012 |
| chr21 | broad-labelled | ACMG non-VUS | 21265 | 8617 | 40.5220 |

## Limitations

The models were trained on chr22 only. Chr21 is an independent chromosome, not a prospective cohort. ClinVar-trained predictors retain circularity. Chr21 has 21,265 broad-labelled variants compared with 10,417 in the chr22 test split, so it does not have fewer labelled variants; confidence-interval widths vary by metric and group. M6 (iii) scored-only MCC is lower on chr21 by 0.0202 and AUC by 0.0057. The label counts, router-group composition, and coverage above are the measured context; no additional causal explanation is inferred.
