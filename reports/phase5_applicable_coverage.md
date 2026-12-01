# Applicable-denominator predictor coverage

Strict-labelled records: 8752. The all-record column counts strict-set records with a numeric feature value. Eligibility is evaluated from the predictor scope in each tool's `tool.yaml`; records absent from the feature table are not counted as eligible. dbscSNV eligibility uses the tool's matched-resource indicator, because its lookup resource defines the splice-site SNV domain.

| Tool | Predictor field | Declared scope | Scored / strict set | Strict-set score share | Eligible records | Scored / eligible | Eligible score share | Scored outside scope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| alphamissense | alphamissense | Missense SNVs | 857 / 8752 | 9.7920% | 960 | 821 / 960 | 85.5208% | 36 |
| cadd | cadd_phred | SNVs and small indels | 6544 / 8752 | 74.7715% | 8703 | 6544 / 8703 | 75.1925% | 0 |
| cadd | cadd_raw | SNVs and small indels | 6544 / 8752 | 74.7715% | 8703 | 6544 / 8703 | 75.1925% | 0 |
| dbnsfp_adapter | dbnsfp_cadd_phred | Coding SNVs | 2229 / 8752 | 25.4685% | 3469 | 2227 / 3469 | 64.1972% | 2 |
| dbnsfp_adapter | dbnsfp_cadd_raw | Coding SNVs | 2229 / 8752 | 25.4685% | 3469 | 2227 / 3469 | 64.1972% | 2 |
| dbnsfp_adapter | dbnsfp_clinpred_score | Missense SNVs | 1132 / 8752 | 12.9342% | 960 | 921 / 960 | 95.9375% | 211 |
| dbnsfp_adapter | dbnsfp_dann_score | Coding SNVs | 2228 / 8752 | 25.4570% | 3469 | 2226 / 3469 | 64.1683% | 2 |
| dbnsfp_adapter | dbnsfp_fathmm_mkl_coding_score | Coding SNVs | 2228 / 8752 | 25.4570% | 3469 | 2226 / 3469 | 64.1683% | 2 |
| dbnsfp_adapter | dbnsfp_polyphen2_hdiv_score | Missense SNVs | 853 / 8752 | 9.7463% | 960 | 797 / 960 | 83.0208% | 56 |
| dbnsfp_adapter | dbnsfp_polyphen2_hvar_score | Missense SNVs | 853 / 8752 | 9.7463% | 960 | 797 / 960 | 83.0208% | 56 |
| dbnsfp_adapter | dbnsfp_revel_score | Missense SNVs | 1007 / 8752 | 11.5059% | 960 | 931 / 960 | 96.9792% | 76 |
| dbnsfp_adapter | dbnsfp_sift_score | Missense SNVs | 976 / 8752 | 11.1517% | 960 | 905 / 960 | 94.2708% | 71 |
| dbscsnv | dbscsnv_ada | SNVs present in the dbscSNV splice-site resource | 415 / 8752 | 4.7418% | 415 | 415 / 415 | 100.0000% | 0 |
| dbscsnv | dbscsnv_rf | SNVs present in the dbscSNV splice-site resource | 415 / 8752 | 4.7418% | 415 | 415 / 415 | 100.0000% | 0 |

A non-zero `Scored outside scope` count is retained as a data-quality signal rather than silently removed from the all-record numerator.
