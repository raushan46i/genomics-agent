# Dataset audit: strict labelled set and full ClinVar chr22

The strict set contains 8752 records with exact `Pathogenic` or `Benign` labels. The full ClinVar chr22 file contains 95319 records. The router class is joined from the feature table by VariationID; records without a feature-table row or router class are shown explicitly.

## CLNVC, review status, CLNSIG, and router class

### CLNVC

| Value | Strict set count (share) | Full file count (share) |
| --- | --- | --- |
| single_nucleotide_variant | 5936 (67.8245%) | 88782 (93.1420%) |
| Deletion | 1619 (18.4986%) | 3458 (3.6278%) |
| Duplication | 723 (8.2610%) | 1483 (1.5558%) |
| Microsatellite | 265 (3.0279%) | 843 (0.8844%) |
| Indel | 79 (0.9027%) | 420 (0.4406%) |
| Insertion | 118 (1.3483%) | 265 (0.2780%) |
| Inversion | 4 (0.0457%) | 36 (0.0378%) |
| Variation | 8 (0.0914%) | 32 (0.0336%) |

### review status

| Value | Strict set count (share) | Full file count (share) |
| --- | --- | --- |
| criteria_provided,_single_submitter | 4988 (56.9927%) | 70233 (73.6821%) |
| criteria_provided,_multiple_submitters,_no_conflicts | 3235 (36.9630%) | 15346 (16.0996%) |
| <missing> | 0 (0.0000%) | 4524 (4.7462%) |
| criteria_provided,_conflicting_classifications | 0 (0.0000%) | 2765 (2.9008%) |
| no_assertion_criteria_provided | 515 (5.8844%) | 2326 (2.4402%) |
| no_classification_provided | 0 (0.0000%) | 69 (0.0724%) |
| reviewed_by_expert_panel | 14 (0.1600%) | 42 (0.0441%) |
| no_classification_for_the_single_variant | 0 (0.0000%) | 11 (0.0115%) |
| no_classifications_from_unflagged_records | 0 (0.0000%) | 3 (0.0031%) |

### CLNSIG

| Value | Strict set count (share) | Full file count (share) |
| --- | --- | --- |
| Uncertain_significance | 0 (0.0000%) | 51421 (53.9462%) |
| Likely_benign | 0 (0.0000%) | 23259 (24.4012%) |
| Benign | 4938 (56.4214%) | 4938 (5.1805%) |
| <missing> | 0 (0.0000%) | 4524 (4.7462%) |
| Pathogenic | 3814 (43.5786%) | 3814 (4.0013%) |
| Conflicting_classifications_of_pathogenicity | 0 (0.0000%) | 2768 (2.9039%) |
| Likely_pathogenic | 0 (0.0000%) | 2016 (2.1150%) |
| Benign/Likely_benign | 0 (0.0000%) | 1315 (1.3796%) |
| Pathogenic/Likely_pathogenic | 0 (0.0000%) | 739 (0.7753%) |
| drug_response | 0 (0.0000%) | 393 (0.4123%) |
| not_provided | 0 (0.0000%) | 69 (0.0724%) |
| risk_factor | 0 (0.0000%) | 14 (0.0147%) |
| no_classification_for_the_single_variant | 0 (0.0000%) | 11 (0.0115%) |
| Affects | 0 (0.0000%) | 9 (0.0094%) |
| Likely_benign|other | 0 (0.0000%) | 8 (0.0084%) |
| Conflicting_classifications_of_pathogenicity|risk_factor | 0 (0.0000%) | 5 (0.0052%) |
| Benign|other | 0 (0.0000%) | 3 (0.0031%) |
| Likely_benign|drug_response|other | 0 (0.0000%) | 3 (0.0031%) |
| no_classifications_from_unflagged_records | 0 (0.0000%) | 3 (0.0031%) |
| other | 0 (0.0000%) | 2 (0.0021%) |
| Benign/Likely_benign|drug_response|other | 0 (0.0000%) | 1 (0.0010%) |
| Benign/Likely_benign|other | 0 (0.0000%) | 1 (0.0010%) |
| Likely_benign|risk_factor | 0 (0.0000%) | 1 (0.0010%) |
| Uncertain_significance|other | 0 (0.0000%) | 1 (0.0010%) |
| association | 0 (0.0000%) | 1 (0.0010%) |

### router class

| Value | Strict set count (share) | Full file count (share) |
| --- | --- | --- |
| missense | 970 (11.0832%) | 51543 (54.0742%) |
| synonymous | 1019 (11.6431%) | 14553 (15.2677%) |
| intronic | 1898 (21.6865%) | 7853 (8.2387%) |
| loss_of_function | 3475 (39.7052%) | 7806 (8.1893%) |
| splice_altering | 298 (3.4049%) | 7185 (7.5378%) |
| utr_ncrna | 963 (11.0032%) | 5232 (5.4889%) |
| inframe_indel | 54 (0.6170%) | 775 (0.8131%) |
| intergenic | 53 (0.6056%) | 319 (0.3347%) |
| blank in feature table | 20 (0.2285%) | 46 (0.0483%) |
| structural | 1 (0.0114%) | 3 (0.0031%) |
| unclassified | 0 (0.0000%) | 3 (0.0031%) |
| not in feature table | 1 (0.0114%) | 1 (0.0010%) |

### ClinVar MC first consequence term

Each record contributes its first comma-separated MC consequence term.

| Term | Strict set count (share) | Full file count (share) |
| --- | --- | --- |
| missense_variant | 988 (11.2888%) | 53726 (56.3644%) |
| intron_variant | 2627 (30.0160%) | 15305 (16.0566%) |
| synonymous_variant | 882 (10.0777%) | 11538 (12.1046%) |
| frameshift_variant | 1988 (22.7148%) | 3110 (3.2627%) |
| non-coding_transcript_variant | 221 (2.5251%) | 3077 (3.2281%) |
| nonsense | 1188 (13.5740%) | 2008 (2.1066%) |
| 3_prime_UTR_variant | 318 (3.6335%) | 1984 (2.0814%) |
| splice_donor_variant | 130 (1.4854%) | 1190 (1.2484%) |
| splice_acceptor_variant | 104 (1.1883%) | 1029 (1.0795%) |
| 5_prime_UTR_variant | 87 (0.9941%) | 857 (0.8991%) |
| <missing> | 130 (1.4854%) | 678 (0.7113%) |
| inframe_deletion | 30 (0.3428%) | 306 (0.3210%) |
| initiator_codon_variant | 31 (0.3542%) | 159 (0.1668%) |
| inframe_insertion | 8 (0.0914%) | 123 (0.1290%) |
| inframe_indel | 2 (0.0229%) | 107 (0.1123%) |
| genic_upstream_transcript_variant | 4 (0.0457%) | 61 (0.0640%) |
| stop_lost | 4 (0.0457%) | 47 (0.0493%) |
| no_sequence_alteration | 10 (0.1143%) | 13 (0.0136%) |
| genic_downstream_transcript_variant | 0 (0.0000%) | 1 (0.0010%) |

### ClinVar MC any consequence term

A record can contribute to multiple terms, so these counts overlap.

| Term | Strict set count (share) | Full file count (share) |
| --- | --- | --- |
| missense_variant | 1006 (11.4945%) | 53895 (56.5417%) |
| intron_variant | 3501 (40.0023%) | 23373 (24.5208%) |
| synonymous_variant | 1079 (12.3286%) | 16117 (16.9085%) |
| non-coding_transcript_variant | 899 (10.2719%) | 12320 (12.9250%) |
| 3_prime_UTR_variant | 431 (4.9246%) | 3580 (3.7558%) |
| frameshift_variant | 2042 (23.3318%) | 3186 (3.3425%) |
| 5_prime_UTR_variant | 340 (3.8848%) | 3157 (3.3120%) |
| nonsense | 1197 (13.6769%) | 2040 (2.1402%) |
| splice_donor_variant | 151 (1.7253%) | 1234 (1.2946%) |
| splice_acceptor_variant | 104 (1.1883%) | 1029 (1.0795%) |
| inframe_deletion | 39 (0.4456%) | 471 (0.4941%) |
| inframe_insertion | 14 (0.1600%) | 211 (0.2214%) |
| initiator_codon_variant | 33 (0.3771%) | 167 (0.1752%) |
| inframe_indel | 6 (0.0686%) | 132 (0.1385%) |
| genic_upstream_transcript_variant | 4 (0.0457%) | 63 (0.0661%) |
| stop_lost | 4 (0.0457%) | 47 (0.0493%) |
| no_sequence_alteration | 13 (0.1485%) | 18 (0.0189%) |
| genic_downstream_transcript_variant | 0 (0.0000%) | 1 (0.0010%) |

## Synopsis claims compared with the strict set

| Synopsis claim | Synopsis value | Router-class measurement | ClinVar MC measurement | Reproduces? |
| --- | --- | --- | --- | --- |
| Intronic | 57.1% | 1898 (21.6865%) | 3501 (40.0023%) with MC `intron_variant` | No |
| Intergenic | 27.3% | 53 (0.6056%) | 0 (0.0000%) with MC intergenic terms | No |
| ncRNA-intronic | 11.9% | 963 (11.0032%) in router `utr_ncrna` | 0 (0.0000%) with both MC non-coding and intronic terms | No |
| Exonic | 2.58% | No single router class represents exonic region status | 0 (0.0000%) with literal MC `exonic_variant` | No direct match; MC does not directly encode an exonic region category |
| Missense | about 99 of 8,755 | 970 (11.0832%) router missense | 1006 (11.4945%) with MC `missense_variant` | No |

The strict count in the source files is 8752, whereas the synopsis missense denominator is 8,755; the observed difference is 3 records. The measurements above do not reproduce the stated proportions. No cause is inferred from this comparison. The MC field has consequence terms rather than a direct exonic-region category, so its literal `exonic_variant` count is reported separately from router coding classes.
