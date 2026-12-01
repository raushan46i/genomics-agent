# gnomAD v4.1.1 chr22 match coverage

A record is found when its normalized (chrom, pos, ref, alt) allele matches a split allele in either the exomes or genomes VCF. An absent record has no exact allele match in either file. Strict-set counts include strict IDs missing from the feature table, listed under `not in feature table`.

| Scope | Router class | Records | Found in gnomAD | Absent |
| --- | --- | ---: | ---: | ---: |
| all | ALL | 95318 | 71776 | 23542 |
| all | inframe_indel | 775 | 462 | 313 |
| all | intergenic | 319 | 227 | 92 |
| all | intronic | 7853 | 6470 | 1383 |
| all | loss_of_function | 7806 | 2876 | 4930 |
| all | missense | 51543 | 40630 | 10913 |
| all | splice_altering | 7185 | 5043 | 2142 |
| all | structural | 3 | 0 | 3 |
| all | synonymous | 14553 | 11654 | 2899 |
| all | unclassified | 49 | 0 | 49 |
| all | utr_ncrna | 5232 | 4414 | 818 |
| strict | ALL | 8752 | 5898 | 2854 |
| strict | inframe_indel | 54 | 33 | 21 |
| strict | intergenic | 53 | 53 | 0 |
| strict | intronic | 1898 | 1860 | 38 |
| strict | loss_of_function | 3475 | 970 | 2505 |
| strict | missense | 970 | 795 | 175 |
| strict | not in feature table | 1 | 0 | 1 |
| strict | splice_altering | 298 | 263 | 35 |
| strict | structural | 1 | 0 | 1 |
| strict | synonymous | 1019 | 976 | 43 |
| strict | unclassified | 20 | 0 | 20 |
| strict | utr_ncrna | 963 | 948 | 15 |

Source AF for ACMG uses the release `AF_grpmax` value.
