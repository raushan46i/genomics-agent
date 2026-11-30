# Phase 2 M4 closing

## Router check for long alleles

The check uses the normalized VCF and counts a record when `len(REF) > 50` or
`len(ALT) > 50`. All 162 such records have a router class.

| Router class | Long-allele records |
|---|---:|
| structural | 3 |
| loss_of_function | 86 |
| splice_altering | 4 |
| missense | 0 |
| inframe_indel | 31 |
| synonymous | 1 |
| utr_ncrna | 4 |
| intronic | 29 |
| intergenic | 1 |
| unclassified | 3 |
| **Total** | **162** |

Five examples from the normalized VCF:

| VariationID | Router class | Position | REF length | ALT length | CLNVC |
|---|---|---:|---:|---:|---|
| 4732849 | loss_of_function | 17181132 | 378 | 1 | Deletion |
| 973523 | loss_of_function | 17206928 | 2904 | 1 | Deletion |
| 4733453 | loss_of_function | 17209249 | 194 | 1 | Deletion |
| 627512 | structural | 19721911 | 2880 | 1 | Deletion |
| 1703860 | loss_of_function | 19724304 | 51 | 1 | Deletion |

The structural class is not empty: it contains 3 records, all 3 of which have a
REF or ALT longer than 50 bases. The router does not classify on allele length.
It checks for the `SVTYPE` INFO key first; for symbolic ALT values beginning
with `<`, it derives `SVTYPE` from the ALT token. It also matches the configured
structural consequence terms from SnpEff ANN, including `structural_variant`
and `transcript_ablation`.

## Union score coverage

The coverage counts a record if at least one selected numeric dbNSFP score,
CADD score, AlphaMissense score, or dbscSNV ADA/RF score is present. Categorical
dbNSFP predictions do not count as numeric scores. No-ALT records are excluded
from the scorable denominators. The class-level counts, within-class coverage
percentages, share of each labelled set, and no-score counts are in
[phase2_union_coverage.tsv](./phase2_union_coverage.tsv).

| Set | With at least one score | No score |
|---|---:|---:|
| All scorable | 90,450 / 95,272 (94.9387%) | 4,822 |
| Strict | 6,544 / 8,731 (74.9513%) | 2,187 |
| Broad | 31,537 / 34,723 (90.8245%) | 3,186 |

## AlphaMissense transcript rule

For each VariationID, the tool now selects the transcript row with the highest
numeric `am_pathogenicity`. If scores tie, it selects the alphabetically first
transcript ID, then protein variant and AlphaMissense class, to keep the result
deterministic. Rows without a numeric score are ignored when any numeric score
exists.

There are 257 VariationIDs with multiple transcript rows. Of those, 32 have
different numeric scores across transcripts, and the selected maximum is
higher than the first source-row score for 27 IDs. The output now contains one
row per input VariationID.

## Feature table and split

[features.tsv](../data/outputs/features/22/features.tsv) contains 95,318 rows
with 95,318 unique VariationIDs. It retains the 46 no-ALT input records with
an empty router class and missing-score flags set. Scores and labels are joined
by VariationID, not genomic position. The table contains eight selected
numeric dbNSFP fields (`SIFT_score`, `Polyphen2_HDIV_score`,
`Polyphen2_HVAR_score`, `REVEL_score`, dbNSFP `CADD_raw`, dbNSFP `CADD_phred`,
`DANN_score`, and `fathmm-MKL_coding_score`), standalone CADD raw/phred,
AlphaMissense pathogenicity, and dbscSNV ADA/RF scores. It has 12 missing-score
flags: one each for the eight dbNSFP fields, CADD, AlphaMissense, and the two
dbscSNV scores. It also contains `label_strict`, `label_broad`,
`clinvar_review`, and `split`; it does not include ClinVar CLNSIG.

The label file has one VariationID absent from the normalized VCF. Among the
normalized records, 23 broad-labelled no-ALT records are marked
`not_scorable` and excluded from the split. The broad labelled scorable set has
34,723 records: the oldest 70% by numeric VariationID (floor of 70%) are train,
and the newest 30% are test. Unlabelled records have an empty split value.

Pathogenic and benign counts use `label_broad` (1 = pathogenic, 0 = benign).

| Router class | Train pathogenic | Train benign | Train total | Test pathogenic | Test benign | Test total |
|---|---:|---:|---:|---:|---:|---:|
| structural | 2 | 0 | 2 | 0 | 0 | 0 |
| loss_of_function | 3,517 | 136 | 3,653 | 1,585 | 48 | 1,633 |
| splice_altering | 80 | 1,634 | 1,714 | 24 | 852 | 876 |
| missense | 569 | 2,189 | 2,758 | 162 | 1,311 | 1,473 |
| inframe_indel | 25 | 62 | 87 | 7 | 12 | 19 |
| synonymous | 2 | 9,014 | 9,016 | 0 | 4,146 | 4,146 |
| utr_ncrna | 11 | 2,294 | 2,305 | 11 | 692 | 703 |
| intronic | 9 | 4,692 | 4,701 | 13 | 1,553 | 1,566 |
| intergenic | 0 | 70 | 70 | 0 | 1 | 1 |
| unclassified | 0 | 0 | 0 | 0 | 0 | 0 |
| **Total** | **4,215** | **20,091** | **24,306** | **1,802** | **8,615** | **10,417** |

Pathogenic share is 17.3414% in train and 17.2986% in test. Classes below 50
labelled records: train structural (2) and unclassified (0); test structural
(0), inframe_indel (19), intergenic (1), and unclassified (0).
