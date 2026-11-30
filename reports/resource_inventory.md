# Task 6 resource inventory

Inventory checked 2026-11-30. No large resource files were downloaded. ANNOVAR fetched only its database-list metadata; the extracted hg38 list in the configured `humandb` directory is 8,348 bytes.

## ANNOVAR hg38 catalog and configured humandb

The configured paths in `config.yaml` were used:

```text
perl /mnt/d/genome_project/annovar/annovar/annotate_variation.pl \
  -webfrom annovar -downdb avdblist -buildver hg38 \
  /mnt/d/genome_project/annovar/annovar/humandb
```

The command succeeded and fetched `hg38_avdblist.txt.gz` from the [ANNOVAR hg38 database list](http://www.openbioinformatics.org/annovar/download/hg38_avdblist.txt.gz). Catalog sizes below are the byte sizes reported in that list. “Local size” is the measured size in the configured `humandb` directory.

| Resource | URL / catalog entry | Catalog size | Present in configured humandb |
|---|---|---:|---|
| dbscSNV11 | [ANNOVAR hg38 list](http://www.openbioinformatics.org/annovar/download/hg38_avdblist.txt.gz): `hg38_dbscsnv11.txt.gz` | 95,748,552 B; index 3,681,641 B | No |
| REVEL | [ANNOVAR hg38 list](http://www.openbioinformatics.org/annovar/download/hg38_avdblist.txt.gz): `hg38_revel.txt.gz` | 414,427,610 B; index 1,727,024 B | No |
| gnomAD | [ANNOVAR hg38 list](http://www.openbioinformatics.org/annovar/download/hg38_avdblist.txt.gz): latest listed genome `hg38_gnomad41_genome.txt.gz`; exome `hg38_gnomad41_exome.txt.gz` | Genome 15,951,817,477 B; exome 2,897,766,389 B | No versions found locally |
| CADD | No CADD entry in the ANNOVAR hg38 list | — | No |
| Standalone SpliceAI | No SpliceAI entry in the ANNOVAR hg38 list | — | No |
| ClinVar | [ANNOVAR hg38 list](http://www.openbioinformatics.org/annovar/download/hg38_avdblist.txt.gz): latest listed `hg38_clinvar_20260829.txt.gz` | 62,082,698 B; index 1,620,100 B | Yes: `hg38_clinvar_20240917.txt` 641,892,258 B; `.idx` 5,470,831 B |

The local ClinVar database is the 2024-09-17 release, not the latest release in the catalog. The catalog also contains dbscSNV11, REVEL, and multiple gnomAD versions, but none of those files were present locally. The separately named hg19 ClinVar file is not counted as an hg38 database. ANNOVAR's list supplies whole-database entries; it did not identify a chromosome-only download endpoint for these databases.

## CADD GRCh38 / hg38

The [official CADD download page](https://cadd.gs.washington.edu/download) identifies **CADD v1.7** as current and lists the following GRCh38 files. Exact byte sizes below were checked with HTTP `Content-Length` headers; the page gives rounded sizes in parentheses.

| Resource | Exact file and URL | Exact size (official page) | Tabix index and size | chr22-only possible | Router classes covered |
|---|---|---:|---|---|---|
| CADD SNVs | [`whole_genome_SNVs.tsv.gz`](https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz) | 87,473,403,655 B (81G) | [`whole_genome_SNVs.tsv.gz.tbi`](https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz.tbi), 2,761,840 B (2.6M) | Yes; remote tabix query verified | All non-structural router classes for SNVs, when the variant is represented |
| CADD indels | [`gnomad.genomes.r4.0.indel.tsv.gz`](https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/gnomad.genomes.r4.0.indel.tsv.gz) | 1,257,151,321 B (1.2G) | [`gnomad.genomes.r4.0.indel.tsv.gz.tbi`](https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/gnomad.genomes.r4.0.indel.tsv.gz.tbi), 1,899,705 B (1.8M) | Yes; remote tabix query verified | All non-structural router classes for represented indels; this file is the gnomAD v4.0 genomes indel set, not every possible indel |

Both data URLs returned `Accept-Ranges: bytes`. Remote tabix queries succeeded without downloading either full data file. CADD's indexed contig name is `22` (without the `chr` prefix):

```text
tabix https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz 22:15528171-15528171
22  15528171  A   C  0.580143  6.264
22  15528171  A   G  0.611947  6.569
22  15528171  A   T  0.574129  6.206

tabix https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/gnomad.genomes.r4.0.indel.tsv.gz 22:15528150-15528220
22  15528152  AC  A  -0.127512  0.650
```

## AlphaMissense hg38

The official [Google DeepMind AlphaMissense record on Zenodo](https://zenodo.org/records/8208688) provides [`AlphaMissense_hg38.tsv.gz`](https://zenodo.org/api/records/8208688/files/AlphaMissense_hg38.tsv.gz/content), **642,961,469 B**. Its README says the file is bgzip-compressed and sorted by genomic coordinates, and contains predictions for single-nucleotide missense variants.

**chr22-only fetch: No, not from the official files listed.** The record contains no chromosome-specific hg38 file or tabix index; checks for `.tbi` and `.csi` returned 404. It can be filtered to chr22 after obtaining the full file, but that full file was not downloaded. It covers the router's **missense** class, not other consequence classes.

## Router-class applicability summary

- **dbscSNV11:** splice-site SNVs; relevant to `splice_altering`. It is not SpliceAI and is not installed locally.
- **REVEL and AlphaMissense:** missense-specific predictors; relevant to `missense`.
- **gnomAD:** population-frequency annotations for represented variants across consequence classes; it is not a pathogenicity predictor.
- **ClinVar:** existing clinical assertions across consequence classes; it is a label resource, not a predictor.
- **CADD:** score coverage across represented small variants in consequence classes, including coding and non-coding classes; structural variants are outside the listed SNV/indel files.
- **Standalone SpliceAI:** no ANNOVAR catalog entry or local file was found. No SpliceAI-specific coverage is available from the checked installation.
