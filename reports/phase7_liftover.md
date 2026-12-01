# Phase 7: GRCh37/hg19 to GRCh38 liftover

CrossMap package version: 0.7.4; executable reports `CrossMap 0.7.3`.

## Inputs and contig naming

| Item | Value |
|---|---|
| Input VCF | `/mnt/c/Users/Raushan/Downloads/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.N100.vcf` |
| Input size (bytes) | 439104364 |
| Input build | hg19 |
| Input samples | 90 |
| Input records | 1103547 |
| PR flag records | 1103547 / 1103547 |
| Chain URL | `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz` |
| Chain size (bytes) | 227698 |
| Chain SHA-256 | `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d` |
| GRCh38 reference | `/home/raushan/variant-ai/data/reference/GRCh38_chr22.fa` |
| Input contigs | `{'22': 1103547}` |
| Output contigs | `{'chr22': 1051370}` |
| Records whose contig name changed | 1051370 |

CrossMap was run with `--chromid l`, converting short contig names such as `22` to the target reference style `chr22`. The GRCh38 FASTA was supplied to CrossMap; its REF output was checked again against that FASTA.

## Liftover counts

| Metric | Records |
|---|---:|
| Symbolic structural records dropped before lifting | 775 |
| Lifted records | 1051370 |
| Unmapped records | 51402 |
| REF changed/corrected or strand-flipped by CrossMap | 10885 |
| Lifted records still mismatching the GRCh38 reference | 0 |

### CrossMap unmapped reasons

| Reason | Records |
|---|---:|
| `Fail(KeyError)` | 940 |
| `Fail(REF==ALT)` | 49652 |
| `Fail(Unmap)` | 810 |

## ClinVar build-position check

Records were matched by the 1000G VCF ID rsID and ClinVar `INFO/RS`; only rsID, position, REF, and ALT were compared. No clinical classification fields were read.

| Check | Records |
|---|---:|
| Before lift: source records sharing an rsID with ClinVar | 11264 |
| Before lift: those records sharing position | 0 |
| Distinct shared rsIDs before lift | 11269 |
| After lift: mapped records sharing an rsID | 10618 |
| After lift: records sharing position | 10618 |
| After lift: records sharing position, REF, and ALT | 10208 |
| After lift: swapped-allele records at shared positions | 9 |
| After lift: different-allele records at shared positions | 401 |

## Limits

The input contains 90 samples, not 100. Its `PR` flag marks the reference allele as provisional, so REF correction/check counts are relative to the GRCh38 reference and do not certify the source REF as definitive. The file contains variant sites and sample genotypes but no clinical labels, so no evaluation is possible. No annotation, scoring, or ACMG analysis was run.
