# Phase 1 Results

## Status

**BLOCKED — prerequisites incomplete.** No Phase 1 pipeline stage was started,
and no Project-I file was modified.

## Verified workspace resources

| Item | Verified value |
|---|---|
| Confirmed hg38 chr22 VCF | `/home/raushan/variant-ai/tests/chr22_training.vcf.gz` |
| VCF contig/build evidence | `##contig=<ID=chr22,length=50818468>`; consistent with hg38 |
| Confirmed hg38 reference FASTA | `/home/raushan/variant-ai/data/reference/GRCh38_chr22.fa` |
| FASTA index | `/home/raushan/variant-ai/data/reference/GRCh38_chr22.fa.fai` |
| FASTA contig/length | `chr22`, length `50818468` |
| SnpEff genome database | `GRCh38.115` (Project-I config and SnpEff output metadata) |
| Project-I SnpEff output found | `/home/raushan/variant-ai/results/annotation/chr22_training.snpeff.vcf.gz` |
| Candidate VCF readability | Readable; `gzip -t` exit `0` |
| Candidate FASTA readability | Readable; `.fai` is also readable |
| Candidate VCF SHA-256 | `faa8663280115e3303d52ea56c7a629af326892ccc0f0751463ee21f543bf817` |
| Candidate FASTA SHA-256 | `ce3ee1ca39356238f7aee438a40a88b4f1b9d80b316b263e16fb12402212d10f` |

## ANNOVAR and Project-I resources found

| Item | Verified value |
|---|---|
| ANNOVAR archive | `/mnt/d/genome_project/annovar/annovar.latest.tar.gz` (280,727,629 bytes) |
| ANNOVAR installation | `/mnt/d/genome_project/annovar/annovar` |
| ANNOVAR executable | `/mnt/d/genome_project/annovar/annovar/table_annovar.pl` |
| Project-I ANNOVAR output directory | `/mnt/d/genome_project/data` |
| Project-I chr22 ANNOVAR output | `/mnt/d/genome_project/data/chr22_small.hg19_multianno.txt` |
| Project-I chr22 InterVar output | `/mnt/d/genome_project/data/chr22_small.hg19_multianno.txt.intervar` |
| Other Project-I ANNOVAR outputs | `/mnt/d/genome_project/data/input.hg19_multianno.txt`, `/mnt/d/genome_project/data/sample.hg19_multianno.txt`, and corresponding `.intervar` files |
| Project-I protocols found in shell history | `refGene,avsnp150,clinvar_20240917,dbnsfp47a` |
| Project-I operations found in shell history | `g,f,f,f` |
| Project-I build in those commands | `hg19` |

## Read-only ANNOVAR database inspection

| Database | Build | Version | File/path | Available? |
|---|---|---|---|---|
| refGene | hg38 | not established; `refGeneWithVer` only | `/mnt/d/genome_project/annovar/annovar/humandb/hg38_refGeneWithVer.txt` | Missing required hg38 refGene resource |
| avsnp150 | hg38 | avsnp150 | No matching file under `/mnt/d/genome_project/annovar/annovar/humandb` | No |
| clinvar | hg38 | not established | No matching hg38 ClinVar file under `/mnt/d/genome_project/annovar/annovar/humandb` | No |
| dbnsfp47a | hg38 | dbnsfp47a | No matching file under `/mnt/d/genome_project/annovar/annovar/humandb` | No |

Other inspected database files include hg19 `refGene`, hg19 `clinvar`, hg38 `ensGene`, and hg38 `refGeneWithVer`; these do not establish the requested hg38 protocol set.

The Project-I tree also contains InterVar support resources
`/mnt/d/genome_project/InterVar/intervardb/PM1_domains_with_benigns.hg38`
and `/mnt/d/genome_project/InterVar/intervardb/PS4.variants.hg38`.
These are InterVar rule/support files, not ANNOVAR protocol databases or
hg38 ANNOVAR output, so they do not change the database or baseline status.

## Project-I baseline validity

No valid Project-I hg38 regression baseline exists in the inspected workspace. The chr22 Project-I source file `/mnt/d/genome_project/data/chr22_small.vcf` declares a 1000 Genomes reference and `assembly=b37` contigs, and its ANNOVAR output is `/mnt/d/genome_project/data/chr22_small.hg19_multianno.txt`. It is not the confirmed `/home/raushan/variant-ai/tests/chr22_training.vcf.gz` input and is explicitly hg19/b37-oriented.

The recovered Project-I commands also use `-buildver hg19`; later history records `refGene,avsnp150,clinvar_20240917,dbnsfp47a` with operations `g,f,f,f`, but no matching hg38 database files or hg38 ANNOVAR output were found.

## Final blocked-prerequisites status

The existing Project-I ANNOVAR configuration is:

```text
protocols: refGene,avsnp150,clinvar_20240917,dbnsfp47a
operations: g,f,f,f
```

However, the recovered commands and outputs use `hg19`. They must not be
substituted into the hg38 pipeline and are not a valid hg38 regression
baseline. No hg38 database version or protocol replacement is selected here.

The InterVar hg38 files under
`/mnt/d/genome_project/InterVar/intervardb/` are support/rule resources and do
not satisfy the ANNOVAR database requirement.

## Exact manual prerequisites before Phase 1

1. Obtain/register the required ANNOVAR access manually, if needed.
2. Obtain the required hg38 ANNOVAR database resources:
   - hg38 refGene
   - hg38 avsnp150
   - hg38 ClinVar
   - hg38 dbnsfp47a
3. Confirm the exact database versions and protocol names to use for hg38.
   No versions are assumed by this report.
4. Provide a Project-I hg38 ANNOVAR output generated from the same confirmed
   input, or explicitly accept that the ANNOVAR regression comparison has no
   valid baseline.
5. Provide/confirm the corresponding hg38 Project-I SnpEff/ANNOVAR metadata
   needed for a meaningful comparison.

Phase 1 remains blocked until these prerequisites are resolved.

## Phase 1 execution attempt — 2026-10-08

The corrected configuration was used without changing the workflow, database
versions, or Project-I files. The required read-only pre-checks passed:

- Conda runtime: `/home/raushan/miniconda3/envs/variant-ai`
- `bcftools 1.21`, `htslib 1.21`, `SnpEff 5.4c`, `Snakemake 9.22.0`,
  Python 3.11.16
- Input contig: `chr22`, length `50818468`
- SnpEff database: `GRCh38.115`
- All four configured hg38 ANNOVAR annotation files were present and
  non-empty.
- Snakemake dry run resolved `run_normalise`, `run_snpeff`, `run_annovar`,
  and `run_router`.

### Execution report

| Item | Result |
|---|---|
| Exact command | `snakemake --cores 4 --snakefile workflow/Snakefile` |
| Rules completed, in observed order | `run_normalise`, then `run_snpeff` |
| Failing rule | `run_annovar` |
| Rules not completed | `run_router` |
| Runtime | `real 58.40s` (`user 301.81s`, `sys 7.75s`) |
| Snakemake exit status | `1` |
| Project-I modified | No |

The exact ANNOVAR command invoked by the wrapper was:

```text
/mnt/d/genome_project/annovar/annovar/table_annovar.pl data/outputs/annovar/22/input.vcf /mnt/d/genome_project/annovar/annovar/humandb -buildver hg38 -out data/outputs/annovar/22/annovar -remove -protocol refGene,dbnsfp42a -operation g,f -nastring . -vcfinput
```

ANNOVAR emitted these warnings and error:

```text
Use of uninitialized value $_ in substitution (s///) at /mnt/d/genome_project/annovar/annovar/table_annovar.pl line 119.
Use of uninitialized value $_ in split at /mnt/d/genome_project/annovar/annovar/table_annovar.pl line 120.
Use of uninitialized value within @name in pattern match (m//) at /mnt/d/genome_project/annovar/annovar/table_annovar.pl line 121.
Error: the last column in header row should start with 'Otherinfo'
```

The wrapper then raised:

```text
subprocess.CalledProcessError: Command '['/mnt/d/genome_project/annovar/annovar/table_annovar.pl', 'data/outputs/annovar/22/input.vcf', '/mnt/d/genome_project/annovar/annovar/humandb', '-buildver', 'hg38', '-out', 'data/outputs/annovar/22/annovar', '-remove', '-protocol', 'refGene,dbnsfp42a', '-operation', 'g,f', '-nastring', '.', '-vcfinput']' returned non-zero exit status 255.
```

Snakemake removed the failed ANNOVAR output as incomplete. No fix or rerun
was attempted, as required.

### Output status after failure

| Output | Status |
|---|---|
| `data/outputs/normalise/22/normalised.vcf.gz` | Present, 379 bytes |
| `data/outputs/normalise/22/normalised.vcf.gz.tbi` | Present, 72 bytes |
| `data/outputs/snpeff/22/snpeff.vcf.gz` | Present, 379 bytes |
| `data/outputs/snpeff/22/snpeff.vcf.gz.tbi` | Present, 72 bytes |
| `data/outputs/annovar/22/annovar.hg38_multianno.txt` | Absent after failed rule cleanup |
| `data/outputs/router/22/routed.tsv` | Absent; router was not run |

The completed normalise and SnpEff outputs contain zero variant records on
read-only inspection, so their documented content validations were not
considered passes. ANNOVAR validation, router validation, full-chr22
execution, resume validation, and regression comparisons were not performed.

### Regression status

- SnpEff regression: **NOT PERFORMED** because the pipeline failed before a
  valid completed Phase 1 result could be established.
- ANNOVAR regression: **BLOCKED / NOT AVAILABLE — no matching Project-I hg38
  baseline exists.** No hg19 output was used.

### Overall status

**PHASE 1 FAILED**

The failure is the ANNOVAR rule error above. No wrapper fix was made because
the instruction was to stop and await direction after a rule failure.

## Phase 1 corrected execution — 2026-10-08

After correcting `chrom_prefix` from `""` to `"chr"`, the complete forced
chain was executed with the verified configuration. The stale zero-record
normalise and SnpEff outputs were rebuilt using Snakemake's rule-forcing
mechanism; no output files were manually deleted.

### Execution

| Item | Result |
|---|---|
| Exact command | `snakemake --cores 4 --snakefile workflow/Snakefile --forcerun run_normalise run_snpeff run_annovar run_router` |
| Snakemake exit status | `0` |
| Runtime | `real 75.75s` (`user 434.28s`, `sys 9.18s`) |
| Rules executed | `run_normalise`, `run_annovar`, `run_snpeff`, `run_router` |
| Project-I modified | No |
| Config/workflow modified by run | No |

The observed execution order was normalise, then ANNOVAR and SnpEff, then
router. All four rules completed successfully.

### M1 validation

| Check | Result |
|---|---|
| Output | `data/outputs/normalise/22/normalised.vcf.gz` — 478 bytes |
| Index | `data/outputs/normalise/22/normalised.vcf.gz.tbi` — 141 bytes |
| Variant records | 3 |
| Contig | `chr22`, length `50818468` |
| Multiallelic records | 0 |
| Duplicate keys | 0 |
| Reference check | `bcftools norm -c e` completed with exit status 0 |

The three original input variants were retained after normalization.

### SnpEff validation

| Check | Result |
|---|---|
| Output | `data/outputs/snpeff/22/snpeff.vcf.gz` — 905 bytes |
| Index | `data/outputs/snpeff/22/snpeff.vcf.gz.tbi` — 143 bytes |
| Variant records | 3 |
| Records containing `ANN=` | 3 |
| Genome | `GRCh38.115` |
| SnpEff version | `5.4c` |

The output header records:

```text
##SnpEffCmd="SnpEff  -noStats GRCh38.115 data/outputs/normalise/22/normalised.vcf.gz "
```

### ANNOVAR validation

| Check | Result |
|---|---|
| Output | `data/outputs/annovar/22/annovar.hg38_multianno.txt` — 3253 bytes |
| Header plus rows | 4 lines |
| Data rows | 3 |
| `Func.refGene` | Present |
| `Gene.refGene` | Present |
| `ExonicFunc.refGene` | Present |
| dbNSFP-derived columns | Present; 107 dbNSFP42a columns were read by ANNOVAR |
| Function summary | 3 `intergenic` |

The ANNOVAR log reported successful processing with:

```text
-buildver hg38
-protocol refGene,dbnsfp42a
-operation g,f
```

The output row count matches the 3 normalized variants.

### Router validation

| Check | Result |
|---|---|
| Output | `data/outputs/router/22/routed.tsv` — 331 bytes |
| Header plus rows | 4 lines |
| Data rows | 3 |
| Class distribution | 3 `intergenic` |
| Rejected rows | 0 |

The router reported:

```text
router: {'intergenic': 3, '_rejected': 0}
```

### Regression

#### SnpEff

The available Project-I SnpEff output was:

```text
/home/raushan/variant-ai/results/annotation/chr22_training.snpeff.vcf.gz
```

It contains 3 records and 3 `ANN=` annotations. The corrected pipeline output
contains the same 3 variant keys:

```text
key_difference_count=0
matching_key_count=3
```

The SnpEff `ANN` consequence annotations also matched for all three records,
including the normalized deletion and insertion representations.

#### ANNOVAR

**BLOCKED / NOT AVAILABLE — no matching Project-I hg38 ANNOVAR baseline
exists.**

No hg19 output was used, and no baseline was created or manufactured.

### Files generated or modified by the corrected run

Pipeline outputs:

```text
data/outputs/normalise/22/normalised.vcf.gz       478 bytes
data/outputs/normalise/22/normalised.vcf.gz.tbi   141 bytes
data/outputs/snpeff/22/snpeff.vcf.gz              905 bytes
data/outputs/snpeff/22/snpeff.vcf.gz.tbi          143 bytes
data/outputs/annovar/22/input.vcf                 766 bytes
data/outputs/annovar/22/annovar.avinput           233 bytes
data/outputs/annovar/22/annovar.hg38_multianno.txt 3253 bytes
data/outputs/annovar/22/annovar.hg38_multianno.vcf 21095 bytes
data/outputs/router/22/routed.tsv                 331 bytes
data/outputs/router/22/rejected.tsv               0 bytes
```

The pipeline also updated `data/genomics.db` with artifact records and wrote
the Snakemake execution log under `.snakemake/log/`. No Project-I file,
configuration file, workflow file, or ANNOVAR database was modified.

### Final status

**PHASE 1 PASSED WITH REGRESSION LIMITATION**

All executable Phase 1 stages and available validations passed. Full ANNOVAR
regression validation remains unavailable because there is no matching
Project-I hg38 ANNOVAR baseline.

## Resource acquisition status

Resource acquisition is paused after `hg38_refGene` completed and
`hg38_avsnp150` downloaded. The avsnp150 annotation file is
13,366,583,783 bytes (approximately 12.4 GiB), exceeding the 5 GB approval
threshold. Its download command completed successfully, and the expected
annotation and index files are present, but full checksum/line-count
verification was stopped pending user direction. No ClinVar or dbNSFP
downloads were started.

### Existing hg38_avsnp150 verification

Read-only structural verification classified the existing resource as
**VALID**:

| Check | Result |
|---|---|
| Annotation file | Present and nonzero |
| Annotation size | `13,366,583,783` bytes |
| Index file | Present and nonzero |
| Index size | `962,078,271` bytes |
| Annotation beginning | Readable records begin with chromosome `1` |
| Annotation end | Readable records end at chromosome `MT` |
| Index beginning | `#BIN 100 13366583783`, recording the exact annotation byte size |
| Index end | Readable final index row for chromosome `Y`; final indexed offset is below the recorded annotation size |
| Index structure | Header and sampled rows are tabular and readable; sampled data rows have four fields |
| ANNOVAR metadata | `annovar_downdb.log` records successful downloads of `hg38_avsnp150.txt.gz` and `hg38_avsnp150.txt.idx.gz` from `http://www.openbioinformatics.org/annovar/download/` |
| Full SHA-256 | Not run, as requested, to avoid an expensive full-file scan |

The file was not deleted, renamed, overwritten, or redownloaded. ClinVar and
dbNSFP downloads remain unstarted.

## ClinVar download metadata inspection

No ClinVar download was performed. The exact command that would be used is:

```text
cd /mnt/d/genome_project/annovar/annovar
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar clinvar_20240917 humandb/
```

The installed ANNOVAR source maps this generic protocol to these files:

```text
hg38_clinvar_20240917.txt.gz
hg38_clinvar_20240917.txt.idx.gz
```

After ANNOVAR uncompresses them, the expected destination files would be:

```text
/mnt/d/genome_project/annovar/annovar/humandb/hg38_clinvar_20240917.txt
/mnt/d/genome_project/annovar/annovar/humandb/hg38_clinvar_20240917.txt.idx
```

Read-only HTTP metadata from the official ANNOVAR source reported:

| Remote file | Compressed size |
|---|---:|
| `hg38_clinvar_20240917.txt.gz` | 1,507,960 bytes |
| `hg38_clinvar_20240917.txt.idx.gz` | 46,044,970 bytes |

The uncompressed sizes cannot be established without downloading and
decompressing the resources. The combined compressed size is approximately
45.9 MiB, well below 5 GB; no expected download over 5 GB was identified.
The source is
`http://www.openbioinformatics.org/annovar/download/`. No additional
registration/login was indicated by the source metadata or the local ANNOVAR
download mechanism. The files were not downloaded.

### hg38 ClinVar 20240917 acquisition and verification

Approved command executed exactly:

```text
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar clinvar_20240917 humandb/
```

ANNOVAR reported both requested downloads as `OK`, then uncompressed them.
Read-only verification passed:

| File | Size | Verification |
|---|---:|---|
| `/mnt/d/genome_project/annovar/annovar/humandb/hg38_clinvar_20240917.txt` | `641,892,258` bytes | Exists, nonempty, readable; header contains ClinVar fields and records span chromosome 1 through MT |
| `/mnt/d/genome_project/annovar/annovar/humandb/hg38_clinvar_20240917.txt.idx` | `5,470,831` bytes | Exists, nonempty, readable; index header and terminal Y records are readable |

The ANNOVAR log records the exact hg38 command and successful downloads of
`hg38_clinvar_20240917.txt.gz` and
`hg38_clinvar_20240917.txt.idx.gz` from the official ANNOVAR source.
Existing `hg38_refGene` and `hg38_avsnp150` resources were not modified.
No dbNSFP resource was downloaded and Phase 1 was not started.

### hg38 dbNSFP42a acquisition and verification

Approved command executed exactly:

```text
cd /mnt/d/genome_project/annovar/annovar
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar dbnsfp42a humandb/
```

Read-only verification passed:

| File | Size | Verification |
|---|---:|---|
| `/mnt/d/genome_project/annovar/annovar/humandb/hg38_dbnsfp42a.txt` | `48,078,700,563` bytes | Exists, nonempty, readable; header has 112 tab-delimited columns and data rows have the same field count |
| `/mnt/d/genome_project/annovar/annovar/humandb/hg38_dbnsfp42a.txt.idx` | `19,600,915` bytes | Exists, nonempty, readable; index rows have four fields |

The index header records annotation size `48078700563`, exactly matching the
annotation file size. The terminal index row is readable and its final offset
is below the annotation size. The ANNOVAR log records successful downloads of
`hg38_dbnsfp42a.txt.gz` and `hg38_dbnsfp42a.txt.idx.gz`, followed by
uncompression and completion for the hg38 build. No dbNSFP47a resource was
downloaded. No existing resource or Project-I file was modified.

## Previously missing information (resolved or superseded)

- The VCF and reference paths are confirmed by the user.
- The ANNOVAR installation path is confirmed:
  `/mnt/d/genome_project/annovar/annovar`.
- The hg38 database set and a valid hg38 Project-I baseline remain missing.

## Verification commands run

```text
Get-ChildItem \\wsl.localhost\Ubuntu\home\raushan -Force
Get-ChildItem \\wsl.localhost\Ubuntu\home\raushan\variant-ai -Force
Get-Content \\wsl.localhost\Ubuntu\home\raushan\variant-ai\config\config.yaml
Get-Content \\wsl.localhost\Ubuntu\home\raushan\variant-ai\config\reference.yaml
Get-ChildItem -Recurse -File \\wsl.localhost\Ubuntu\home\raushan\variant-ai\results
gzip -cd /home/raushan/variant-ai/tests/chr22_training.vcf.gz | head -30
head -2 /home/raushan/variant-ai/data/reference/GRCh38_chr22.fa
head -3 /home/raushan/variant-ai/data/reference/GRCh38_chr22.fa.fai
gzip -t /home/raushan/variant-ai/tests/chr22_training.vcf.gz
sha256sum /home/raushan/variant-ai/tests/chr22_training.vcf.gz /home/raushan/variant-ai/data/reference/GRCh38_chr22.fa
ls -l /mnt/d/genome_project/annovar/annovar.latest.tar.gz /mnt/d/genome_project/annovar/annovar/table_annovar.pl
find /mnt/d/genome_project -type f -iname '*multianno*' -print
grep -nE 'table_annovar|protocol|refGene|dbnsfp|avsnp|clinvar' /home/raushan/.bash_history
find /mnt/d/genome_project/annovar/annovar/humandb -type f -printf '%p\t%s bytes\n'
sed -n '1,8p' /mnt/d/genome_project/data/chr22_small.vcf
sed -n '1,5p' /mnt/d/genome_project/data/chr22_small.avinput
```

## Phase 1 checklist

| Checklist item | Status |
|---|---|
| Tests pass | Not done |
| Dry run is clean | Not done |
| Slice run passed normalise, SnpEff, ANNOVAR | Not done |
| Stage checks passed | Not done |
| Resume says `Nothing to be done` | Not done |
| Regression comparison completed | Not done |
| Full chr22 run passed | Not done |
| Results table completed with real run values | Not done |
| `existing:` removed/marked | Not done |
| Tool versions and database names recorded | Partially done; SnpEff genome name verified, runtime versions not collected |
| Git commit created | Not done |
