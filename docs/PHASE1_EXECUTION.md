# Phase 1: Detailed Execution Guide (M1 + M2 automated on chr22)

Follow the steps in order. Do not skip the checks. Each stage must pass its check before the next one starts.

---

## 0. Goal and "done" criteria

**Goal:** run M1 (normalise) and M2 (SnpEff + ANNOVAR) on chr22 through the Snakemake pipeline with no manual per-tool steps, and show that the results match Project-I.

**Phase 1 is done when all of these are true:**

- [ ] `pytest -q tests` passes (7 tests)
- [ ] `snakemake -n` (dry run) shows the right rules with no errors
- [ ] normalise, snpeff and annovar all run through the pipeline on a chr22 slice
- [ ] Every stage's output passes its check (Section 7)
- [ ] Re-running the same command says "Nothing to be done"
- [ ] chr22 results match Project-I (Section 8)
- [ ] The same works on full chr22
- [ ] Results table (Section 11) is filled in for the guide

---

## 1. Before you start: what you need

| Need | How to check | Note |
|---|---|---|
| WSL2 with Ubuntu | `wsl --status` in Windows | Work inside the Linux filesystem (`~/`), not `/mnt/c/...`, it is much faster |
| Conda (Miniconda) | `conda --version` | |
| Your input VCF for chr22 | See Section 3 | Must be **hg38** for Phase 1 |
| Disk space | `df -h ~` | ANNOVAR humandb needs several GB (dbnsfp is large) |
| Internet | | For downloads |
| ANNOVAR registration | https://www.openbioinformatics.org/annovar/annovar_download_form.php | Free for academic use, link arrives by email |

> **Genome build:** Phase 1 assumes hg38. If your VCF is hg19, stop and tell your teammate or me. The liftover module is not built yet, and the ANNOVAR wrapper assumes hg38 file names.

---

## 2. Set up the project (one time)

```bash
# 1) copy genomics-agent.zip into WSL home and unzip
cd ~
unzip genomics-agent.zip
cd genomics-agent

# 2) create the environment
conda env create -f environment.yaml
conda activate genomics-agent

# 3) extra tools the wrappers need
conda install -c bioconda -c conda-forge samtools pandas -y

# 4) verify tools are visible
bcftools --version | head -1
tabix --version | head -1
bgzip --version | head -1
snpEff -version
snakemake --version
```

**Check:** all five commands print a version. If `bgzip` or `tabix` is missing, run `conda install -c bioconda htslib`.

```bash
# 5) run the tests
pytest -q tests
```

**Check:** `7 passed`.

```bash
# 6) dry run on the default config (shows the plan, runs nothing)
snakemake -n --cores 4 --snakefile workflow/Snakefile
```

**Check:** it lists `run_normalise`, `run_annovar`, `run_snpeff`, `run_router`. If it errors with "Registry problem", a `tool.yaml` is wrong.

---

## 3. Prepare the input VCF

Put your chr22 VCF in `data/input/` and run these checks. Replace the file name if yours is different.

```bash
cd ~/genomics-agent
IN=data/input/sample.vcf.gz

# a) is it bgzipped and indexed?
ls -l $IN $IN.tbi
```
If there is no `.tbi`:
```bash
# if the file is plain .vcf, compress first
bgzip -c sample.vcf > data/input/sample.vcf.gz
tabix -p vcf data/input/sample.vcf.gz
```

```bash
# b) contig names: "22" or "chr22"?
bcftools index -s $IN
```
- Output shows `22` : keep `chrom_prefix: ""` in config.
- Output shows `chr22` : set `chrom_prefix: "chr"` in config.

```bash
# c) genome build check using chr22 length
bcftools view -h $IN | grep -i "contig=<ID=\(chr\)\?22"
```
- length **50818468** = hg38 (good)
- length **51304566** = hg19 (stop, see note above)
- No length in header: check the `##reference=` line or ask whoever made the file.

```bash
# d) how many variants, and a peek at them
bcftools view -H $IN | wc -l
bcftools view -H $IN | head -3
```

### Reference FASTA (strongly recommended)
Left-alignment of indels needs the hg38 reference. It must use the same contig names as your VCF.
```bash
samtools faidx /path/to/hg38.fa        # creates hg38.fa.fai
```
Set the path in `config.yaml` (`reference_fasta`). Without it, normalisation still splits multiallelic sites and removes duplicates, but does not left-align indels, which can make the Project-I comparison differ for indels.

---

## 4. Make a small test slice first

Do not start with the full chr22. Cut a small region:

```bash
cd ~/genomics-agent
bcftools view -r 22:16000000-17000000 data/input/sample.vcf.gz -Oz -o data/input/chr22_slice.vcf.gz
tabix -p vcf data/input/chr22_slice.vcf.gz
bcftools view -H data/input/chr22_slice.vcf.gz | wc -l
```
(Use `chr22:` if your contigs have the prefix.)

**Check:** a few hundred to a few thousand variants. If it is 0, move the window to a region that has variants, for example look at positions in `bcftools view -H sample.vcf.gz | head`.

---

## 5. Install and verify the annotation tools

### 5.1 SnpEff genome database
```bash
snpEff databases | grep -i "GRCh38"      # see available names
snpEff download GRCh38.105               # or the version you used in Project-I
```
Use **the same database version as Project-I**, otherwise consequences can differ for reasons that have nothing to do with the pipeline.

Quick manual test (this one is only a sanity check, not part of the workflow):
```bash
snpEff -Xmx4g -noStats GRCh38.105 data/input/chr22_slice.vcf.gz | head -50 | grep -v "^##" | head -5
```
**Check:** the INFO column contains `ANN=`.

### 5.2 ANNOVAR
1. Register and download from the link in Section 1. You get a `annovar.latest.tar.gz`.
2. Install:
```bash
mkdir -p ~/tools && cd ~/tools
tar -xzf ~/annovar.latest.tar.gz        # creates ~/tools/annovar
cd annovar
```
3. Download the databases for the protocols in config:
```bash
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar refGene humandb/
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar dbnsfp42a humandb/
```
(`dbnsfp42a` is large. Use the same protocol names that you used in Project-I, and match them in `config.yaml`.)

4. Test:
```bash
ls humandb | grep hg38
perl table_annovar.pl -h | head -3
```
**Check:** you see `hg38_refGene.txt` and `hg38_dbnsfp42a.txt` (names may vary slightly), and `table_annovar.pl` prints help.

---

## 6. Edit `config.yaml`

```yaml
chromosomes: ["22"]
genome_build: hg38
chrom_prefix: ""                      # "chr" if your contigs are chr22
input_vcf: data/input/chr22_slice.vcf.gz     # slice first, full chr22 later
reference_fasta: /home/<you>/refs/hg38.fa

tools:
  annovar:
    annovar_dir: ~/tools/annovar
    humandb: ~/tools/annovar/humandb
    protocols: "refGene,dbnsfp42a"    # same as Project-I
    operations: "g,f"
  snpeff:
    genome: GRCh38.105                # same as Project-I
    memory: 4g
    command: snpEff

existing: {}
```

If you already did M1/M2 manually and want to reuse those files for now, see Section 9.

---

## 7. Run stage by stage and check each output

Always run from the project folder (`~/genomics-agent`) with the environment active.

### Stage A: normalise (M1)
```bash
snakemake --cores 4 --snakefile workflow/Snakefile data/outputs/normalise/22/normalised.vcf.gz
```

Checks:
```bash
F=data/outputs/normalise/22/normalised.vcf.gz

# 1. file and index exist
ls -l $F $F.tbi

# 2. variant count (compare with the input slice count)
bcftools view -H $F | wc -l

# 3. no multiallelic records left (expect 0)
bcftools view -H -m3 $F | wc -l

# 4. no exact duplicates (expect 0)
bcftools query -f '%CHROM:%POS:%REF:%ALT\n' $F | sort | uniq -d | wc -l

# 5. REF alleles match the reference (expect no errors/warnings)
bcftools norm -c e -f /home/<you>/refs/hg38.fa $F -Ou -o /dev/null
```
**Pass:** count is equal to or slightly higher than the input (multiallelic sites were split), checks 3 and 4 give 0, and check 5 reports no mismatches.

### Stage B: SnpEff
```bash
snakemake --cores 4 --snakefile workflow/Snakefile data/outputs/snpeff/22/snpeff.vcf.gz
```

Checks:
```bash
S=data/outputs/snpeff/22/snpeff.vcf.gz
ls -l $S $S.tbi

# same variant count as normalised
bcftools view -H $S | wc -l

# how many have an ANN field
bcftools view -H $S | grep -c "ANN="

# consequence types seen
bcftools query -f '%INFO/ANN\n' $S | cut -d'|' -f2 | sort | uniq -c | sort -rn | head -15
```
**Pass:** variant count equals the normalised count, most variants have `ANN=`, and the consequence list looks sensible (intron, missense, synonymous and so on).

### Stage C: ANNOVAR
```bash
snakemake --cores 4 --snakefile workflow/Snakefile data/outputs/annovar/22/annovar.hg38_multianno.txt
```

Checks:
```bash
A=data/outputs/annovar/22/annovar.hg38_multianno.txt

# rows = variants + 1 header line
wc -l $A

# columns present
head -1 $A | tr '\t' '\n' | head -30

# refGene function summary
cut -f6 $A | sort | uniq -c | sort -rn | head
```
**Pass:** `wc -l` equals the variant count + 1, and the header has columns such as `Func.refGene`, `Gene.refGene`, `ExonicFunc.refGene` plus the dbNSFP columns.

### Stage D: router (bonus check, already tested on synthetic data)
```bash
snakemake --cores 4 --snakefile workflow/Snakefile data/outputs/router/22/routed.tsv
cut -f7 data/outputs/router/22/routed.tsv | sort | uniq -c | sort -rn
head data/outputs/router/22/rejected.tsv      # should be empty or tiny
```

### Check the record database
```bash
python -m core.cli artifacts
```
**Pass:** one row per stage with the right tool, type, chromosome and path.

### Check resume
```bash
snakemake --cores 4 --snakefile workflow/Snakefile
```
**Pass:** first time it runs whatever is left; the second time it prints `Nothing to be done`.

---

## 8. Regression check against Project-I

Goal: show the automated pipeline gives the same biology as your manual run.

### 8.1 Same variants?
```bash
# keys from the old manual output (adjust the path to your Project-I file)
bcftools query -f '%CHROM:%POS:%REF:%ALT\n' old/annotated.vcf.gz | sort > old_keys.txt
bcftools query -f '%CHROM:%POS:%REF:%ALT\n' data/outputs/snpeff/22/snpeff.vcf.gz | sort > new_keys.txt
comm -3 old_keys.txt new_keys.txt | wc -l
```
Expect 0 or very small. A difference usually comes from different normalisation (indels shift position when left-aligned) or a different region.

### 8.2 Same consequences?
```python
# compare_annovar.py  (run with: python compare_annovar.py)
import pandas as pd

old = pd.read_csv("old/annovar.hg38_multianno.txt", sep="\t", dtype=str)
new = pd.read_csv("data/outputs/annovar/22/annovar.hg38_multianno.txt", sep="\t", dtype=str)

key = ["Chr", "Start", "Ref", "Alt"]
m = old.merge(new, on=key, suffixes=("_old", "_new"))
print("old rows:", len(old), "new rows:", len(new), "matched:", len(m))

for col in ["Func.refGene", "ExonicFunc.refGene", "Gene.refGene"]:
    diff = (m[col + "_old"] != m[col + "_new"]).sum()
    print(f"{col}: {diff} differences out of {len(m)}")
```
**Pass:** the large majority of matched rows are identical. Start with SNVs only if indels differ because of normalisation.

### 8.3 If results differ
Check in this order: (1) same ANNOVAR/SnpEff database versions as Project-I, (2) same reference and normalisation, (3) same region, (4) same protocols. Write the reason down; a documented, explained difference is acceptable.

---

## 9. Shortcut: reuse your manual M1/M2 output

If you already ran normalisation and annotation manually and want to continue to the router and later phases without waiting, add this to `config.yaml`:

```yaml
existing:
  normalise: /home/<you>/work/chr22.normalised.vcf.gz
  snpeff:    /home/<you>/work/chr22.snpeff.vcf.gz
  annovar:   /home/<you>/work/chr22.hg38_multianno.txt
```
Those stages are skipped: the file is linked into `data/outputs/<tool>/22/` and recorded in the database with source `existing`. Later tools use it.

Rules:
- Use absolute paths; `{chrom}` in the path is replaced by the chromosome.
- This does **not** prove the automated tools work. Phase 1 is complete only after Sections 7 and 8 pass with the real wrappers. Use this only to keep other work moving.
- Remove the `existing:` lines before the final Phase 1 run.

---

## 10. Full chr22 run

Once the slice passes everything:

1. In `config.yaml` set `input_vcf: data/input/sample.vcf.gz`
2. Force a clean re-run of the tools:
```bash
rm -rf data/outputs/* data/genomics.db
snakemake --cores 4 --snakefile workflow/Snakefile
```
3. Repeat the checks in Sections 7 and 8.
4. Note the run time (`time snakemake ...`) for your report.

---

## 11. Results to record for the guide

Fill this in and attach the commands you used.

| Item | Value |
|---|---|
| Input VCF / build / contig style | |
| Variants in input (chr22) | |
| Variants after normalise | |
| Multiallelic after normalise | 0 |
| Duplicates after normalise | 0 |
| SnpEff variants with ANN | |
| ANNOVAR rows | |
| Match with Project-I (variants) | |
| Match with Project-I (Func.refGene) | |
| Differences and their cause | |
| Run time (full chr22) | |
| Re-run says "Nothing to be done" | yes / no |

---

## 12. Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| `bcftools: command not found` | Environment not active | `conda activate genomics-agent` |
| normalise fails: "no such file" or "index" error | VCF not indexed | `tabix -p vcf data/input/sample.vcf.gz` |
| normalise output is empty | Contig naming mismatch | Set `chrom_prefix: "chr"` (or `""`) to match `bcftools index -s` |
| `norm` complains about the reference | FASTA contig names differ from VCF, or no `.fai` | Use the matching FASTA, run `samtools faidx` |
| `bgzip: command not found` | htslib missing | `conda install -c bioconda htslib` |
| snpEff: "database not found" | Genome name wrong or not downloaded | `snpEff databases \| grep GRCh38`, then `snpEff download <name>` |
| snpEff: out of memory | `memory: 4g` too small | Increase to `8g` in config |
| annovar: `table_annovar.pl` not found | Wrong `annovar_dir` | Fix the path in config |
| annovar: "cannot open ... humandb" or missing protocol | Database not downloaded | Run the `-downdb` commands in Section 5.2 |
| annovar: output file not found | ANNOVAR named the output differently | Look in `data/outputs/annovar/22/` for the real name and tell the team; the wrapper expects `annovar.hg38_multianno.txt` after the `hg38` build |
| Snakemake: "Directory cannot be locked" | A previous run was interrupted | `snakemake --unlock --snakefile workflow/Snakefile`, then run again |
| Snakemake: incomplete files | Interrupted run | Add `--rerun-incomplete` |
| Change config but nothing re-runs | Outputs already exist | Force a tool: `snakemake -R run_snpeff --cores 4 --snakefile workflow/Snakefile` |
| `ModuleNotFoundError: core` | Not in the project folder | `cd ~/genomics-agent` first |
| Very slow reads/writes | Project on `/mnt/c/...` | Move it to `~/` inside WSL |

If something still fails, copy the **full error text plus the command** and send it. The wrappers are written but not yet run on real tools, so a first-run fix is normal.

---

## 13. Final checklist before moving to Phase 2

- [ ] Tests pass and dry run is clean
- [ ] Slice run passed Stages A, B and C
- [ ] Full chr22 run passed
- [ ] Re-run shows "Nothing to be done"
- [ ] Regression comparison done and differences explained
- [ ] `existing:` lines removed (or clearly marked as a shortcut)
- [ ] Results table in Section 11 filled
- [ ] Project committed to Git with a short note of the tool versions used (`bcftools --version`, `snpEff -version`, ANNOVAR date, database names)

After this, Phase 2 starts: align `config/routing.yaml` with the synopsis router table, then build the class-specific predictor panels (M4).
