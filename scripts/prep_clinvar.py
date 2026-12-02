#!/usr/bin/env python3
"""
prep_clinvar.py  -  make a raw ClinVar chr22 dump usable by bcftools/SnpEff/ANNOVAR.

Problems it fixes (found in the uploaded clinvar_chr22.vcf):
  1. file is UTF-16 (BOM) with CRLF line endings  -> converted to UTF-8 / LF
  2. file has NO header lines at all              -> a valid VCF 4.2 header is added
  3. needs sorting + bgzip + tabix index          -> done here

Also writes a small labels table (for M9 evaluation / M6 training), so the VCF
itself stays a plain ClinVar VCF.

Usage (from project root, inside WSL2):
  python scripts/prep_clinvar.py \
      --input  data/raw/clinvar_chr22.vcf \
      --out-vcf data/input/sample.vcf.gz \
      --labels  data/input/clinvar_labels.tsv

Needs: Python 3.8+, and either bgzip+tabix (conda install -c bioconda htslib)
       or pysam (pip install pysam) as fallback.
"""
import argparse
import codecs
import datetime
import gzip
import os
import shutil
import subprocess
import sys
from collections import Counter

# GRCh38 contig lengths (no 'chr' prefix, same style as the ClinVar file)
GRCH38_LEN = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555,
    "5": 181538259, "6": 170805979, "7": 159345973, "8": 145138636,
    "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309,
    "13": 114364328, "14": 107043718, "15": 101991189, "16": 90338345,
    "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415, "MT": 16569,
}
CHROM_ORDER = {c: i for i, c in enumerate(GRCH38_LEN)}

# Known ClinVar INFO fields: (Number, Type, Description)
INFO_DEFS = {
    "AF_ESP": ("1", "Float", "Allele frequency from GO-ESP"),
    "AF_EXAC": ("1", "Float", "Allele frequency from ExAC"),
    "AF_TGP": ("1", "Float", "Allele frequency from TGP"),
    "ALLELEID": ("1", "Integer", "ClinVar Allele ID"),
    "CLNDISDB": (".", "String", "Tag-value pairs of disease database name and identifier"),
    "CLNDISDBINCL": (".", "String", "Included variant: disease database name and identifier"),
    "CLNDN": (".", "String", "ClinVar preferred disease name(s)"),
    "CLNDNINCL": (".", "String", "Included variant: ClinVar preferred disease name"),
    "CLNHGVS": ("1", "String", "Top-level (primary assembly, alt, or patch) HGVS expression"),
    "CLNREVSTAT": (".", "String", "ClinVar review status for the Variation ID"),
    "CLNSIG": (".", "String", "Aggregate germline classification for this single variant"),
    "CLNSIGCONF": (".", "String", "Conflicting germline classifications with counts"),
    "CLNSIGINCL": (".", "String", "Germline classification for a haplotype/genotype that includes this variant"),
    "CLNSIGSCV": (".", "String", "SCV accession(s) for the germline classification"),
    "CLNVC": ("1", "String", "Variant type"),
    "CLNVCSO": ("1", "String", "Sequence Ontology id for variant type"),
    "CLNVI": (".", "String", "Identifiers of the variant in other databases"),
    "GENEINFO": ("1", "String", "Gene(s) for the variant (symbol:id, pipe separated)"),
    "MC": (".", "String", "Comma separated list of molecular consequence (SO id|term)"),
    "ONC": (".", "String", "Aggregate oncogenicity classification"),
    "ONCDISDB": (".", "String", "Oncogenicity: disease database name and identifier"),
    "ONCDN": (".", "String", "Oncogenicity: disease name(s)"),
    "ONCREVSTAT": (".", "String", "Oncogenicity review status"),
    "ONCSCV": (".", "String", "Oncogenicity SCV accession(s)"),
    "ORIGIN": (".", "String", "Allele origin"),
    "RS": (".", "String", "dbSNP ID (rs number)"),
    "SCI": (".", "String", "Somatic clinical impact classification"),
    "SCIDISDB": (".", "String", "Somatic clinical impact: disease database name and identifier"),
    "SCIDN": (".", "String", "Somatic clinical impact: disease name(s)"),
    "SCIREVSTAT": (".", "String", "Somatic clinical impact review status"),
    "SCISCV": (".", "String", "Somatic clinical impact SCV accession(s)"),
}

PATHOGENIC = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BENIGN = {"Benign", "Likely_benign", "Benign/Likely_benign"}
GOOD_REVIEW_PREFIX = "criteria_provided"  # >= 1 star (also reviewed_by_expert_panel etc.)


def open_text(path):
    """Open a text file, auto-detecting UTF-16/UTF-8 by BOM. Handles .gz too."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as fh:
        head = fh.read(4)
    if head.startswith(codecs.BOM_UTF16_LE) or head.startswith(codecs.BOM_UTF16_BE):
        enc = "utf-16"
    elif head.startswith(codecs.BOM_UTF8):
        enc = "utf-8-sig"
    else:
        enc = "utf-8"
    print(f"[prep] detected encoding: {enc}")
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding=enc, newline=None)
    return open(path, "r", encoding=enc, newline=None)  # newline=None -> CRLF -> LF


def parse_info(s):
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
        elif kv:
            d[kv] = True
    return d


def detect_build(records):
    """CLNHGVS looks like NC_000022.11:g.123A>T  (.11 = GRCh38, .10 = GRCh37)."""
    votes = Counter()
    for _, _, _, _, _, _, _, info in records[:2000]:
        h = info.get("CLNHGVS", "")
        if h.startswith("NC_0000") and ":" in h:
            ver = h.split(":")[0].split(".")[-1]
            votes[ver] += 1
    if not votes:
        return "unknown"
    ver = votes.most_common(1)[0][0]
    # chr22 -> NC_000022.11 (GRCh38) / NC_000022.10 (GRCh37); same version numbers for most chroms
    return {"11": "GRCh38", "10": "GRCh37"}.get(ver, "unknown")


def compress_and_index(plain_vcf, out_gz):
    if shutil.which("bgzip") and shutil.which("tabix"):
        with open(out_gz, "wb") as out:
            subprocess.run(["bgzip", "-c", plain_vcf], stdout=out, check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", out_gz], check=True)
        return "bgzip/tabix"
    try:
        import pysam  # fallback
    except ImportError:
        sys.exit("ERROR: neither bgzip/tabix nor pysam found.\n"
                 "  conda install -c bioconda htslib    OR    pip install pysam")
    pysam.tabix_compress(plain_vcf, out_gz, force=True)
    pysam.tabix_index(out_gz, preset="vcf", force=True)
    return "pysam"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True)
    ap.add_argument("--chromosome", choices=list(GRCH38_LEN))
    ap.add_argument("--out-vcf", required=True, help="e.g. data/input/sample.vcf.gz")
    ap.add_argument("--labels", help="optional labels TSV, e.g. data/input/clinvar_labels.tsv")
    ap.add_argument("--build", choices=["GRCh38", "GRCh37", "auto"], default="auto")
    ap.add_argument("--chrom-prefix", default="", choices=["", "chr"],
                    help="contig naming in OUTPUT: '' -> 22, 'chr' -> chr22")
    a = ap.parse_args()

    if not a.out_vcf.endswith(".vcf.gz"):
        sys.exit("ERROR: --out-vcf must end with .vcf.gz")
    os.makedirs(os.path.dirname(os.path.abspath(a.out_vcf)), exist_ok=True)

    # ---- 1. read + clean -------------------------------------------------
    records, bad, skipped_hdr = [], 0, 0
    with open_text(a.input) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                skipped_hdr += 1
                continue
            p = line.split("\t")
            if len(p) < 8 or not p[1].isdigit():
                bad += 1
                continue
            chrom = p[0][3:] if p[0].startswith("chr") else p[0]
            if a.chromosome and chrom != a.chromosome:
                continue
            records.append((p[0], int(p[1]), p[2], p[3], p[4], p[5], p[6], parse_info(p[7]), p[7]))
    # normalise tuple shape: keep raw INFO string for writing
    recs = [(r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8]) for r in records]
    print(f"[prep] records read: {len(recs):,}  malformed skipped: {bad}  old header lines dropped: {skipped_hdr}")

    # chromosome prefix: strip 'chr' so contigs are 1..22,X,Y,MT
    fixed = []
    for c, pos, vid, ref, alt, q, f, info, raw in recs:
        if c.startswith("chr"):
            c = c[3:]
        if c == "M":
            c = "MT"
        fixed.append((c, pos, vid, ref, alt, q, f, info, raw))
    recs = fixed

    unknown_contigs = {r[0] for r in recs} - set(CHROM_ORDER)
    if unknown_contigs:
        sys.exit(f"ERROR: unexpected contigs {sorted(unknown_contigs)[:5]} (expected 1-22,X,Y,MT)")

    # ---- 2. build check --------------------------------------------------
    detected = detect_build([(r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]) for r in recs])
    build = detected if a.build == "auto" else a.build
    print(f"[prep] genome build: detected={detected} using={build}")
    if build == "GRCh37":
        print("[prep] WARNING: GRCh37 data -> M1 must lift over to GRCh38 (CrossMap) before M2.")
        print("[prep]          Contig lengths in header below are GRCh38; fix them after liftover.")
    if build == "unknown":
        print("[prep] WARNING: could not detect build; pass --build GRCh38 or GRCh37 explicitly.")

    # ---- 3. sort ---------------------------------------------------------
    recs.sort(key=lambda r: (CHROM_ORDER[r[0]], r[1], r[3], r[4]))

    # duplicates report (do not drop here; bcftools norm -d in M1 handles it)
    keys = Counter((r[0], r[1], r[3], r[4]) for r in recs)
    dups = sum(v - 1 for v in keys.values() if v > 1)
    multi = sum(1 for r in recs if "," in r[4])
    print(f"[prep] duplicate (chrom,pos,ref,alt) rows: {dups}   multiallelic rows: {multi}")

    # ---- 4. header -------------------------------------------------------
    present_info = []
    seen = set()
    for r in recs:
        for k in r[7]:
            if k not in seen:
                seen.add(k)
                present_info.append(k)
    contigs = sorted({r[0] for r in recs}, key=lambda c: CHROM_ORDER[c])
    pf = a.chrom_prefix
    header = ["##fileformat=VCFv4.2",
              f"##fileDate={datetime.date.today():%Y%m%d}",
              "##source=ClinVar (prepared by scripts/prep_clinvar.py)",
              f"##reference={build}"]
    for c in contigs:
        header.append(f"##contig=<ID={pf}{c},length={GRCH38_LEN[c]},assembly={build}>")
    for k in sorted(present_info):
        n, t, d = INFO_DEFS.get(k, (".", "String", "Unknown ClinVar field (auto-added)"))
        header.append(f'##INFO=<ID={k},Number={n},Type={t},Description="{d}">')
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

    # ---- 5. write plain VCF, then bgzip + tabix --------------------------
    plain = a.out_vcf[:-3]  # strip .gz
    with open(plain, "w", encoding="utf-8", newline="\n") as out:
        out.write("\n".join(header) + "\n")
        for c, pos, vid, ref, alt, q, f, info, raw in recs:
            out.write(f"{pf}{c}\t{pos}\t{vid}\t{ref}\t{alt}\t{q}\t{f}\t{raw}\n")
    how = compress_and_index(plain, a.out_vcf)
    os.remove(plain)
    print(f"[prep] wrote {a.out_vcf} (+ .tbi) using {how}")

    # ---- 6. labels table -------------------------------------------------
    if a.labels:
        os.makedirs(os.path.dirname(os.path.abspath(a.labels)), exist_ok=True)
        n_strict = n_broad = 0
        with open(a.labels, "w", encoding="utf-8", newline="\n") as lf:
            lf.write("chrom\tpos\tref\talt\tvariation_id\tclnsig\treview\tlabel_strict\tlabel_broad\n")
            for c, pos, vid, ref, alt, q, f, info, raw in recs:
                sig = info.get("CLNSIG", "NA")
                rev = info.get("CLNREVSTAT", "NA")
                strict = {"Pathogenic": 1, "Benign": 0}.get(sig, "")  # Project-I comparable set
                broad = ""
                if rev.startswith(GOOD_REVIEW_PREFIX) or rev == "reviewed_by_expert_panel":
                    broad = 1 if sig in PATHOGENIC else (0 if sig in BENIGN else "")
                n_strict += strict != ""
                n_broad += broad != ""
                lf.write(f"{pf}{c}\t{pos}\t{ref}\t{alt}\t{vid}\t{sig}\t{rev}\t{strict}\t{broad}\n")
        print(f"[prep] labels -> {a.labels}   strict(P vs B)={n_strict:,}   broad(P/LP vs B/LB, >=1 star)={n_broad:,}")

    print("[prep] DONE. Next: bcftools view -h", a.out_vcf, "| head   and   bcftools stats", a.out_vcf)


if __name__ == "__main__":
    main()
