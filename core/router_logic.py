"""Router (M3): SnpEff ANN field se variant ki class nikalta hai. Pure Python, test karna aasan."""
import gzip
import yaml


def load_table(path):
    t = load_config(path)
    return t["classes"], t.get("fallback", "unclassified")


def load_config(path):
    with open(path, encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def classify(terms, info, classes, fallback="unclassified"):
    """terms: set of consequence terms; info: dict of INFO keys. Returns (class, matched_by)."""
    for c in classes:
        for k in c.get("info_keys", []):
            if k in info:
                return c["name"], f"INFO:{k}"
        for term in c.get("terms", []):
            if term in terms:
                return c["name"], term
    return fallback, ""


def parse_info(s):
    d = {}
    for item in s.split(";"):
        if not item:
            continue
        k, _, v = item.partition("=")
        d[k] = v
    return d


def ann_terms(info):
    terms, gene = set(), ""
    for ann in info.get("ANN", "").split(","):
        f = ann.split("|")
        if len(f) > 3 and f[1]:
            terms.update(f[1].split("&"))
            gene = gene or f[3]
    return terms, gene


def route_vcf(vcf_path, table_path, out_path, rejected_path=None):
    routing = load_config(table_path)
    classes = routing["classes"]
    fallback = routing.get("fallback", "unclassified")
    structural_min_length = routing.get("structural_min_length", 50)
    structural_min_length_enabled = routing.get(
        "structural_min_length_enabled", False
    )
    if not isinstance(structural_min_length, int) or structural_min_length < 1:
        raise ValueError("structural_min_length must be a positive integer")
    with open(vcf_path, "rb") as probe:                 # extension nahi, file ke magic bytes dekho
        opener = gzip.open if probe.read(2) == b"\x1f\x8b" else open
    counts, n_bad, n_unknown, n_length_structural = {}, 0, 0, 0
    rej = open(rejected_path, "w") if rejected_path else None
    with opener(vcf_path, "rt") as fh, open(out_path, "w") as out:
        out.write("chrom\tVariationID\tpos\tref\talt\tgene\tconsequences\tclass\tmatched_by\n")
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8 or not f[1].isdigit() or f[3] in ("", ".") or f[4] in ("", "."):
                n_bad += 1
                if rej:
                    rej.write(line)
                continue
            info = parse_info(f[7])
            if f[4].startswith("<"):
                info.setdefault("SVTYPE", f[4].strip("<>"))
            terms, gene = ann_terms(info)
            if structural_min_length_enabled and (
                len(f[3]) >= structural_min_length
                or any(
                    len(alt) >= structural_min_length
                    for alt in f[4].split(",")
                )
            ):
                cls, why = "structural", f"ALLELE_LENGTH>={structural_min_length}"
                n_length_structural += 1
            else:
                cls, why = classify(terms, info, classes, fallback)
            if cls == fallback:
                n_unknown += 1
            counts[cls] = counts.get(cls, 0) + 1
            out.write("\t".join([f[0], f[2], f[1], f[3], f[4], gene,
                                 "&".join(sorted(terms)), cls, why]) + "\n")
    if rej:
        rej.close()
    counts["_rejected"] = n_bad
    counts["_unknown"] = n_unknown
    counts["_length_structural"] = n_length_structural
    return counts
