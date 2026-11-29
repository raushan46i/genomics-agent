import os
import subprocess

from core.vcf_utils import prepare_annotation_vcf


def add_variation_id_column(table_path, vcf_path):
    with open(vcf_path, encoding="utf-8") as vcf:
        variation_ids = [line.split("\t")[2] for line in vcf if line and not line.startswith("#")]
    with open(table_path, encoding="utf-8") as table:
        header = table.readline().rstrip("\r\n").split("\t")
        rows = [line.rstrip("\r\n").split("\t") for line in table]
    if len(rows) != len(variation_ids):
        raise RuntimeError(f"ANNOVAR table/VCF row count mismatch: {len(rows)} != {len(variation_ids)}")
    otherinfo_columns = [i for i, name in enumerate(header) if name.startswith("Otherinfo")]
    variation_id_column = next((
        i for i in otherinfo_columns
        if [row[i] for row in rows] == variation_ids
    ), None)
    if variation_id_column is None:
        raise RuntimeError("Could not identify the ANNOVAR Otherinfo column containing VCF IDs")
    header[variation_id_column] = "VariationID"
    temporary = table_path + ".tmp"
    with open(temporary, "w", encoding="utf-8", newline="") as table:
        table.write("\t".join(header) + "\n")
        for row in rows:
            table.write("\t".join(row) + "\n")
    os.replace(temporary, table_path)


def run(inputs, out_dir, params):
    os.makedirs(out_dir, exist_ok=True)
    adir = os.path.expanduser(params["annovar_dir"])
    humandb = os.path.expanduser(params["humandb"])
    plain = os.path.join(out_dir, "input.vcf")
    no_alt_log = os.path.join(out_dir, "annovar.no_alt.tsv")
    kept, no_alt = prepare_annotation_vcf(inputs["normalised_vcf"], plain, no_alt_log)
    print(f"[annovar] input records: {kept + no_alt}; annotated: {kept}; no ALT skipped: {no_alt} (log: {no_alt_log})")
    prefix = os.path.join(out_dir, "annovar")
    subprocess.run([
        os.path.join(adir, "table_annovar.pl"), plain, humandb,
        "-buildver", params.get("buildver", "hg38"), "-out", prefix, "-remove",
        "-protocol", params["protocols"], "-operation", params["operations"],
        "-nastring", ".", "-vcfinput"], check=True)
    final = os.path.join(out_dir, "annovar.hg38_multianno.txt")
    multianno_vcf = f"{prefix}.hg38_multianno.vcf"
    os.replace(f"{prefix}.hg38_multianno.txt", final)
    add_variation_id_column(final, multianno_vcf)
    return {"annovar_table": final}
