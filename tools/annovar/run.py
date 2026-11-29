import os
import subprocess


def run(inputs, out_dir, params):
    adir = os.path.expanduser(params["annovar_dir"])
    humandb = os.path.expanduser(params["humandb"])
    plain = os.path.join(out_dir, "input.vcf")
    with open(plain, "w") as fh:                      # ANNOVAR ko plain VCF chahiye
        subprocess.run(["bcftools", "view", inputs["normalised_vcf"]], stdout=fh, check=True)
    prefix = os.path.join(out_dir, "annovar")
    subprocess.run([
        os.path.join(adir, "table_annovar.pl"), plain, humandb,
        "-buildver", params.get("buildver", "hg38"), "-out", prefix, "-remove",
        "-protocol", params["protocols"], "-operation", params["operations"],
        "-nastring", ".", "-vcfinput"], check=True)
    final = os.path.join(out_dir, "annovar.hg38_multianno.txt")
    os.replace(f"{prefix}.hg38_multianno.txt", final)
    return {"annovar_table": final}
