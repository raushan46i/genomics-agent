import os
import subprocess


def run(inputs, out_dir, params):
    g = params["global_cfg"]
    chrom = params["chrom"]
    region = f"{g.get('chrom_prefix', '')}{chrom}"
    out = os.path.join(out_dir, "normalised.vcf.gz")
    norm = ["bcftools", "norm", "-m", "-any", "-d", "exact"]
    if g.get("reference_fasta"):
        norm += ["-f", os.path.expanduser(g["reference_fasta"])]
    norm += ["-Oz", "-o", out]
    view = ["bcftools", "view", "-r", region, g["input_vcf"]]
    p1 = subprocess.Popen(view, stdout=subprocess.PIPE)
    subprocess.run(norm, stdin=p1.stdout, check=True)
    if p1.wait() != 0:
        raise RuntimeError("bcftools view fail hua (VCF indexed hai? tabix -p vcf chalao)")
    subprocess.run(["tabix", "-f", "-p", "vcf", out], check=True)
    return {"normalised_vcf": out}
