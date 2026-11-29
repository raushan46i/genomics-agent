import os
import subprocess


def run(inputs, out_dir, params):
    out = os.path.join(out_dir, "snpeff.vcf.gz")
    cmd = [params.get("command", "snpEff"), f"-Xmx{params.get('memory', '4g')}", "-noStats",
           params["genome"], inputs["normalised_vcf"]]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE)
    with open(out, "wb") as fh:
        subprocess.run(["bgzip", "-c"], stdin=p.stdout, stdout=fh, check=True)
    if p.wait() != 0:
        raise RuntimeError("snpEff fail hua")
    subprocess.run(["tabix", "-f", "-p", "vcf", out], check=True)
    return {"snpeff_vcf": out}
