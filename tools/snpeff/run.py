import os
import subprocess
import tempfile

from core.vcf_utils import prepare_annotation_vcf


def run(inputs, out_dir, params):
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "snpeff.vcf.gz")
    no_alt_log = os.path.join(out_dir, "snpeff.no_alt.tsv")
    with tempfile.TemporaryDirectory(prefix="snpeff-", dir=out_dir) as tmp_dir:
        plain = os.path.join(tmp_dir, "input.vcf")
        kept, no_alt = prepare_annotation_vcf(inputs["normalised_vcf"], plain, no_alt_log)
        print(f"[snpeff] input records: {kept + no_alt}; annotated: {kept}; no ALT skipped: {no_alt} (log: {no_alt_log})")
        cmd = [os.path.expanduser(params.get("command", "snpEff"))]
        if params.get("config_file"):
            cmd += ["-config", os.path.expanduser(params["config_file"])]
        if params.get("data_dir"):
            cmd += ["-dataDir", os.path.expanduser(params["data_dir"])]
        cmd += [f"-Xmx{params.get('memory', '4g')}", "-noStats", "-nodownload", params["genome"], plain]
        annotated = os.path.join(tmp_dir, "snpeff.vcf")
        with open(annotated, "w", encoding="utf-8") as fh:
            subprocess.run(cmd, stdout=fh, check=True)
        with open(out, "wb") as fh:
            subprocess.run(["bgzip", "-c", annotated], stdout=fh, check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", out], check=True)
    return {"snpeff_vcf": out}
