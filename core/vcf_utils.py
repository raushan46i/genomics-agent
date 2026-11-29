import gzip


def prepare_annotation_vcf(input_vcf, output_vcf, no_alt_log):
    opener = gzip.open if str(input_vcf).endswith(".gz") else open
    kept = 0
    no_alt = 0
    with opener(input_vcf, "rt", encoding="utf-8") as source, \
            open(output_vcf, "w", encoding="utf-8") as output, \
            open(no_alt_log, "w", encoding="utf-8") as log:
        log.write("CHROM\tPOS\tVariationID\tREF\tALT\n")
        for line in source:
            if line.startswith("#"):
                output.write(line)
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed VCF record in {input_vcf}: {line.rstrip()}")
            if fields[4] == ".":
                log.write("\t".join((fields[0], fields[1], fields[2], fields[3], fields[4])) + "\n")
                no_alt += 1
                continue
            output.write(line if line.endswith("\n") else line + "\n")
            kept += 1
    return kept, no_alt
