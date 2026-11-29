from core.vcf_utils import prepare_annotation_vcf


def test_prepare_annotation_vcf_skips_no_alt_and_keeps_variation_id(tmp_path):
    source = tmp_path / "input.vcf"
    filtered = tmp_path / "filtered.vcf"
    no_alt_log = tmp_path / "no_alt.tsv"
    source.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr22,length=50818468>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr22\t100\tclinvar_1\tA\tG\t.\tPASS\t.\n"
        "chr22\t200\tclinvar_2\tC\t.\t.\t.\t.\n",
        encoding="utf-8",
    )

    kept, no_alt = prepare_annotation_vcf(source, filtered, no_alt_log)

    assert (kept, no_alt) == (1, 1)
    records = [line for line in filtered.read_text(encoding="utf-8").splitlines() if not line.startswith("#")]
    assert records == ["chr22\t100\tclinvar_1\tA\tG\t.\tPASS\t."]
    assert no_alt_log.read_text(encoding="utf-8").splitlines() == [
        "CHROM\tPOS\tVariationID\tREF\tALT",
        "chr22\t200\tclinvar_2\tC\t.",
    ]


def test_annovar_table_names_vcf_id_as_variation_id(tmp_path):
    from tools.annovar.run import add_variation_id_column

    table = tmp_path / "multianno.txt"
    vcf = tmp_path / "multianno.vcf"
    table.write_text(
        "Chr\tStart\tEnd\tRef\tAlt\tOtherinfo1\tOtherinfo2\n"
        "chr22\t100\t100\tA\tG\tchr22\tclinvar_1\n"
        "chr22\t200\t200\tC\tT\tchr22\tclinvar_2\n",
        encoding="utf-8",
    )
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr22\t100\tclinvar_1\tA\tG\t.\tPASS\t.\n"
        "chr22\t200\tclinvar_2\tC\tT\t.\tPASS\t.\n",
        encoding="utf-8",
    )

    add_variation_id_column(str(table), str(vcf))

    rows = table.read_text(encoding="utf-8").splitlines()
    assert rows[0] == "Chr\tStart\tEnd\tRef\tAlt\tOtherinfo1\tVariationID"
    assert rows[1].endswith("\tclinvar_1")
    assert rows[2].endswith("\tclinvar_2")
