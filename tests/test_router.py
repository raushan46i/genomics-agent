import csv
from core.router_logic import route_vcf, classify, load_table

TABLE = "config/routing.yaml"


def test_precedence_lof_beats_intron():
    classes, fb = load_table(TABLE)
    assert classify({"stop_gained", "intron_variant"}, {}, classes, fb)[0] == "loss_of_function"


def test_precedence_and_matched_by_follow_class_order():
    classes, fb = load_table(TABLE)
    assert classify({"splice_region_variant", "synonymous_variant"}, {}, classes, fb) == (
        "splice_altering", "splice_region_variant")
    assert classify({"missense_variant", "synonymous_variant"}, {}, classes, fb) == (
        "missense", "missense_variant")
    assert classify({"inframe_insertion", "synonymous_variant"}, {}, classes, fb) == (
        "inframe_indel", "inframe_insertion")


def test_structural_precedence_uses_info_key():
    classes, fb = load_table(TABLE)
    assert classify({"missense_variant"}, {"SVTYPE": "DEL"}, classes, fb) == (
        "structural", "INFO:SVTYPE")


def test_unknown_term_goes_to_fallback():
    classes, fb = load_table(TABLE)
    assert classify({"weird_term"}, {}, classes, fb)[0] == "unclassified"


def test_synthetic_vcf_all_classes(tmp_path):
    out = tmp_path / "routed.tsv"
    stats = route_vcf("test/synthetic.vcf", TABLE, str(out), str(tmp_path / "rej.tsv"))
    rows = {r["pos"]: r["class"] for r in csv.DictReader(open(out), delimiter="\t")}
    assert rows == {
        "100": "structural", "200": "loss_of_function", "300": "loss_of_function",
        "400": "splice_altering", "500": "missense", "600": "inframe_indel",
        "700": "synonymous", "800": "utr_ncrna", "900": "intronic",
        "1000": "intergenic", "1100": "unclassified", "1300": "synonymous"}
    assert stats["_rejected"] == 1
    assert stats["_unknown"] == 1
    assert set(rows.values()) <= {
        "structural", "loss_of_function", "splice_altering", "missense",
        "inframe_indel", "synonymous", "utr_ncrna", "intronic", "intergenic",
        "unclassified"}


def test_unknown_consequence_is_routed_to_fallback(tmp_path):
    out = tmp_path / "routed.tsv"
    rejected = tmp_path / "rejected.tsv"
    stats = route_vcf("test/synthetic.vcf", TABLE, str(out), str(rejected))
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    assert next(row for row in rows if row["pos"] == "1100")["class"] == "unclassified"
    assert stats["_unknown"] == 1
    assert "some_unknown_term" not in rejected.read_text()


def test_router_output_preserves_variation_id_and_fallback(tmp_path):
    vcf = tmp_path / "input.vcf"
    table = tmp_path / "routing.yaml"
    out = tmp_path / "routed.tsv"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr22\t100\tclinvar_100\tA\tC\t.\tPASS\tANN=C|new_term|LOW|GENE1\n",
        encoding="utf-8",
    )
    table.write_text(
        "classes:\n  - name: missense\n    terms: [missense_variant]\nfallback: unclassified\n",
        encoding="utf-8",
    )

    route_vcf(str(vcf), str(table), str(out))

    row = next(csv.DictReader(open(out), delimiter="\t"))
    assert row["VariationID"] == "clinvar_100"
    assert row["class"] == "unclassified"


def test_long_allele_structural_rule_is_configurable_and_off_by_default(tmp_path):
    vcf = tmp_path / "input.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr22\t100\tlong_variant\t{'A' * 50}\t{'C' * 50}\t.\tPASS\tANN=C|missense_variant|LOW|GENE1\n",
        encoding="utf-8",
    )
    table = tmp_path / "routing.yaml"
    base = (
        "classes:\n"
        "  - name: structural\n"
        "    terms: [structural_variant]\n"
        "  - name: missense\n"
        "    terms: [missense_variant]\n"
        "fallback: unclassified\n"
        "structural_min_length: 50\n"
    )

    table.write_text(base + "structural_min_length_enabled: false\n", encoding="utf-8")
    off_path = tmp_path / "off.tsv"
    route_vcf(str(vcf), str(table), str(off_path))
    off_row = next(csv.DictReader(off_path.open(), delimiter="\t"))
    assert off_row["class"] == "missense"

    table.write_text(base + "structural_min_length_enabled: true\n", encoding="utf-8")
    on_path = tmp_path / "on.tsv"
    stats = route_vcf(str(vcf), str(table), str(on_path))
    on_row = next(csv.DictReader(on_path.open(), delimiter="\t"))
    assert on_row["class"] == "structural"
    assert on_row["matched_by"] == "ALLELE_LENGTH>=50"
    assert stats["_length_structural"] == 1


def test_multiallelic_alt_lengths_are_checked_individually(tmp_path):
    vcf = tmp_path / "input.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr22\t100\tmulti\tA\t{'C' * 25},{'G' * 25}\t.\tPASS\tANN=C|missense_variant|LOW|GENE1\n",
        encoding="utf-8",
    )
    table = tmp_path / "routing.yaml"
    table.write_text(
        "classes:\n"
        "  - name: structural\n"
        "    terms: [structural_variant]\n"
        "  - name: missense\n"
        "    terms: [missense_variant]\n"
        "fallback: unclassified\n"
        "structural_min_length: 50\n"
        "structural_min_length_enabled: true\n",
        encoding="utf-8",
    )
    out = tmp_path / "routed.tsv"
    route_vcf(str(vcf), str(table), str(out))
    row = next(csv.DictReader(out.open(), delimiter="\t"))
    assert row["class"] == "missense"


def test_multiallelic_record_is_routed_deterministically(tmp_path):
    out = tmp_path / "routed.tsv"
    stats = route_vcf("test/synthetic.vcf", TABLE, str(out))
    rows = {row["pos"]: row for row in csv.DictReader(open(out), delimiter="\t")}
    assert rows["1300"]["alt"] == "A,C"
    assert rows["1300"]["class"] == "synonymous"
    assert rows["1300"]["matched_by"] == "synonymous_variant"
    assert stats["_unknown"] == 1
