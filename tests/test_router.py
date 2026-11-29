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
        "1000": "intergenic", "1300": "synonymous"}
    assert stats["_rejected"] == 1
    assert stats["_unknown"] == 1
    assert set(rows.values()) <= {
        "structural", "loss_of_function", "splice_altering", "missense",
        "inframe_indel", "synonymous", "utr_ncrna", "intronic", "intergenic"}


def test_unknown_consequence_is_rejected(tmp_path):
    out = tmp_path / "routed.tsv"
    rejected = tmp_path / "rejected.tsv"
    stats = route_vcf("test/synthetic.vcf", TABLE, str(out), str(rejected))
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    assert not any(row["pos"] == "1100" for row in rows)
    assert stats["_unknown"] == 1
    assert "some_unknown_term" in rejected.read_text()


def test_multiallelic_record_is_routed_deterministically(tmp_path):
    out = tmp_path / "routed.tsv"
    stats = route_vcf("test/synthetic.vcf", TABLE, str(out))
    rows = {row["pos"]: row for row in csv.DictReader(open(out), delimiter="\t")}
    assert rows["1300"]["alt"] == "A,C"
    assert rows["1300"]["class"] == "synonymous"
    assert rows["1300"]["matched_by"] == "synonymous_variant"
    assert stats["_unknown"] == 1
