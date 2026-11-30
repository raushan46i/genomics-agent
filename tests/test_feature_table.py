import csv
import gzip

from scripts.build_features import (
    FEATURE_COLUMNS,
    assign_time_split,
    build_feature_rows,
    build_union_coverage,
)


def write_tsv(path, fieldnames, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def test_time_split_uses_ascending_numeric_variation_id():
    ids = ["10", "2", "9", "1", "8", "3", "7", "4", "6", "5"]

    split = assign_time_split(ids, set(ids))

    assert {key for key, value in split.items() if value == "train"} == {
        "1", "2", "3", "4", "5", "6", "7",
    }
    assert {key for key, value in split.items() if value == "test"} == {
        "8", "9", "10",
    }


def test_feature_table_joins_by_variation_id_and_keeps_no_alt(tmp_path):
    vcf_path = tmp_path / "input.vcf.gz"
    with gzip.open(vcf_path, "wt", encoding="utf-8") as handle:
        handle.write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr22\t100\t1001\tA\tG\t.\tPASS\t.\n"
            "chr22\t200\t1002\tC\t.\t.\t.\t.\n"
        )

    router_path = tmp_path / "router.tsv"
    write_tsv(
        router_path,
        ["VariationID", "class"],
        [{"VariationID": "1001", "class": "missense"}],
    )
    dbnsfp_path = tmp_path / "dbnsfp.tsv"
    write_tsv(
        dbnsfp_path,
        ["VariationID", "score_name", "score_value"],
        [{"VariationID": "1001", "score_name": "SIFT_score", "score_value": "0.2"}],
    )
    cadd_path = tmp_path / "cadd.tsv"
    write_tsv(
        cadd_path,
        ["VariationID", "CADD_raw", "CADD_phred"],
        [
            {"VariationID": "1001", "CADD_raw": "1.25", "CADD_phred": "12.5"},
            {"VariationID": "1002", "CADD_raw": "", "CADD_phred": ""},
        ],
    )
    alpha_path = tmp_path / "alpha.tsv"
    write_tsv(
        alpha_path,
        ["VariationID", "transcript_id", "protein_variant", "am_pathogenicity"],
        [
            {
                "VariationID": "1001",
                "transcript_id": "ENST1",
                "protein_variant": "A1V",
                "am_pathogenicity": "0.8",
            },
            {
                "VariationID": "1002",
                "transcript_id": "",
                "protein_variant": "",
                "am_pathogenicity": "",
            },
        ],
    )
    dbsc_path = tmp_path / "dbsc.tsv"
    write_tsv(
        dbsc_path,
        ["VariationID", "dbscSNV_ADA_SCORE", "dbscSNV_RF_SCORE"],
        [
            {"VariationID": "1001", "dbscSNV_ADA_SCORE": "0.7", "dbscSNV_RF_SCORE": ""},
            {"VariationID": "1002", "dbscSNV_ADA_SCORE": "", "dbscSNV_RF_SCORE": ""},
        ],
    )
    labels_path = tmp_path / "labels.tsv"
    write_tsv(
        labels_path,
        ["variation_id", "label_strict", "label_broad", "review"],
        [
            {"variation_id": "1001", "label_strict": "1", "label_broad": "1", "review": "reviewed"},
            {"variation_id": "1002", "label_strict": "", "label_broad": "0", "review": "unreviewed"},
        ],
    )

    rows, stats = build_feature_rows(
        vcf_path,
        router_path,
        dbnsfp_path,
        cadd_path,
        alpha_path,
        dbsc_path,
        labels_path,
    )

    assert len(rows) == 2
    assert tuple(rows[0]) == FEATURE_COLUMNS
    assert rows[0]["VariationID"] == "1001"
    assert rows[0]["router_class"] == "missense"
    assert rows[0]["dbnsfp_sift_score"] == "0.2"
    assert rows[0]["cadd_raw"] == "1.25"
    assert rows[0]["am_pathogenicity"] == "0.8"
    assert rows[0]["dbscsnv_ada_score"] == "0.7"
    assert rows[0]["missing_dbnsfp_sift_score"] == "0"
    assert rows[0]["label_strict"] == "1"
    assert rows[0]["clinvar_review"] == "reviewed"
    assert rows[0]["split"] == "test"
    assert rows[1]["VariationID"] == "1002"
    assert rows[1]["router_class"] == ""
    assert rows[1]["alt"] == "."
    assert rows[1]["missing_cadd"] == "1"
    assert rows[1]["split"] == "not_scorable"
    assert "clnsig" not in FEATURE_COLUMNS
    assert stats["input_records"] == 2
    assert stats["scorable_records"] == 1
    assert stats["broad_scorable"] == 1
    assert stats["broad_not_scorable"] == 1
    coverage = build_union_coverage(rows, ["missense"])
    total = coverage[-1]
    assert total["all_records"] == "1"
    assert total["all_with_score"] == "1"
    assert total["all_no_score"] == "0"
    assert total["strict_with_score"] == "1"
    assert total["broad_with_score"] == "1"
