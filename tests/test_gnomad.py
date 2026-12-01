from tools.gnomad.build_resource import (
    _merged_query_intervals,
    _per_alt,
    _parse_info,
)
from tools.gnomad.run import _coverage_rows


def test_multiallelic_info_values_are_split_by_alt_index():
    info = _parse_info(
        "AF=0.1,0.2;grpmax=nfe,afr;AF_grpmax=0.08,0.18;nhomalt=1,2"
    )

    assert _per_alt(info, "AF", 0) == "0.1"
    assert _per_alt(info, "AF", 1) == "0.2"
    assert _per_alt(info, "grpmax", 1) == "afr"
    assert _per_alt(info, "AF_grpmax", 1) == "0.18"
    assert _per_alt(info, "nhomalt", 0) == "1"


def test_query_intervals_merge_nearby_positions_in_bed_coordinates():
    intervals = _merged_query_intervals(
        {("chr22", 100), ("chr22", 200), ("chr22", 900), ("chr22", 1500), ("chr22", 2600)},
        1000,
    )

    assert intervals == [("chr22", 99, 1500), ("chr22", 2599, 2600)]


def test_strict_coverage_counts_strict_ids_missing_from_feature_table_as_absent():
    features = [
        {"VariationID": "1", "router_class": "missense"},
        {"VariationID": "2", "router_class": "intronic"},
    ]
    annotations = {
        "1": {"gnomad_exomes_found": "1", "gnomad_genomes_found": "0"},
        "2": {"gnomad_exomes_found": "0", "gnomad_genomes_found": "0"},
    }

    rows = _coverage_rows(features, annotations, {"1", "2", "3"})
    strict_total = next(
        row for row in rows
        if row["scope"] == "strict" and row["router_class"] == "ALL"
    )
    missing_feature_group = next(
        row for row in rows
        if row["scope"] == "strict" and row["router_class"] == "not in feature table"
    )

    assert strict_total == {
        "scope": "strict",
        "router_class": "ALL",
        "records": "3",
        "found": "1",
        "absent": "2",
    }
    assert missing_feature_group["records"] == "1"
    assert missing_feature_group["absent"] == "1"
