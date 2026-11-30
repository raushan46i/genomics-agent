import csv

from core.dbnsfp_adapter import (
    COVERAGE_COLUMNS,
    SCORE_COLUMNS,
    coverage_report,
    extract_scores,
    variant_id,
    write_tsv,
)


HEADER = [
    "Chr", "Start", "Ref", "Alt", "VariationID", "SIFT_score", "SIFT_pred",
    "Polyphen2_HDIV_score", "Polyphen2_HDIV_pred",
    "Polyphen2_HVAR_score", "Polyphen2_HVAR_pred", "REVEL_score",
    "ClinPred_score",
    "CADD_raw", "CADD_phred", "DANN_score",
    "fathmm-MKL_coding_score", "fathmm-MKL_coding_pred",
    "FATHMM_score", "FATHMM_pred",
]


def write_annotation(path, rows, header=HEADER):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_routes(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["chrom", "VariationID", "pos", "ref", "alt", "class"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


def score(rows, field):
    return next(row for row in rows if row["score_name"] == field)


def test_variant_key_and_score_extraction(tmp_path):
    annotation = tmp_path / "annovar.tsv"
    routes = tmp_path / "routes.tsv"
    write_annotation(annotation, [{
        "Chr": "chr22", "Start": "100", "Ref": "A", "Alt": "C", "VariationID": "clinvar_1",
        "SIFT_score": "0.01", "SIFT_pred": "D",
        "Polyphen2_HDIV_score": "0.91", "Polyphen2_HDIV_pred": "D",
        "Polyphen2_HVAR_score": "0.88", "Polyphen2_HVAR_pred": "D",
        "REVEL_score": "0.72", "ClinPred_score": "0.82",
        "CADD_raw": "2.5", "CADD_phred": "25.4",
        "DANN_score": "0.81", "fathmm-MKL_coding_score": "0.93",
        "fathmm-MKL_coding_pred": "D", "FATHMM_score": "0.2", "FATHMM_pred": "T",
    }])
    write_routes(routes, [{
        "chrom": "chr22", "VariationID": "clinvar_1", "pos": "999",
        "ref": "T", "alt": "G", "class": "missense",
    }])

    rows = extract_scores(annotation, routes)
    assert variant_id("chr22", "100", "A", "C") == "chr22:100:A:C"
    assert score(rows, "SIFT_score")["score_value"] == "0.01"
    assert score(rows, "SIFT_score")["VariationID"] == "clinvar_1"
    assert score(rows, "SIFT_pred")["prediction"] == "D"
    assert score(rows, "Polyphen2_HDIV_score")["score_value"] == "0.91"
    assert score(rows, "Polyphen2_HVAR_pred")["prediction"] == "D"
    assert score(rows, "REVEL_score")["score_value"] == "0.72"
    assert score(rows, "ClinPred_score")["score_value"] == "0.82"
    assert score(rows, "CADD_phred")["score_value"] == "25.4"
    assert score(rows, "DANN_score")["score_value"] == "0.81"
    assert score(rows, "fathmm-MKL_coding_score")["score_value"] == "0.93"
    assert score(rows, "fathmm-MKL_coding_pred")["prediction"] == "D"
    assert score(rows, "CADD_raw")["raw_value"] == "2.5"
    assert score(rows, "SIFT_score")["class"] == "missense"


def test_missing_value_and_invalid_numeric_are_explicit(tmp_path):
    annotation = tmp_path / "annovar.tsv"
    row = {column: "." for column in HEADER}
    row.update({
        "Chr": "22", "Start": "1", "Ref": "A", "Alt": "G",
        "VariationID": "clinvar_1", "CADD_raw": "not-a-number",
    })
    write_annotation(annotation, [row])
    rows = extract_scores(annotation)
    assert score(rows, "SIFT_score")["missing_reason"] == "missing_value"
    assert score(rows, "SIFT_score")["available"] == "false"
    assert score(rows, "CADD_raw")["missing_reason"] == "invalid_numeric_value"
    assert score(rows, "CADD_raw")["raw_value"] == "not-a-number"


def test_missing_source_column_is_explicit(tmp_path):
    annotation = tmp_path / "annovar.tsv"
    write_annotation(annotation, [{
        "Chr": "22", "Start": "1", "Ref": "A", "Alt": "G", "VariationID": "clinvar_1",
    }], header=["Chr", "Start", "Ref", "Alt", "VariationID"])
    rows = extract_scores(annotation)
    assert score(rows, "REVEL_score")["missing_reason"] == "missing_source_column"
    assert score(rows, "REVEL_score")["raw_value"] == ""


def test_fathmm_and_fathmm_mkl_are_distinct(tmp_path):
    annotation = tmp_path / "annovar.tsv"
    row = {column: "." for column in HEADER}
    row.update({
        "Chr": "22", "Start": "1", "Ref": "A", "Alt": "G", "VariationID": "clinvar_1",
        "FATHMM_score": "0.2", "FATHMM_pred": "T",
        "fathmm-MKL_coding_score": "0.9", "fathmm-MKL_coding_pred": "D",
    })
    write_annotation(annotation, [row])
    rows = extract_scores(annotation)
    assert {item["score_name"] for item in rows} == {
        field for _, field, *_ in __import__("core.dbnsfp_adapter", fromlist=["SCORE_FIELDS"]).SCORE_FIELDS
    }
    assert score(rows, "fathmm-MKL_coding_score")["score_value"] == "0.9"
    assert not any(item["score_name"] == "FATHMM_score" for item in rows)


def test_deterministic_output_and_coverage_by_class(tmp_path):
    annotation = tmp_path / "annovar.tsv"
    routes = tmp_path / "routes.tsv"
    rows = []
    for pos, cls, value in [("2", "missense", "0.2"), ("1", "intronic", "0.1")]:
        row = {column: "." for column in HEADER}
        clinvar_id = "clinvar_" + pos
        row.update({
            "Chr": "22", "Start": pos, "Ref": "A", "Alt": "G",
            "VariationID": clinvar_id, "SIFT_score": value,
        })
        rows.append(row)
    write_routes(routes, [
        {"chrom": "22", "VariationID": "clinvar_2", "pos": "900", "ref": "T", "alt": "C", "class": "missense"},
        {"chrom": "22", "VariationID": "clinvar_1", "pos": "800", "ref": "C", "alt": "T", "class": "intronic"},
    ])
    write_annotation(annotation, rows)
    result = extract_scores(annotation, routes)
    assert [row["pos"] for row in result[: len(result) // 2]] == ["2"] * (len(result) // 2)
    assert result[0]["class"] == "missense"
    assert result[len(result) // 2]["class"] == "intronic"
    report = coverage_report(result)
    sift_all = next(row for row in report if row["score_name"] == "SIFT_score" and row["class"] == "all")
    assert sift_all["total_variants"] == "2"
    assert sift_all["available_variants"] == "2"
    assert sift_all["coverage_percent"] == "100"
    assert any(row["class"] == "missense" for row in report)
    output = tmp_path / "scores.tsv"
    write_tsv(output, SCORE_COLUMNS, result)
    assert output.read_text().splitlines()[0].split("\t") == list(SCORE_COLUMNS)
    coverage = tmp_path / "coverage.tsv"
    write_tsv(coverage, COVERAGE_COLUMNS, report)
    assert coverage.exists()
