from pathlib import Path

from core import registry
from scripts.build_task14_reports import (
    _all_labelled_scores,
    risk_curve,
    scope_eligible,
)


REPO_ROOT = Path(__file__).resolve().parents[1]


def test_risk_curve_coverage_is_monotone_and_confidence_ties_are_grouped():
    records = [
        {"label": 1, "probability": 0.95, "prediction": 1, "answered": True},
        {"label": 0, "probability": 0.80, "prediction": 1, "answered": True},
        {"label": 1, "probability": 0.20, "prediction": 0, "answered": True},
        {"label": 0, "probability": 0.50, "prediction": 0, "answered": True},
    ]

    points, summary = risk_curve(records, seed=20250308, replicates=100)
    coverages = [float(row["curve_coverage"]) for row in points]

    assert coverages == sorted(coverages)
    assert coverages[-1] == 1.0
    assert summary["answered_records"] == "4"
    assert points[2]["curve_coverage"] == "0.75000000"
    assert summary["full_coverage_risk"] == summary["overall_error_rate"]
    assert summary["aurc_ci95"].startswith("[")


def test_all_labelled_curve_fills_unanswered_m6_rows_with_class_prior():
    m6 = [
        {"label": 1, "probability": 0.9, "prediction": 1, "answered": True},
        {"label": 0, "probability": None, "prediction": None, "answered": False},
    ]
    class_prior = [
        {"label": 1, "probability": 0.7, "prediction": 1, "answered": True},
        {"label": 0, "probability": 0.2, "prediction": 0, "answered": True},
    ]

    all_labelled = _all_labelled_scores(m6, class_prior)
    points, summary = risk_curve(all_labelled, seed=13, replicates=100)

    assert all(row["answered"] for row in all_labelled)
    assert all_labelled[1]["probability"] == 0.2
    assert points[-1]["curve_coverage"] == "1.00000000"
    assert summary["full_coverage_risk"] == summary["overall_error_rate"]


def test_predictor_eligibility_uses_tool_yaml_scope():
    tools = registry.load_all(REPO_ROOT / "tools")
    missense_scope = tools["dbnsfp_adapter"]["scope"]["predictors"][
        "dbnsfp_sift_score"
    ]
    cadd_scope = tools["cadd"]["scope"]["predictors"]["cadd_raw"]
    dbsc_scope = tools["dbscsnv"]["scope"]["predictors"]["dbscsnv_ada"]
    snv = {
        "VariationID": "1",
        "ref": "A",
        "alt": "C",
        "router_class": "missense",
    }

    assert scope_eligible(snv, missense_scope)
    assert scope_eligible(snv, cadd_scope)
    assert not scope_eligible(snv, dbsc_scope, {"dbscsnv_table": {}})

    missense_scope["router_classes"] = ["intronic"]
    assert not scope_eligible(snv, missense_scope)


def test_synopsis_table_contains_project_baselines_targets_and_status_rules():
    text = (REPO_ROOT / "docs" / "synopsis_table_8_1.md").read_text(
        encoding="utf-8"
    )
    assert "99 of 8,755 (1.13%)" in text
    assert "95% on every estimate" in text
    assert "Rows 1, 2, 4, 5, and 6" in text


def test_generated_reports_define_both_aurcs_and_all_labelled_mcc():
    cohort = (REPO_ROOT / "reports" / "cohort_chr22.html").read_text(
        encoding="utf-8"
    )
    targets = (REPO_ROOT / "reports" / "synopsis_targets_table.md").read_text(
        encoding="utf-8"
    )

    assert "AURC = sum_i" in cohort
    assert "router-group TRAIN prevalence" in cohort
    assert "covered-set" in targets
    assert "all-labelled AURC" in targets
    assert "M6 (iii) scored-only MCC" in targets
    assert "class-only scored-only MCC" in targets
