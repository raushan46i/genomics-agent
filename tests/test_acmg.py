import re
from pathlib import Path

import numpy as np
import yaml

from core.m5_model import _prior_only_groups
from tools.acmg.run import (
    _m6_probabilities,
    build_review_queue,
    confidence_label,
    review_reasons,
    score_variant,
)
from tools.report.run import render_cohort_report, render_variant_page


REPO_ROOT = Path(__file__).resolve().parents[1]
CONFIG = yaml.safe_load((REPO_ROOT / "config.yaml").read_text())["acmg"]


def _row(variation_id="1", alt="A"):
    return {
        "VariationID": variation_id,
        "alt": alt,
        "clinvar_review": "Pathogenic",
        "label_strict": "1",
    }


def test_prior_only_groups_are_excluded_from_m6_probability_scoring():
    rows = [
        {
            "VariationID": f"syn-{index}",
            "router_class": "synonymous",
            "split": "train",
            "label_broad": str(int(index == 0)),
            "cal_revel": "0.9",
        }
        for index in range(10)
    ]
    rows.extend(
        {
            "VariationID": f"mis-{index}",
            "router_class": "missense",
            "split": "train",
            "label_broad": str(int(index < 30)),
            "cal_revel": "0.9",
        }
        for index in range(40)
    )

    class Estimator:
        def predict_proba(self, features):
            return np.tile([0.1, 0.9], (len(features), 1))

    class Isotonic:
        def predict(self, probabilities):
            return probabilities

    artifact = {
        "router_categories": ["missense"],
        "predictor_names": ["revel"],
        "include_router": True,
        "feature_columns": ["cal_revel", "missing_revel", "router_group"],
        "estimator": Estimator(),
        "isotonic": Isotonic(),
    }
    probabilities, _prevalence, fitted, prior_only, _predictors = _m6_probabilities(
        rows, artifact
    )

    assert fitted == {"missense"}
    assert prior_only == {"synonymous"}
    assert not any(key.startswith("syn-") for key in probabilities)
    assert _prior_only_groups(rows, ["synonymous", "missense"]) == {"synonymous"}


def test_empty_alt_has_no_tier_and_is_reviewed():
    result = score_variant(
        _row(alt=""),
        {"consequences": set(), "impacts": set()},
        {},
        None,
        False,
        0.5,
        CONFIG,
    )

    assert result["total_points"] is None
    assert result["tier"] == ""
    assert review_reasons(None, [], False, True, True, CONFIG) == [
        "no_predictor_score",
        "prior_only_group",
        "no_alt",
    ]


def test_population_af_uses_highest_value_and_ba1_forces_benign():
    result = score_variant(
        _row(),
        {"consequences": set(), "impacts": set()},
        {"AF_EXAC": "0.06", "AF_TGP": "0.02", "AF_ESP": "0.01"},
        None,
        False,
        0.5,
        CONFIG,
    )

    assert result["highest_af"] == 0.06
    assert result["total_points"] == -8
    assert result["tier"] == "Benign"
    assert result["ba1_forces_benign"] is True


def test_gnomad_population_af_takes_priority_over_clinvar_info():
    result = score_variant(
        _row(),
        {"consequences": set(), "impacts": set()},
        {"AF_EXAC": "0.06", "AF_TGP": "0.02", "AF_ESP": "0.01"},
        None,
        False,
        0.5,
        CONFIG,
        gnomad_row={
            "gnomad_exomes_found": "1",
            "gnomad_exomes_AF_grpmax": "0.00005",
            "gnomad_genomes_found": "1",
            "gnomad_genomes_AF_grpmax": "0.00006",
        },
    )

    assert result["highest_af"] == 0.00006
    assert result["af_source"] == CONFIG["population_frequency"]["source_labels"]["gnomad"]
    assert [item["code"] for item in result["evidence_items"]] == ["PM2"]


def test_gnomad_entry_without_af_does_not_fall_back_to_clinvar_info():
    result = score_variant(
        _row(),
        {"consequences": set(), "impacts": set()},
        {"AF_EXAC": "0.06", "AF_TGP": None, "AF_ESP": None},
        None,
        False,
        0.5,
        CONFIG,
        gnomad_row={
            "gnomad_exomes_found": "1",
            "gnomad_exomes_AF_grpmax": "",
            "gnomad_genomes_found": "0",
            "gnomad_genomes_AF_grpmax": "",
        },
    )

    assert result["highest_af"] is None
    assert result["af_source"] == CONFIG["population_frequency"]["source_labels"]["gnomad_missing_af"]
    assert [item["code"] for item in result["evidence_items"]] == ["PM2"]


def test_clinvar_info_is_used_when_no_gnomad_allele_entry_exists():
    result = score_variant(
        _row(),
        {"consequences": set(), "impacts": set()},
        {"AF_EXAC": "0.06", "AF_TGP": "0.02", "AF_ESP": "0.01"},
        None,
        False,
        0.5,
        CONFIG,
        gnomad_row={
            "gnomad_exomes_found": "0",
            "gnomad_exomes_AF_grpmax": "",
            "gnomad_genomes_found": "0",
            "gnomad_genomes_AF_grpmax": "",
        },
    )

    assert result["highest_af"] == 0.06
    assert result["af_source"] == CONFIG["population_frequency"]["source_labels"]["clinvar_info"]
    assert [item["code"] for item in result["evidence_items"]] == ["BA1"]


def test_pvs1_sensitivity_caps_points_and_marks_automatic_calls():
    arguments = (
        _row(),
        {
            "consequences": {"stop_gained"},
            "impacts": {"HIGH"},
        },
        {},
        None,
        False,
        0.5,
    )
    default = score_variant(*arguments, CONFIG)
    capped = score_variant(
        *arguments,
        CONFIG,
        pvs1_cap_points=CONFIG["pvs1"]["sensitivity_cap_points"],
    )

    assert default["tier"] == "Likely pathogenic"
    assert capped["tier"] == "VUS"
    assert "auto, not gene-checked" in default["pvs1_annotation"]


def test_clinvar_assertion_fields_do_not_change_evidence():
    base_info = {
        "AF_EXAC": "0.00001",
        "AF_TGP": None,
        "AF_ESP": None,
    }
    assertion_info = {
        **base_info,
        "CLNSIG": "Pathogenic",
        "CLNREVSTAT": "multiple_submitters",
        "PP5": "1",
        "BP6": "1",
    }
    effects = {"consequences": set(), "impacts": set()}
    baseline = score_variant(_row(), effects, base_info, 0.9, True, 0.5, CONFIG)
    with_assertions = score_variant(
        _row(), effects, assertion_info, 0.9, True, 0.5, CONFIG
    )

    assert with_assertions == baseline


def test_review_queue_only_contains_configured_priority_rules_in_priority_order():
    priority_config = CONFIG["review"]["priority_queue"]
    boundary_rule = priority_config["criteria"][
        "tier_boundary_multiple_evidence_codes"
    ]
    boundary = CONFIG["tier_thresholds"][boundary_rule["threshold_keys"][0]]
    rows = [
        {
            "VariationID": "30",
            "model_group": "missense",
            "split": "test",
            "total_points": "2",
            "tier": "VUS",
            "confidence": "medium",
            "flags": "computational_conflict",
            "evidence": "PP3:2:computational|BS1:-4:population",
        },
        {
            "VariationID": "20",
            "model_group": "loss_of_function",
            "split": "test",
            "total_points": "-4",
            "tier": "Likely benign",
            "confidence": "medium",
            "flags": "",
            "evidence": "BS1:-4:population",
        },
        {
            "VariationID": "10",
            "model_group": "missense",
            "split": "test",
            "total_points": str(boundary),
            "tier": "Pathogenic",
            "confidence": "high",
            "flags": "near_tier_boundary",
            "evidence": "PVS1:8:functional|PM2:1:population",
        },
        {
            "VariationID": "5",
            "model_group": "missense",
            "split": "test",
            "total_points": str(boundary),
            "tier": "Pathogenic",
            "confidence": "medium",
            "flags": "near_tier_boundary",
            "evidence": "PVS1:8:functional",
        },
    ]

    queue = build_review_queue(rows, CONFIG)

    assert [row["VariationID"] for row in queue] == ["30", "20", "10"]
    assert [row["priority"] for row in queue] == [
        priority_config["labels"][reason]
        for reason in priority_config["order"]
    ]
    assert queue[0]["priority_reasons"] == "computational_conflict"


def test_confidence_uses_priorities_and_independent_evidence_types():
    high_evidence = [
        {"code": "PVS1", "points": 8},
        {"code": "PM2", "points": 1},
    ]
    assert confidence_label(high_evidence, [], CONFIG) == "high"
    assert confidence_label(high_evidence, ["no_predictor_score"], CONFIG) == "low"
    assert confidence_label([{"code": "PVS1", "points": 8}], [], CONFIG) == "medium"


def test_computational_conflict_uses_configured_opposing_evidence_pairs():
    pp3_bs1 = review_reasons(
        2,
        [{"code": "PP3"}, {"code": "BS1"}],
        True,
        False,
        False,
        CONFIG,
    )
    bp4_pm2 = review_reasons(
        2,
        [{"code": "BP4"}, {"code": "PM2"}],
        True,
        False,
        False,
        CONFIG,
    )

    assert "computational_conflict" in pp3_bs1
    assert "computational_conflict" not in bp4_pm2


def test_variant_report_includes_the_configured_disclaimer():
    full_config = yaml.safe_load((REPO_ROOT / "config.yaml").read_text())
    acmg_row = {
        "VariationID": "1",
        "chrom": "22",
        "pos": "1",
        "ref": "A",
        "alt": "C",
        "tier": "VUS",
        "total_points": "1",
        "flags": "",
        "confidence": "medium",
        "evidence": "PM2:1:rare population AF",
        "AF_EXAC": "",
        "AF_TGP": "",
        "AF_ESP": "",
        "AF_max": "",
    }
    feature_row = {
        "router_class": "missense",
        "alt": "C",
    }

    page = render_variant_page(acmg_row, feature_row, "GENE", full_config)

    assert full_config["report"]["disclaimer"] in page


def test_cohort_template_has_no_hard_coded_numbers():
    template = (
        REPO_ROOT / "tools" / "report" / "templates" / "cohort.html"
    ).read_text(encoding="utf-8")

    text_content = re.sub(r"<[^>]*>", "", template)
    assert re.search(r"\d", text_content) is None


def test_cohort_report_has_reproducible_coverage_and_acmg_sections():
    full_config = yaml.safe_load((REPO_ROOT / "config.yaml").read_text())
    acmg_rows = [
        {
            "tier": "VUS",
            "split": "train",
            "predictor_score_available": "1",
            "M6_without_ClinVar_probability": "0.5",
        },
        {
            "tier": "Likely benign",
            "split": "test",
            "predictor_score_available": "0",
            "M6_without_ClinVar_probability": "",
        },
    ]
    feature_rows = [
        {"router_class": "missense", "split": "train"},
        {"router_class": "splice_altering", "split": "test"},
    ]

    report = render_cohort_report(acmg_rows, feature_rows, full_config, "22")

    assert "All records" in report
    assert "Test split only" in report
    assert "training records (in-sample) and is not for evaluation" in report
    assert "The weighted baselines are in that report" in report
    assert "Within loss_of_function" in report
    assert "Pathogenic/Likely pathogenic ACMG calls" in report
    assert "ACMG is not consistently better than the class-only baseline" in report
    assert "PM2 absent-AF usage" in report
    assert "High-priority review queue" in report
    assert "not significantly different by the reported intervals" in report
    assert "do not include a direct pairwise significance test" in report
    assert "0.9705-0.9764" not in report
