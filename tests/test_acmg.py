import numpy as np

from core.m5_model import _prior_only_groups
from tools.acmg.run import (
    _m6_probabilities,
    review_reasons,
    score_variant,
)


CONFIG = {
    "population_af_fields": ["AF_EXAC", "AF_TGP", "AF_ESP"],
    "points": {
        "very_strong": 8,
        "strong": 4,
        "moderate": 2,
        "supporting": 1,
        "standalone_benign": -8,
        "strong_benign": -4,
        "moderate_benign": -2,
        "supporting_benign": -1,
    },
    "tier_names": {
        "pathogenic": "Pathogenic",
        "likely_pathogenic": "Likely pathogenic",
        "vus": "VUS",
        "likely_benign": "Likely benign",
        "benign": "Benign",
    },
    "tier_thresholds": {
        "pathogenic_min": 10,
        "likely_pathogenic_min": 6,
        "likely_pathogenic_max": 9,
        "vus_min": 0,
        "vus_max": 5,
        "likely_benign_min": -6,
        "likely_benign_max": -1,
        "benign_max": -7,
        "boundaries": [10, 6, 0, -1, -6, -7],
    },
    "pvs1": {
        "very_strong_impact": "HIGH",
        "very_strong_consequences": ["stop_gained", "frameshift_variant"],
        "strong_consequences": ["splice_acceptor_variant", "splice_donor_variant"],
        "label": "auto, not gene-checked",
        "sensitivity_cap_points": 4,
    },
    "population_evidence": {
        "pm2_rare_af_max": 0.0001,
        "ba1_af_min_exclusive": 0.05,
        "ba1_force_benign": True,
        "bs1_af_min_exclusive": 0.01,
    },
    "computational": {
        "lr_thresholds": {"supporting": 2.08, "moderate": 4.33, "strong": 18.7},
        "strength_order": ["supporting", "moderate", "strong"],
        "cap_strength": "moderate",
    },
    "review": {"boundary_distance_points": 1},
}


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
