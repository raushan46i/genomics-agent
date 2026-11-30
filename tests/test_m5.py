from core.m5_model import fit_and_evaluate


def _row(variation_id, split, label, score, router_class="missense"):
    return {
        "VariationID": str(variation_id),
        "split": split,
        "label_broad": str(label),
        "router_class": router_class,
        "dbnsfp_sift_score": str(score),
    }


def test_m5_fits_group_calibration_on_train_and_reverses_sift_direction():
    rows = []
    for index in range(120):
        label = int(index < 60)
        score = 0.1 + (index % 60) / 100 if label else 0.8 + (index % 60) / 100
        rows.append(_row(index + 1, "train", label, score))
    for index in range(40):
        rows.append(
            _row(index + 1000, "train", int(index < 20), index / 40, "inframe_indel")
        )
    rows.extend(
        [
            _row(2001, "test", 1, 0.1),
            _row(2002, "test", 0, 0.95),
        ]
    )

    result = fit_and_evaluate(rows, bootstrap_replicates=10)
    calibrated = {
        row["VariationID"]: row["cal_sift"] for row in result["feature_rows"]
    }
    assert float(calibrated["2001"]) > float(calibrated["2002"])

    statuses = {
        (row["model_group"], row["predictor"]): row
        for row in result["calibration_status"]
    }
    assert statuses[("missense", "sift")]["labelled_train_scored"] == "120"
    assert statuses[("missense", "sift")]["status"] == "fit"
    assert statuses[("other", "sift")]["labelled_train_scored"] == "40"
    assert statuses[("other", "sift")]["status"] == "skipped_lt100"


def test_m5_no_clinvar_ensemble_excludes_clinpred_and_alphamissense():
    rows = []
    for index in range(120):
        row = _row(index + 1, "train", int(index % 2 == 0), index / 120)
        row.update(
            {
                "dbnsfp_cadd_raw": str(index / 10),
                "dbnsfp_cadd_phred": str(index / 5),
                "cadd_raw": str(index / 8),
                "cadd_phred": str(index / 4),
            }
        )
        rows.append(row)

    result = fit_and_evaluate(rows, bootstrap_replicates=2)
    directions = {
        row["predictor"]: row for row in result["direction_rows"]
    }
    assert directions["clinpred"]["ensemble_no_clinvar"] == "excluded"
    assert directions["alphamissense"]["ensemble_no_clinvar"] == "excluded"
    assert directions["sift"]["ensemble_no_clinvar"] == "included"
    assert directions["dbnsfp_cadd_raw"]["ensemble_all"] == "duplicate_method_channel"
    assert result["feature_rows"][0]["cal_dbnsfp_cadd_raw"]
    assert result["feature_rows"][0]["cal_cadd_raw"]
