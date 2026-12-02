from __future__ import annotations

import csv
import gzip
import math
import sys
from collections import Counter
from pathlib import Path
from urllib.parse import unquote

import joblib
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.m5_model import (  # noqa: E402
    PREDICTORS,
    _number,
    _prior_only_groups,
    _stable_seed,
    model_group,
    raw_score,
)
from core.m6_model import _features  # noqa: E402
from tools._resource_common import write_tsv  # noqa: E402


ACMG_COLUMNS = (
    "VariationID",
    "chrom",
    "pos",
    "ref",
    "alt",
    "model_group",
    "split",
    "label_broad",
    "AF_EXAC",
    "AF_TGP",
    "AF_ESP",
    "gnomad_exomes_found",
    "gnomad_exomes_AF",
    "gnomad_exomes_grpmax",
    "gnomad_exomes_AF_grpmax",
    "gnomad_exomes_nhomalt",
    "gnomad_exomes_FILTER",
    "gnomad_genomes_found",
    "gnomad_genomes_AF",
    "gnomad_genomes_grpmax",
    "gnomad_genomes_AF_grpmax",
    "gnomad_genomes_nhomalt",
    "gnomad_genomes_FILTER",
    "population_AF_source",
    "AF_max",
    "predictor_score_available",
    "M6_model_score_available",
    "M6_without_ClinVar_probability",
    "train_prevalence",
    "likelihood_ratio",
    "evidence",
    "evidence_points",
    "total_points",
    "tier",
    "BA1_forces_benign",
    "PVS1_annotation",
    "flags",
    "confidence",
)
REVIEW_COLUMNS = (
    "VariationID",
    "priority",
    "priority_reasons",
    "model_group",
    "split",
    "total_points",
    "tier",
    "confidence",
    "flags",
    "evidence",
)


def _read_tsv(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"TSV has no header: {path}")
        return list(reader)


def _parse_info(text: str) -> dict[str, str | None]:
    result: dict[str, str | None] = {}
    for item in text.split(";"):
        if not item:
            continue
        key, separator, value = item.partition("=")
        result[key] = value if separator else None
    return result


def _parse_af_values(
    raw: str | None,
    variation_id: str,
    field: str,
) -> list[float]:
    if raw is None or raw in {"", "."}:
        return []
    values = []
    for item in raw.split(","):
        if item in {"", "."}:
            continue
        try:
            value = float(item)
        except ValueError as exc:
            raise ValueError(
                f"Invalid {field} allele frequency for VariationID {variation_id}: {raw}"
            ) from exc
        if not math.isfinite(value) or not 0.0 <= value <= 1.0:
            raise ValueError(
                f"Invalid {field} allele frequency for VariationID {variation_id}: {raw}"
            )
        values.append(value)
    return values


def read_population_frequencies(
    path: str | Path,
    af_fields: list[str],
) -> tuple[dict[str, dict[str, float]], dict[str, int]]:
    vcf_path = Path(path)
    with vcf_path.open("rb") as probe:
        opener = gzip.open if probe.read(2) == b"\x1f\x8b" else open
    values_by_id: dict[str, dict[str, float]] = {}
    field_ids = {field: set() for field in af_fields}
    with opener(vcf_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed population VCF record: {line.rstrip()}")
            variation_id = fields[2]
            if variation_id in {"", "."}:
                continue
            if variation_id in values_by_id:
                raise ValueError(f"Duplicate VariationID in population VCF: {variation_id}")
            info = _parse_info(fields[7])
            record_values: dict[str, float] = {}
            for af_field in af_fields:
                values = _parse_af_values(info.get(af_field), variation_id, af_field)
                if values:
                    record_values[af_field] = max(values)
                    field_ids[af_field].add(variation_id)
            values_by_id[variation_id] = record_values
    return values_by_id, {field: len(ids) for field, ids in field_ids.items()}


def read_snpeff_effects(path: str | Path) -> dict[str, dict[str, set[str]]]:
    vcf_path = Path(path)
    with vcf_path.open("rb") as probe:
        opener = gzip.open if probe.read(2) == b"\x1f\x8b" else open
    effects: dict[str, dict[str, set[str]]] = {}
    with opener(vcf_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed SnpEff VCF record: {line.rstrip()}")
            variation_id = fields[2]
            if variation_id in {"", "."}:
                raise ValueError(f"SnpEff VCF record has no VariationID: {line.rstrip()}")
            if variation_id in effects:
                raise ValueError(f"Duplicate VariationID in SnpEff VCF: {variation_id}")
            info = _parse_info(fields[7])
            consequences: set[str] = set()
            impacts: set[str] = set()
            for annotation in (info.get("ANN") or "").split(","):
                if not annotation:
                    continue
                parts = annotation.split("|")
                if len(parts) < 3:
                    raise ValueError(
                        f"Malformed SnpEff ANN for VariationID {variation_id}: {annotation}"
                    )
                consequences.update(
                    term for term in unquote(parts[1]).split("&") if term
                )
                if parts[2]:
                    impacts.add(parts[2])
            effects[variation_id] = {
                "consequences": consequences,
                "impacts": impacts,
            }
    return effects


def _highest_af(
    info: dict[str, str | None],
    variation_id: str,
    af_fields: list[str],
) -> tuple[dict[str, float], float | None]:
    values = {}
    for field in af_fields:
        parsed = _parse_af_values(info.get(field), variation_id, field)
        if parsed:
            values[field] = max(parsed)
    return values, max(values.values(), default=None)


def _select_population_af(
    info: dict[str, str | None],
    variation_id: str,
    gnomad_row: dict[str, str] | None,
    config: dict,
) -> tuple[dict[str, float], float | None, str]:
    settings = config["population_frequency"]
    clinvar_fields = settings["clinvar_info_fields"]
    clinvar_values, clinvar_af = _highest_af(info, variation_id, clinvar_fields)
    if gnomad_row is None:
        gnomad_row = {}
    found = any(
        gnomad_row.get(field) == "1"
        for field in settings["gnomad_found_fields"]
    )
    gnomad_values: dict[str, float] = {}
    for field in settings["gnomad_highest_af_fields"]:
        values = _parse_af_values(gnomad_row.get(field), variation_id, field)
        if values:
            gnomad_values[field] = max(values)
    if settings["gnomad_combine"] != "maximum":
        raise ValueError(
            f"Unsupported gnomAD AF combination rule: {settings['gnomad_combine']}"
        )
    gnomad_af = max(gnomad_values.values(), default=None)

    all_values = {**clinvar_values, **gnomad_values}
    for source in settings["source_priority"]:
        if source == "gnomad":
            if found:
                if gnomad_af is None:
                    return (
                        all_values,
                        None,
                        settings["source_labels"]["gnomad_missing_af"],
                    )
                return all_values, gnomad_af, settings["source_labels"]["gnomad"]
        elif source == "clinvar_info":
            if clinvar_af is not None:
                return all_values, clinvar_af, settings["source_labels"]["clinvar_info"]
        else:
            raise ValueError(f"Unknown population AF source in priority: {source}")
    return all_values, None, settings["source_labels"]["absent"]


def _tier_from_points(points: int, config: dict, force_benign: bool) -> str:
    names = config["tier_names"]
    thresholds = config["tier_thresholds"]
    if force_benign:
        return names["benign"]
    if points >= thresholds["pathogenic_min"]:
        return names["pathogenic"]
    if points >= thresholds["likely_pathogenic_min"]:
        return names["likely_pathogenic"]
    if points >= thresholds["vus_min"]:
        return names["vus"]
    if points >= thresholds["likely_benign_min"]:
        return names["likely_benign"]
    if points <= thresholds["benign_max"]:
        return names["benign"]
    raise ValueError(f"ACMG tier thresholds do not cover total points: {points}")


def _odds(probability: float) -> float:
    if probability <= 0.0:
        return 0.0
    if probability >= 1.0:
        return math.inf
    return probability / (1.0 - probability)


def _computational_strength(
    likelihood_ratio: float,
    is_pathogenic: bool,
    config: dict,
) -> str | None:
    thresholds = config["computational"]["lr_thresholds"]
    strength_order = config["computational"]["strength_order"]
    for strength in reversed(strength_order):
        threshold = thresholds[strength]
        if (
            likelihood_ratio > threshold
            if is_pathogenic
            else likelihood_ratio < 1.0 / threshold
        ):
            detected = strength
            cap = config["computational"]["cap_strength"]
            return strength_order[min(strength_order.index(detected), strength_order.index(cap))]
    return None


def score_variant(
    feature_row: dict[str, str],
    effects: dict[str, set[str]],
    info: dict[str, str | None],
    probability: float | None,
    has_model_score: bool,
    train_prevalence: float,
    config: dict,
    pvs1_cap_points: int | None = None,
    gnomad_row: dict[str, str] | None = None,
) -> dict[str, object]:
    variation_id = feature_row["VariationID"]
    af_values, highest_af, af_source = _select_population_af(
        info, variation_id, gnomad_row, config
    )
    if feature_row["alt"] in {"", "."}:
        return {
            "af_values": af_values,
            "highest_af": highest_af,
            "af_source": af_source,
            "gnomad_values": gnomad_row or {},
            "probability": None,
            "likelihood_ratio": None,
            "evidence_items": [],
            "total_points": None,
            "tier": "",
            "ba1_forces_benign": False,
            "pvs1_annotation": "",
        }

    evidence = []
    points = config["points"]
    pvs1 = config["pvs1"]
    consequences = effects.get("consequences", set())
    impacts = effects.get("impacts", set())
    pvs1_strength = None
    pvs1_detail = ""
    high_consequence = consequences.intersection(pvs1["very_strong_consequences"])
    splice_consequence = consequences.intersection(pvs1["strong_consequences"])
    if pvs1["very_strong_impact"] in impacts and high_consequence:
        pvs1_strength = "very_strong"
        pvs1_detail = ",".join(sorted(high_consequence))
    elif splice_consequence:
        pvs1_strength = "strong"
        pvs1_detail = ",".join(sorted(splice_consequence))
    pvs1_annotation = ""
    if pvs1_strength:
        pvs1_points = points[pvs1_strength]
        if pvs1_cap_points is not None:
            pvs1_points = min(pvs1_points, pvs1_cap_points)
        pvs1_annotation = (
            f"{pvs1_detail}; {pvs1['label']}"
        )
        evidence.append(
            {
                "code": "PVS1",
                "strength": pvs1_strength,
                "points": pvs1_points,
                "detail": pvs1_annotation,
            }
        )

    population = config["population_evidence"]
    ba1_forces_benign = False
    if highest_af is None or highest_af < population["pm2_rare_af_max"]:
        evidence.append(
            {
                "code": "PM2",
                "strength": "supporting",
                "points": points["supporting"],
                "detail": "highest available AF absent or below rare threshold",
            }
        )
    elif highest_af > population["ba1_af_min_exclusive"]:
        evidence.append(
            {
                "code": "BA1",
                "strength": "stand-alone benign",
                "points": points["standalone_benign"],
                "detail": "highest available AF exceeds the BA1 cutoff",
            }
        )
        ba1_forces_benign = population["ba1_force_benign"]
    elif highest_af > population["bs1_af_min_exclusive"]:
        evidence.append(
            {
                "code": "BS1",
                "strength": "strong benign",
                "points": points["strong_benign"],
                "detail": "highest available AF exceeds the BS1 cutoff",
            }
        )

    likelihood_ratio = None
    if probability is not None and has_model_score:
        if not 0.0 <= probability <= 1.0:
            raise ValueError(f"Invalid calibrated probability for {variation_id}: {probability}")
        if not 0.0 < train_prevalence < 1.0:
            raise ValueError(f"Invalid M6 training prevalence: {train_prevalence}")
        prevalence_odds = _odds(train_prevalence)
        likelihood_ratio = (
            _odds(probability) / prevalence_odds
            if prevalence_odds
            else math.inf
        )
        strength = _computational_strength(likelihood_ratio, True, config)
        if strength:
            evidence.append(
                {
                    "code": "PP3",
                    "strength": strength,
                    "points": points[strength],
                    "detail": "M6 model (iii) likelihood ratio supports pathogenicity",
                }
            )
        else:
            strength = _computational_strength(likelihood_ratio, False, config)
            if strength:
                evidence.append(
                    {
                        "code": "BP4",
                        "strength": strength,
                        "points": points[f"{strength}_benign"],
                        "detail": "M6 model (iii) inverse likelihood ratio supports benignity",
                    }
                )

    total_points = sum(int(item["points"]) for item in evidence)
    tier = _tier_from_points(total_points, config, ba1_forces_benign)
    return {
        "af_values": af_values,
        "highest_af": highest_af,
        "af_source": af_source,
        "gnomad_values": gnomad_row or {},
        "probability": probability if has_model_score else None,
        "likelihood_ratio": likelihood_ratio,
        "evidence_items": evidence,
        "total_points": total_points,
        "tier": tier,
        "ba1_forces_benign": ba1_forces_benign,
        "pvs1_annotation": pvs1_annotation,
    }


def review_reasons(
    total_points: int | None,
    evidence_items: list[dict[str, object]],
    has_predictor_score: bool,
    prior_only: bool,
    no_alt: bool,
    config: dict,
) -> list[str]:
    rules = config["review"]["flags"]
    reasons = []
    boundary_rule = rules["near_tier_boundary"]
    if boundary_rule["enabled"] and total_points is not None and any(
        abs(total_points - boundary) <= boundary_rule["distance_points"]
        for boundary in config["tier_thresholds"]["boundaries"]
    ):
        reasons.append("near_tier_boundary")
    evidence_codes = {item["code"] for item in evidence_items}
    conflict_rule = rules["computational_conflict"]
    has_conflict = any(
        computational_code in evidence_codes
        and evidence_codes.intersection(opposing_codes)
        for computational_code, opposing_codes in conflict_rule["opposing_codes"].items()
    )
    if conflict_rule["enabled"] and has_conflict:
        reasons.append("computational_conflict")
    if rules["no_predictor_score"]["enabled"] and not has_predictor_score:
        reasons.append("no_predictor_score")
    if rules["prior_only_group"]["enabled"] and prior_only:
        reasons.append("prior_only_group")
    if rules["no_alt"]["enabled"] and no_alt:
        reasons.append("no_alt")
    return reasons


def confidence_label(
    evidence_items: list[dict[str, object]],
    flags: list[str],
    config: dict,
) -> str:
    settings = config["review"]["confidence"]
    if set(flags).intersection(settings["low_flag_reasons"]):
        return "low"
    evidence_types = settings["evidence_types"]
    directions = settings["evidence_directions"]
    supporting_types: dict[str, set[str]] = {}
    for item in evidence_items:
        code = str(item["code"])
        direction = directions.get(code)
        evidence_type = evidence_types.get(code)
        if direction and evidence_type:
            supporting_types.setdefault(direction, set()).add(evidence_type)
    if any(
        len(types) >= settings["high_min_independent_types"]
        for types in supporting_types.values()
    ):
        return "high"
    return "medium"


def _parse_evidence_items(text: str) -> list[dict[str, object]]:
    items = []
    for encoded in text.split("|"):
        if not encoded:
            continue
        code, separator, remainder = encoded.partition(":")
        points, separator, detail = remainder.partition(":")
        if not separator:
            raise ValueError(f"Malformed ACMG evidence item: {encoded}")
        items.append({"code": code, "points": int(points), "detail": detail})
    return items


def _priority_reasons(
    row: dict[str, str],
    evidence_items: list[dict[str, object]],
    config: dict,
) -> list[str]:
    settings = config["review"]["priority_queue"]
    codes = {str(item["code"]) for item in evidence_items}
    reasons = []
    for reason in settings["order"]:
        criteria = settings["criteria"][reason]
        kind = criteria["type"]
        if kind == "flag_present":
            flags = set(filter(None, row["flags"].split("|")))
            matches = criteria["flag"] in flags
        elif kind == "group_with_evidence":
            matches = (
                row["model_group"] == criteria["model_group"]
                and bool(codes.intersection(criteria["evidence_codes"]))
            )
        elif kind == "points_near_threshold":
            points = _number(row.get("total_points"))
            threshold_values = [
                config["tier_thresholds"][key]
                for key in criteria["threshold_keys"]
            ]
            matches = (
                points is not None
                and len(codes) >= criteria["minimum_evidence_codes"]
                and any(
                    abs(points - threshold) <= criteria["distance_points"]
                    for threshold in threshold_values
                )
            )
        else:
            raise ValueError(f"Unknown review priority rule type: {kind}")
        if matches:
            reasons.append(reason)
    return reasons


def _variation_id_sort_key(variation_id: str) -> tuple[int, int | str]:
    if variation_id.isdigit():
        return 0, int(variation_id)
    return 1, variation_id


def build_review_queue(
    acmg_rows: list[dict[str, str]],
    config: dict,
) -> list[dict[str, str]]:
    settings = config["review"]["priority_queue"]
    ranked = []
    for row in acmg_rows:
        evidence_items = _parse_evidence_items(row["evidence"])
        reasons = _priority_reasons(row, evidence_items, config)
        if not reasons:
            continue
        first_reason = reasons[0]
        priority = settings["labels"][first_reason]
        ranked.append(
            (
                settings["order"].index(first_reason),
                _variation_id_sort_key(row["VariationID"]),
                {
                    "VariationID": row["VariationID"],
                    "priority": priority,
                    "priority_reasons": "|".join(reasons),
                    "model_group": row["model_group"],
                    "split": row["split"],
                    "total_points": row["total_points"],
                    "tier": row["tier"],
                    "confidence": row["confidence"],
                    "flags": row["flags"],
                    "evidence": row["evidence"],
                },
            )
        )
    ranked.sort(key=lambda item: (item[0], item[1]))
    return [item[2] for item in ranked]


def _m6_probabilities(
    rows: list[dict[str, str]],
    artifact: dict,
) -> tuple[dict[str, float], float, set[str], set[str], set[str]]:
    fitted_groups = set(artifact.get("router_categories") or [])
    train_groups = list(
        dict.fromkeys(
            model_group(row["router_class"])
            for row in rows
            if row["split"] == "train"
            and row["label_broad"] in {"0", "1"}
            and row["router_class"]
        )
    )
    prior_only_groups = _prior_only_groups(rows, train_groups)
    model_train = [
        row
        for row in rows
        if row["split"] == "train"
        and row["label_broad"] in {"0", "1"}
        and model_group(row["router_class"]) in fitted_groups
        and model_group(row["router_class"]) not in prior_only_groups
    ]
    if not model_train:
        raise ValueError("No TRAIN records match the saved M6 model groups")
    train_prevalence = sum(row["label_broad"] == "1" for row in model_train) / len(model_train)
    predictor_names = set(artifact["predictor_names"])
    has_model_score = {
        row["VariationID"]: any(
            _number(row.get(f"cal_{predictor.name}")) is not None
            for predictor in PREDICTORS
            if predictor.name in predictor_names
        )
        for row in rows
    }
    scored_indices = [
        index
        for index, row in enumerate(rows)
        if model_group(row["router_class"]) in fitted_groups
        and model_group(row["router_class"]) not in prior_only_groups
        and has_model_score[row["VariationID"]]
    ]
    probabilities = {}
    if scored_indices:
        features = _features(
            rows,
            predictor_names,
            bool(artifact["include_router"]),
            artifact.get("router_categories"),
        ).reindex(columns=artifact["feature_columns"])
        raw_probabilities = artifact["estimator"].predict_proba(
            features.iloc[scored_indices]
        )[:, 1]
        calibrated = artifact["isotonic"].predict(raw_probabilities)
        probabilities = {
            rows[index]["VariationID"]: float(probability)
            for index, probability in zip(scored_indices, calibrated)
        }
    return probabilities, train_prevalence, fitted_groups, prior_only_groups, set(predictor_names)


def _stratified_resamples(
    records: list[dict[str, object]],
    seed: int,
    replicates: int,
):
    class_indices = [
        [index for index, record in enumerate(records) if int(record["label"]) == label]
        for label in (0, 1)
    ]
    rng = np.random.default_rng(seed)
    for _ in range(replicates):
        if all(class_indices):
            indices = np.concatenate(
                [
                    rng.choice(group, size=len(group), replace=True)
                    for group in class_indices
                ]
            )
        elif records:
            indices = rng.choice(len(records), size=len(records), replace=True)
        else:
            yield []
            continue
        yield [records[int(index)] for index in indices]


def _percentile_ci(values: list[float]) -> str:
    if not values:
        return "NA"
    values.sort()
    low = values[int(0.025 * (len(values) - 1))]
    high = values[int(0.975 * (len(values) - 1))]
    return f"[{low:.4f}, {high:.4f}]"


def _tier_counts(
    records: list[dict[str, object]],
    config: dict,
    seed: int,
) -> list[dict[str, str]]:
    names = config["tier_names"]
    categories = [names[key] for key in ("pathogenic", "likely_pathogenic", "vus", "likely_benign", "benign")]
    categories.append("No tier")
    samples = list(
        _stratified_resamples(
            records, seed, config["bootstrap"]["replicates"]
        )
    )
    result = []
    for category in categories:
        count = sum(record["tier"] == category for record in records)
        values = [
            float(sum(record["tier"] == category for record in sample))
            for sample in samples
        ]
        result.append(
            {
                "tier": category,
                "count": str(count),
                "ci95": _percentile_ci(values),
            }
        )
    return result


def _non_vus(record: dict[str, object], config: dict) -> bool:
    return record["tier"] in {
        config["tier_names"]["pathogenic"],
        config["tier_names"]["likely_pathogenic"],
        config["tier_names"]["likely_benign"],
        config["tier_names"]["benign"],
    }


def _binary_prediction(tier: str, config: dict) -> int:
    return int(
        tier in {
            config["tier_names"]["pathogenic"],
            config["tier_names"]["likely_pathogenic"],
        }
    )


def _classification_metrics(
    records: list[dict[str, object]],
    predictions: dict[str, int],
    seed: int,
    replicates: int,
) -> dict[str, str]:
    eligible = [record for record in records if record["eligible"]]
    def values(selected_records: list[dict[str, object]]) -> tuple[float | None, float | None, float | None]:
        selected = [record for record in selected_records if record["eligible"]]
        if not selected:
            return None, None, None
        y = [int(record["label"]) for record in selected]
        pred = [predictions[str(record["VariationID"])] for record in selected]
        accuracy = sum(a == b for a, b in zip(y, pred)) / len(y)
        tp = sum(a == 1 and b == 1 for a, b in zip(y, pred))
        tn = sum(a == 0 and b == 0 for a, b in zip(y, pred))
        positives = sum(a == 1 for a in y)
        negatives = sum(a == 0 for a in y)
        sensitivity = tp / positives if positives else None
        specificity = tn / negatives if negatives else None
        return accuracy, sensitivity, specificity

    point = values(eligible)
    intervals: dict[str, list[float]] = {
        "accuracy": [],
        "sensitivity": [],
        "specificity": [],
    }
    for sample in _stratified_resamples(eligible, seed, replicates):
        sample_values = values(sample)
        for metric, value in zip(intervals, sample_values):
            if value is not None:
                intervals[metric].append(value)
    return {
        "evaluated": str(len(eligible)),
        "accuracy": "NA" if point[0] is None else f"{point[0]:.4f}",
        "accuracy_ci95": _percentile_ci(intervals["accuracy"]),
        "sensitivity": "NA" if point[1] is None else f"{point[1]:.4f}",
        "sensitivity_ci95": _percentile_ci(intervals["sensitivity"]),
        "specificity": "NA" if point[2] is None else f"{point[2]:.4f}",
        "specificity_ci95": _percentile_ci(intervals["specificity"]),
    }


def _coverage(records: list[dict[str, object]], config: dict, seed: int) -> dict[str, str]:
    replicates = config["bootstrap"]["replicates"]
    total = len(records)
    covered = sum(_non_vus(record, config) for record in records)
    values = [
        sum(_non_vus(record, config) for record in sample) / len(sample)
        if sample
        else 0.0
        for sample in _stratified_resamples(records, seed, replicates)
    ]
    return {
        "records": str(total),
        "non_vus": str(covered),
        "coverage_pct": f"{100 * covered / total:.4f}" if total else "NA",
        "coverage_ci95": (
            "NA"
            if not values
            else _percentile_ci([value * 100 for value in values]) + "%"
        ),
    }


def _group_evaluation(
    test_records: list[dict[str, object]],
    groups: list[str],
    class_predictions: dict[str, int],
    config: dict,
    prior_only_groups: set[str],
) -> list[dict[str, str]]:
    result = []
    for group in groups:
        members = [record for record in test_records if record["model_group"] == group]
        pathogenic = sum(int(record["label"]) == 1 for record in members)
        benign = len(members) - pathogenic
        minority = min(pathogenic, benign)
        acmg_calls = {
            str(record["VariationID"]): _binary_prediction(record["tier"], config)
            for record in members
            if _non_vus(record, config)
        }
        selected = [
            {**record, "eligible": _non_vus(record, config)}
            for record in members
        ]
        if minority < config["evaluation"]["min_test_minority_records"]:
            status = "n too small" + (
                "; prior-only" if group in prior_only_groups else ""
            )
        elif group in prior_only_groups:
            status = "prior-only; counts only"
        else:
            status = "evaluated"
        row = {
            "model_group": group,
            "pathogenic": str(pathogenic),
            "benign": str(benign),
            "minority_label_records": str(minority),
            "non_vus_calls": str(sum(_non_vus(record, config) for record in members)),
            "status": status,
            "acmg_accuracy": "",
            "acmg_accuracy_ci95": "",
            "acmg_sensitivity": "",
            "acmg_sensitivity_ci95": "",
            "acmg_specificity": "",
            "acmg_specificity_ci95": "",
            "class_only_accuracy": "",
            "class_only_accuracy_ci95": "",
            "class_only_sensitivity": "",
            "class_only_sensitivity_ci95": "",
            "class_only_specificity": "",
            "class_only_specificity_ci95": "",
        }
        if status == "evaluated":
            seed = _stable_seed(
                config["bootstrap"]["seed"], f"acmg:group:{group}"
            )
            acmg_stats = _classification_metrics(
                selected, acmg_calls, seed, config["bootstrap"]["replicates"]
            )
            baseline_stats = _classification_metrics(
                selected,
                class_predictions,
                _stable_seed(seed, "class-only"),
                config["bootstrap"]["replicates"],
            )
            for metric in ("accuracy", "sensitivity", "specificity"):
                row[f"acmg_{metric}"] = acmg_stats[metric]
                row[f"acmg_{metric}_ci95"] = acmg_stats[f"{metric}_ci95"]
                row[f"class_only_{metric}"] = baseline_stats[metric]
                row[f"class_only_{metric}_ci95"] = baseline_stats[f"{metric}_ci95"]
        result.append(row)
    return result


def _sensitivity_comparison(
    default_records: list[dict[str, object]],
    capped_records: list[dict[str, object]],
    config: dict,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    replicate_count = config["bootstrap"]["replicates"]
    seed = config["bootstrap"]["seed"]
    names = config["tier_names"]
    tiers = [
        names[key]
        for key in (
            "pathogenic",
            "likely_pathogenic",
            "vus",
            "likely_benign",
            "benign",
        )
    ] + ["No tier"]
    default_by_id = {str(record["VariationID"]): record for record in default_records}
    capped_by_id = {str(record["VariationID"]): record for record in capped_records}
    default_count_samples = {tier: [] for tier in tiers}
    capped_count_samples = {tier: [] for tier in tiers}
    difference_samples = {tier: [] for tier in tiers}
    difference_accuracy_samples = []
    joined = [
        {
            "VariationID": key,
            "label": default_by_id[key]["label"],
            "default": default_by_id[key],
            "capped": capped_by_id[key],
        }
        for key in default_by_id
    ]
    default_predictions = {
        key: _binary_prediction(value["tier"], config)
        for key, value in default_by_id.items()
        if _non_vus(value, config)
    }
    capped_predictions = {
        key: _binary_prediction(value["tier"], config)
        for key, value in capped_by_id.items()
        if _non_vus(value, config)
    }

    def scenario_accuracy(sample, scenario, predictions):
        subset = [row for row in sample if _non_vus(row[scenario], config)]
        if not subset:
            return None
        return sum(
            int(row["label"]) == predictions[str(row["VariationID"])]
            for row in subset
        ) / len(subset)

    for sample in _stratified_resamples(joined, seed, replicate_count):
        default_counts = Counter(row["default"]["tier"] for row in sample)
        capped_counts = Counter(row["capped"]["tier"] for row in sample)
        for tier in tiers:
            default_count_samples[tier].append(float(default_counts[tier]))
            capped_count_samples[tier].append(float(capped_counts[tier]))
            difference_samples[tier].append(
                float(capped_counts[tier] - default_counts[tier])
            )
        default_accuracy = scenario_accuracy(
            sample, "default", default_predictions
        )
        capped_accuracy = scenario_accuracy(sample, "capped", capped_predictions)
        if default_accuracy is not None and capped_accuracy is not None:
            difference_accuracy_samples.append(capped_accuracy - default_accuracy)

    count_rows = []
    for tier in tiers:
        default_count = sum(record["tier"] == tier for record in default_records)
        capped_count = sum(record["tier"] == tier for record in capped_records)
        count_rows.append(
            {
                "tier": tier,
                "default_count": str(default_count),
                "default_ci95": _percentile_ci(default_count_samples[tier]),
                "capped_count": str(capped_count),
                "capped_ci95": _percentile_ci(capped_count_samples[tier]),
                "delta_capped_minus_default": str(capped_count - default_count),
                "delta_ci95": _percentile_ci(difference_samples[tier]),
            }
        )

    default_accuracy = _classification_metrics(
        [
            {**row, "eligible": _non_vus(row, config)}
            for row in default_records
        ],
        default_predictions,
        _stable_seed(seed, "sensitivity:default"),
        replicate_count,
    )
    capped_accuracy = _classification_metrics(
        [
            {**row, "eligible": _non_vus(row, config)}
            for row in capped_records
        ],
        capped_predictions,
        _stable_seed(seed, "sensitivity:capped"),
        replicate_count,
    )
    accuracy_delta = {
        "default": default_accuracy["accuracy"],
        "default_ci95": default_accuracy["accuracy_ci95"],
        "capped": capped_accuracy["accuracy"],
        "capped_ci95": capped_accuracy["accuracy_ci95"],
        "delta_capped_minus_default": (
            "NA"
            if default_accuracy["accuracy"] == "NA" or capped_accuracy["accuracy"] == "NA"
            else f"{float(capped_accuracy['accuracy']) - float(default_accuracy['accuracy']):.4f}"
        ),
        "delta_ci95": _percentile_ci(difference_accuracy_samples),
        "default_coverage": _coverage(
            default_records, config, _stable_seed(seed, "sensitivity:coverage:default")
        )["coverage_pct"],
        "capped_coverage": _coverage(
            capped_records, config, _stable_seed(seed, "sensitivity:coverage:capped")
        )["coverage_pct"],
    }
    return count_rows, accuracy_delta


def _write_rules_report(path: Path, config: dict) -> None:
    frequency = config["population_frequency"]
    af_fields = ", ".join(f"`{field}`" for field in frequency["clinvar_info_fields"])
    points = config["points"]
    population = config["population_evidence"]
    comp = config["computational"]
    tiers = config["tier_thresholds"]
    review = config["review"]
    queue = review["priority_queue"]
    boundary_rule = queue["criteria"]["tier_boundary_multiple_evidence_codes"]
    lines = [
        "# ACMG evidence rules",
        "",
        "This tool produces deterministic evidence calls from SnpEff annotations, population AF, "
        "the M6 (iii) calibrated probability, and router group. It does not use ClinVar assertion "
        "fields or assertion-derived evidence codes.",
        "",
        "## Tavtigian points and tiers",
        "",
        f"- Very strong: {points['very_strong']}; strong: {points['strong']}; "
        f"moderate: {points['moderate']}; supporting: {points['supporting']}.",
        f"- Stand-alone benign: {points['standalone_benign']}; strong benign: "
        f"{points['strong_benign']}; moderate benign: {points['moderate_benign']}; "
        f"supporting benign: {points['supporting_benign']}.",
        f"- Pathogenic: >= {tiers['pathogenic_min']}; likely pathogenic: "
        f"{tiers['likely_pathogenic_min']} to {tiers['likely_pathogenic_max']}; VUS: "
        f"{tiers['vus_min']} to {tiers['vus_max']}; likely benign: "
        f"{tiers['likely_benign_max']} to {tiers['likely_benign_min']}; "
        f"benign: <= {tiers['benign_max']}.",
        "",
        "## Evidence rules",
        "",
        f"- PVS1 very strong applies to SnpEff impact `{config['pvs1']['very_strong_impact']}` "
        f"with {', '.join(config['pvs1']['very_strong_consequences'])}; canonical splice "
        f"consequences {', '.join(config['pvs1']['strong_consequences'])} receive strong PVS1. "
        f"Every PVS1 annotation is `{config['pvs1']['label']}`. The sensitivity run caps PVS1 at "
        f"{config['pvs1']['sensitivity_cap_points']} points.",
        f"- PM2 is supporting when the selected AF is absent or the highest available AF is "
        f"strictly below {population['pm2_rare_af_max']}.",
        f"- BA1 applies when highest AF is strictly above {population['ba1_af_min_exclusive']}; "
        f"it contributes {points['standalone_benign']} and forces Benign. BS1 applies when AF is "
        f"strictly above {population['bs1_af_min_exclusive']} and contributes "
        f"{points['strong_benign']}. BA1 takes precedence over BS1.",
        "- AF source priority is gnomAD v4.1.1 `AF_grpmax` (the release's highest-population AF, "
        f"maximum across exomes and genomes), then the highest valid value among ClinVar INFO "
        f"{af_fields} only when no gnomAD allele entry exists. A gnomAD allele entry with missing "
        "AF does not fall back to ClinVar INFO. Missing AF is distinct from AF zero.",
        "- Absence from gnomAD means the variant was not observed in the queried release; it is "
        "not proof that the variant is rare in every population.",
        f"- M6 (iii) PP3/BP4 likelihood ratio is odds(p) / odds(training prevalence). "
        f"PP3 thresholds are >{comp['lr_thresholds']['supporting']} supporting, "
        f">{comp['lr_thresholds']['moderate']} moderate, and "
        f">{comp['lr_thresholds']['strong']} strong. BP4 uses the inverse thresholds. "
        f"Computational evidence is capped at {comp['cap_strength']}.",
        "- Computational evidence is omitted for prior-only groups, groups without a fitted M6 "
        "model, and records without any calibrated score used by M6 (iii).",
        "- M6 (iii) excludes ClinPred because its documentation states ClinVar was used as training "
        "data ([ClinPred, PubMed 30220433](https://pubmed.ncbi.nlm.nih.gov/30220433/)). It excludes "
        "AlphaMissense because the published scores were calibrated against a ClinVar validation set "
        "([AlphaMissense, Science](https://www.science.org/doi/10.1126/science.adg7492)).",
        "",
        "## Review queue",
        "",
        "The `flags` column in acmg_table.tsv retains all evidence-review flags. The review_queue.tsv "
        "contains only high-priority records.",
        f"- Confidence is low for configured low-confidence flags; high requires at least "
        f"{review['confidence']['high_min_independent_types']} independent evidence types agreeing. "
        "A single-code call is medium; conflicting or otherwise nonconcordant multi-code calls "
        "remain medium unless a low-confidence flag applies.",
        "- Computational-conflict flags use the configured opposing evidence pairs: "
        + "; ".join(
            f"{code} vs {', '.join(opposing)}"
            for code, opposing in review["flags"]["computational_conflict"][
                "opposing_codes"
            ].items()
        )
        + ".",
        f"- Priority rules, in order: computational conflict; "
        f"{queue['criteria']['loss_of_function_benign_evidence']['model_group']} with any of "
        f"{', '.join(queue['criteria']['loss_of_function_benign_evidence']['evidence_codes'])}; "
        f"or a call within {boundary_rule['distance_points']} point(s) of configured thresholds "
        f"{', '.join(str(tiers[key]) for key in boundary_rule['threshold_keys'])} with at least "
        f"{boundary_rule['minimum_evidence_codes']} evidence codes.",
        f"- Priority labels are {', '.join(queue['labels'][name] for name in queue['order'])}. "
        "Queue reasons can overlap; the queue is sorted by the highest configured priority, then "
        "VariationID.",
        "",
        "## Circular-evidence exclusion",
        "",
        "The scoring path reads gnomAD AF fields, ClinVar INFO AF fields, SnpEff ANN, feature-table "
        "predictor scores, and router group only. It does not use ClinVar clinical assertions, "
        "review status, PP5, or BP6.",
        "",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def _write_evaluation_report(
    path: Path,
    test_records: list[dict[str, object]],
    group_names: list[str],
    prior_only_groups: set[str],
    class_predictions: dict[str, int],
    field_counts: dict[str, int],
    af_unique_count: int,
    acmg_rows: list[dict[str, str]],
    review_rows: list[dict[str, str]],
    review_counts: Counter,
    sensitivity_counts: list[dict[str, str]],
    sensitivity_accuracy: dict[str, str],
    config: dict,
) -> None:
    seed = config["bootstrap"]["seed"]
    replicates = config["bootstrap"]["replicates"]
    names = config["tier_names"]
    tiers = _tier_counts(test_records, config, _stable_seed(seed, "acmg:tiers:overall"))
    coverage = _coverage(test_records, config, _stable_seed(seed, "acmg:coverage:overall"))
    predictor_scored = sum(bool(record["has_predictor_score"]) for record in test_records)
    m6_scored = sum(bool(record["has_m6_score"]) for record in test_records)
    non_vus_records = [
        {**record, "eligible": _non_vus(record, config)}
        for record in test_records
    ]
    acmg_predictions = {
        str(record["VariationID"]): _binary_prediction(record["tier"], config)
        for record in non_vus_records
        if record["eligible"]
    }
    acmg_metrics = _classification_metrics(
        non_vus_records,
        acmg_predictions,
        _stable_seed(seed, "acmg:metrics:overall"),
        replicates,
    )
    baseline_metrics = _classification_metrics(
        non_vus_records,
        class_predictions,
        _stable_seed(seed, "acmg:metrics:class-only"),
        replicates,
    )

    tier_group_rows = []
    for group in group_names:
        members = [record for record in test_records if record["model_group"] == group]
        group_counts = _tier_counts(
            members, config, _stable_seed(seed, f"acmg:tiers:{group}")
        )
        for count_row in group_counts:
            tier_group_rows.append(
                {
                    "model_group": group,
                    "pathogenic": str(sum(int(record["label"]) == 1 for record in members)),
                    "benign": str(sum(int(record["label"]) == 0 for record in members)),
                    **count_row,
                }
            )

    group_rows = _group_evaluation(
        test_records, group_names, class_predictions, config, prior_only_groups
    )

    lof_rows = [
        record for record in test_records if record["model_group"] == "loss_of_function"
    ]
    lof_split_rows = []
    for label, has_score in (("predictor score", True), ("no predictor score", False)):
        subset = [record for record in lof_rows if record["has_predictor_score"] is has_score]
        subset_counts = _tier_counts(
            subset, config, _stable_seed(seed, f"acmg:lof:{has_score}:tiers")
        )
        eligible_subset = [
            {**record, "eligible": _non_vus(record, config)}
            for record in subset
        ]
        pred = {
            str(record["VariationID"]): _binary_prediction(record["tier"], config)
            for record in eligible_subset
            if record["eligible"]
        }
        metrics = _classification_metrics(
            eligible_subset,
            pred,
            _stable_seed(seed, f"acmg:lof:{has_score}:accuracy"),
            replicates,
        )
        lof_split_rows.append(
            {
                "subset": label,
                "records": str(len(subset)),
                "non_vus_calls": str(sum(_non_vus(record, config) for record in subset)),
                "accuracy": metrics["accuracy"],
                "accuracy_ci95": metrics["accuracy_ci95"],
                "tier_counts": "; ".join(
                    f"{row['tier']}={row['count']} ({row['ci95']})"
                    for row in subset_counts
                ),
            }
        )

    reason_rows = [
        {
            "reason": reason,
            "records": str(review_counts[reason]),
            "percent": f"{100 * review_counts[reason] / len(acmg_rows):.4f}"
            if acmg_rows
            else "NA",
        }
        for reason in config["review"]["flags"]
    ]
    evidence_codes = ("PVS1", "PM2", "PP3", "BP4", "BS1", "BA1")
    evidence_sets = {
        row["VariationID"]: {
            str(item["code"])
            for item in _parse_evidence_items(row["evidence"])
        }
        for row in acmg_rows
    }
    test_ids = {
        row["VariationID"] for row in acmg_rows if row["split"] == "test"
    }
    evidence_usage = [
        {
            "code": code,
            "all": str(sum(code in codes for codes in evidence_sets.values())),
            "test": str(
                sum(code in evidence_sets[variation_id] for variation_id in test_ids)
            ),
        }
        for code in evidence_codes
    ]
    frequency_config = config["population_frequency"]
    source_order = [
        frequency_config["source_labels"][source]
        for source in frequency_config["source_priority"]
    ] + [
        frequency_config["source_labels"]["gnomad_missing_af"],
        frequency_config["source_labels"]["absent"],
    ]
    source_usage = [
        {
            "source": source,
            "all": str(
                sum(row["population_AF_source"] == source for row in acmg_rows)
            ),
            "test": str(
                sum(
                    row["population_AF_source"] == source
                    for row in acmg_rows
                    if row["split"] == "test"
                )
            ),
        }
        for source in dict.fromkeys(source_order)
    ]
    pm2_ids = {
        variation_id
        for variation_id, codes in evidence_sets.items()
        if "PM2" in codes
    }
    pm2_absent_ids = {
        row["VariationID"]
        for row in acmg_rows
        if "PM2" in evidence_sets[row["VariationID"]]
        and not row.get("AF_max", "").strip()
    }
    test_pm2_ids = pm2_ids.intersection(test_ids)
    test_pm2_absent_ids = pm2_absent_ids.intersection(test_ids)
    queue_reason_counts = Counter(
        reason
        for row in review_rows
        for reason in filter(None, row["priority_reasons"].split("|"))
    )
    queue_reason_rows = [
        {
            "reason": reason,
            "priority": config["review"]["priority_queue"]["labels"][reason],
            "records": str(queue_reason_counts[reason]),
            "percent": f"{100 * queue_reason_counts[reason] / len(acmg_rows):.4f}"
            if acmg_rows
            else "NA",
        }
        for reason in config["review"]["priority_queue"]["order"]
    ]
    tier_labels = [
        config["tier_names"][key]
        for key in ("pathogenic", "likely_pathogenic", "vus", "likely_benign", "benign")
    ] + ["No tier"]
    queue_tier_counts = Counter(row["tier"] or "No tier" for row in review_rows)
    queue_tier_rows = [
        {
            "tier": tier,
            "records": str(queue_tier_counts[tier]),
            "percent": f"{100 * queue_tier_counts[tier] / len(acmg_rows):.4f}"
            if acmg_rows
            else "NA",
        }
        for tier in tier_labels
    ]
    queue_fraction = len(review_rows) / len(acmg_rows) if acmg_rows else 0.0
    queue_warning_fraction = config["review"]["priority_queue"]["report_warning_fraction"]
    if queue_fraction > queue_warning_fraction:
        priority_order = config["review"]["priority_queue"]["order"]
        queue_driver = max(priority_order, key=lambda reason: queue_reason_counts[reason])
        queue_note = (
            f"The high-priority queue is above the configured "
            f"{100 * queue_warning_fraction:.2f}% warning level: {len(review_rows)} / "
            f"{len(acmg_rows)} records ({100 * queue_fraction:.4f}%). The largest overlapping "
            f"reason is `{queue_driver}` with {queue_reason_counts[queue_driver]} records "
            f"({100 * queue_reason_counts[queue_driver] / len(acmg_rows):.4f}% of all records)."
        )
    else:
        queue_note = (
            f"The high-priority queue contains {len(review_rows)} / {len(acmg_rows)} records "
            f"({100 * queue_fraction:.4f}%), not above the configured "
            f"{100 * queue_warning_fraction:.2f}% warning level."
        )
    pm2_absent_share = 100 * len(pm2_absent_ids) / len(acmg_rows) if acmg_rows else 0.0
    pm2_absent_of_pm2 = 100 * len(pm2_absent_ids) / len(pm2_ids) if pm2_ids else 0.0
    test_pm2_absent_share = 100 * len(test_pm2_absent_ids) / len(test_ids) if test_ids else 0.0
    test_pm2_absent_of_pm2 = (
        100 * len(test_pm2_absent_ids) / len(test_pm2_ids) if test_pm2_ids else 0.0
    )
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# Phase 4: ACMG evidence and review queue",
        "",
        f"- Test labelled records: {len(test_records)}",
        f"- Bootstrap: {replicates} stratified resamples; 95% percentile intervals (seed {seed}).",
        f"- Prior-only groups: {', '.join(sorted(prior_only_groups)) or 'none'}.",
        "- Class-only baseline is the training-split group majority, using the configured probability "
        "cutoff; its classification metrics use the same ACMG non-VUS records as the ACMG row.",
        "",
        "## ClinVar INFO allele-frequency coverage",
        "",
        f"Distinct VariationIDs in the ClinVar INFO VCF: {af_unique_count}. Each field count is the number of "
        "distinct records with a valid value.",
        "",
        "| INFO field | Records with AF |",
        "| --- | ---: |",
        *[f"| {field} | {count} |" for field, count in field_counts.items()],
        "",
        "## Evidence-code usage",
        "",
        "| Evidence code | All records | Test split |",
        "| --- | ---: | ---: |",
        *[
            f"| {row['code']} | {row['all']} | {row['test']} |"
            for row in evidence_usage
        ],
        "",
        "## Selected population AF source usage",
        "",
        "| Selected AF source | All records | Test split |",
        "| --- | ---: | ---: |",
        *[
            f"| {row['source']} | {row['all']} | {row['test']} |"
            for row in source_usage
        ],
        "",
        f"PM2 was applied because no selected AF was available or the selected AF was below "
        f"{config['population_evidence']['pm2_rare_af_max']}. No selected AF was available for "
        f"{len(pm2_absent_ids)} / {len(acmg_rows)} records ({pm2_absent_share:.4f}% of all "
        f"records; {pm2_absent_of_pm2:.4f}% of PM2 calls). In the test split, this was "
        f"{len(test_pm2_absent_ids)} / {len(test_ids)} records ({test_pm2_absent_share:.4f}%; "
        f"{test_pm2_absent_of_pm2:.4f}% of test PM2 calls).",
        "",
        "## Overall test-set tier counts",
        "",
        "| Tier | Records | 95% CI |",
        "| --- | ---: | --- |",
        *[f"| {row['tier']} | {row['count']} | {row['ci95']} |" for row in tiers],
        "",
        "## Evidence-based coverage and classification",
        "",
        f"- Non-VUS share: {coverage['non_vus']} / {coverage['records']} = "
        f"{coverage['coverage_pct']}% (95% CI {coverage['coverage_ci95']}).",
        "- Accuracy, sensitivity, and specificity are calculated only among non-VUS calls. "
        "Pathogenic and Likely pathogenic are positive; Benign and Likely benign are negative.",
        "",
        "| Method | Evaluated non-VUS calls | Accuracy | Accuracy 95% CI | Sensitivity | Sensitivity 95% CI | Specificity | Specificity 95% CI |",
        "| --- | ---: | ---: | --- | ---: | --- | ---: | --- |",
        f"| ACMG | {acmg_metrics['evaluated']} | {acmg_metrics['accuracy']} | "
        f"{acmg_metrics['accuracy_ci95']} | {acmg_metrics['sensitivity']} | "
        f"{acmg_metrics['sensitivity_ci95']} | {acmg_metrics['specificity']} | "
        f"{acmg_metrics['specificity_ci95']} |",
        f"| Class-only baseline | {baseline_metrics['evaluated']} | "
        f"{baseline_metrics['accuracy']} | {baseline_metrics['accuracy_ci95']} | "
        f"{baseline_metrics['sensitivity']} | {baseline_metrics['sensitivity_ci95']} | "
        f"{baseline_metrics['specificity']} | {baseline_metrics['specificity_ci95']} |",
        "",
        "## Test-set score coverage",
        "",
        "| Score source | Scored records | Unscored records |",
        "| --- | ---: | ---: |",
        f"| Any predictor | {predictor_scored} | {len(test_records) - predictor_scored} |",
        f"| M6 (iii) calibrated features | {m6_scored} | {len(test_records) - m6_scored} |",
        "",
        "## Tier counts by modeling group",
        "",
        "| Model group | Pathogenic | Benign | Tier | Records | 95% CI |",
        "| --- | ---: | ---: | --- | ---: | --- |",
        *[
            f"| {row['model_group']} | {row['pathogenic']} | {row['benign']} | "
            f"{row['tier']} | {row['count']} | {row['ci95']} |"
            for row in tier_group_rows
        ],
        "",
        "## Within-group non-VUS metrics",
        "",
        "Groups with fewer than "
        f"{config['evaluation']['min_test_minority_records']} minority-label test records print "
        "`n too small` and counts only; "
        "prior-only groups also have counts only. Metrics are among non-VUS calls. The class-only "
        "baseline uses the same non-VUS subset as ACMG.",
        "",
        "| Model group | Pathogenic | Benign | Minority | Non-VUS calls | Status |",
        "| --- | ---: | ---: | ---: | ---: | --- |",
        *[
            f"| {row['model_group']} | {row['pathogenic']} | {row['benign']} | "
            f"{row['minority_label_records']} | {row['non_vus_calls']} | {row['status']} |"
            for row in group_rows
        ],
        "",
        "| Model group | ACMG accuracy (95% CI) | ACMG sensitivity (95% CI) | ACMG specificity (95% CI) | Class-only accuracy (95% CI) | Class-only sensitivity (95% CI) | Class-only specificity (95% CI) |",
        "| --- | --- | --- | --- | --- | --- | --- |",
        *[
            f"| {row['model_group']} | {row['acmg_accuracy']} "
            f"({row['acmg_accuracy_ci95']}) | "
            f"{row['acmg_sensitivity']} ({row['acmg_sensitivity_ci95']}) | "
            f"{row['acmg_specificity']} ({row['acmg_specificity_ci95']}) | "
            f"{row['class_only_accuracy']} ({row['class_only_accuracy_ci95']}) | "
            f"{row['class_only_sensitivity']} ({row['class_only_sensitivity_ci95']}) | "
            f"{row['class_only_specificity']} ({row['class_only_specificity_ci95']}) |"
            for row in group_rows
            if row["status"] == "evaluated"
        ],
        "",
        "## Loss-of-function test records by predictor coverage",
        "",
        "Accuracy is among non-VUS calls in each subset; tier-count confidence intervals use the "
        "label-stratified test bootstrap.",
        "",
        "| Subset | Records | Non-VUS calls | Accuracy | Accuracy 95% CI | Tier counts (95% CI) |",
        "| --- | ---: | ---: | ---: | --- | --- |",
        *[
            f"| {row['subset']} | {row['records']} | {row['non_vus_calls']} | "
            f"{row['accuracy']} | {row['accuracy_ci95']} | {row['tier_counts']} |"
            for row in lof_split_rows
        ],
        "",
        "Most ClinVar loss-of-function labels were themselves assigned with PVS1, so these results "
        "are not independent evidence.",
        "",
        "## PVS1 sensitivity: cap at strong",
        "",
        f"PVS1 points are capped at {config['pvs1']['sensitivity_cap_points']} in this run; all other "
        "evidence and thresholds are unchanged.",
        "",
        "| Tier | Default count (95% CI) | PVS1-capped count (95% CI) | Change (capped - default, 95% CI) |",
        "| --- | --- | --- | --- |",
        *[
            f"| {row['tier']} | {row['default_count']} ({row['default_ci95']}) | "
            f"{row['capped_count']} ({row['capped_ci95']}) | "
            f"{row['delta_capped_minus_default']} ({row['delta_ci95']}) |"
            for row in sensitivity_counts
        ],
        "",
        f"- Default non-VUS coverage: {sensitivity_accuracy['default_coverage']}%; "
        f"PVS1-capped coverage: {sensitivity_accuracy['capped_coverage']}%.",
        f"- Default non-VUS accuracy: {sensitivity_accuracy['default']} "
        f"(95% CI {sensitivity_accuracy['default_ci95']}); PVS1-capped accuracy: "
        f"{sensitivity_accuracy['capped']} (95% CI {sensitivity_accuracy['capped_ci95']}); "
        f"paired change: {sensitivity_accuracy['delta_capped_minus_default']} "
        f"(95% CI {sensitivity_accuracy['delta_ci95']}).",
        "",
        "## Current flag counts",
        "",
        "These flags remain in acmg_table.tsv; counts can overlap.",
        "",
        "| Flag | Records | Percent of all records |",
        "| --- | ---: | ---: |",
        *[
            f"| {row['reason']} | {row['records']} | {row['percent']}% |"
            for row in reason_rows
        ],
        "",
        "## High-priority review queue",
        "",
        f"- Queue size: {len(review_rows)} / {len(acmg_rows)} records "
        f"({100 * queue_fraction:.4f}%).",
        f"- {queue_note}",
        "- Per-reason counts overlap when a record matches multiple priority rules; percentages "
        "use all feature-table records as the denominator.",
        "",
        "| Priority reason | Priority | Records | Percent of all records |",
        "| --- | --- | ---: | ---: |",
        *[
            f"| {row['reason']} | {row['priority']} | {row['records']} | {row['percent']}% |"
            for row in queue_reason_rows
        ],
        "",
        "| Tier | Queued records | Percent of all records |",
        "| --- | ---: | ---: |",
        *[
            f"| {row['tier']} | {row['records']} | {row['percent']}% |"
            for row in queue_tier_rows
        ],
        "",
        "See [acmg_rules.md](./acmg_rules.md) for rule definitions and configured values.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def run(inputs, out_dir, params):
    global_config = params["global_cfg"]
    external = global_config.get("external_validation", False)
    acmg_config = global_config["acmg"]
    feature_rows = _read_tsv(inputs["m5_features"])
    feature_ids = [row["VariationID"] for row in feature_rows]
    if len(feature_ids) != len(set(feature_ids)):
        raise ValueError("Feature table contains duplicate VariationID values")

    def configured_path(value: str) -> Path:
        candidate = Path(value)
        return candidate if candidate.is_absolute() else REPO_ROOT / candidate

    af_path = configured_path(global_config["input_vcf"])
    snpeff_path = Path(inputs["snpeff_vcf"])
    population_frequency = acmg_config["population_frequency"]
    af_by_id, af_counts = read_population_frequencies(
        af_path, population_frequency["clinvar_info_fields"]
    )
    gnomad_rows = _read_tsv(inputs["gnomad_table"])
    gnomad_by_id = {row["VariationID"]: row for row in gnomad_rows}
    if len(gnomad_by_id) != len(gnomad_rows):
        raise ValueError("gnomAD annotation table contains duplicate VariationID values")
    if set(gnomad_by_id) != set(feature_ids):
        raise ValueError("gnomAD and M5 feature tables must contain the same VariationIDs")
    effects_by_id = read_snpeff_effects(snpeff_path)
    artifact = joblib.load(configured_path(acmg_config["model_path"]))
    training_rows = feature_rows
    if external:
        reference_path = (
            configured_path(global_config["output_dir"])
            / "features"
            / "22"
            / "features.tsv"
        )
        training_rows = _read_tsv(reference_path)
        prediction_rows = [
            row
            for row in _read_tsv(inputs["m6_predictions"])
            if row["model"] == "m6_without_clinvar"
        ]
        probability_by_id = {
            row["VariationID"]: float(row["probability"])
            for row in prediction_rows
        }
        model_score_by_id = {
            row["VariationID"]: row["scored"] == "true"
            for row in prediction_rows
        }
        _, train_prevalence, _fitted_groups, prior_only_groups, model_predictors = (
            _m6_probabilities(training_rows + feature_rows, artifact)
        )
        probabilities = probability_by_id
    else:
        probabilities, train_prevalence, _fitted_groups, prior_only_groups, model_predictors = (
            _m6_probabilities(feature_rows, artifact)
        )
    train_groups = list(
        dict.fromkeys(
            model_group(row["router_class"])
            for row in training_rows
            if row["split"] == "train"
            and row["label_broad"] in {"0", "1"}
            and row["router_class"]
        )
    )
    prior_rates: dict[str, float] = {}
    for group in train_groups:
        group_train = [
            row
            for row in training_rows
            if row["split"] == "train"
            and row["label_broad"] in {"0", "1"}
            and model_group(row["router_class"]) == group
        ]
        prior_rates[group] = sum(row["label_broad"] == "1" for row in group_train) / len(group_train)

    acmg_rows = []
    review_counts = Counter()
    evaluation_records = []
    sensitivity_records = []
    for row in feature_rows:
        variation_id = row["VariationID"]
        group = model_group(row["router_class"])
        has_predictor_score = any(
            raw_score(row, predictor) is not None for predictor in PREDICTORS
        )
        has_model_score = (
            model_score_by_id.get(variation_id, False)
            if external
            else any(
                _number(row.get(f"cal_{predictor.name}")) is not None
                for predictor in PREDICTORS
                if predictor.name in model_predictors
            )
        )
        info = {
            field: (
                None
                if af_by_id.get(variation_id, {}).get(field) is None
                else f"{af_by_id[variation_id][field]:.12g}"
            )
            for field in population_frequency["clinvar_info_fields"]
        }
        gnomad_row = gnomad_by_id[variation_id]
        effects = effects_by_id.get(
            variation_id, {"consequences": set(), "impacts": set()}
        )
        probability = probabilities.get(variation_id)
        scored = score_variant(
            row,
            effects,
            info,
            probability,
            has_model_score,
            train_prevalence,
            acmg_config,
            gnomad_row=gnomad_row,
        )
        capped = score_variant(
            row,
            effects,
            info,
            probability,
            has_model_score,
            train_prevalence,
            acmg_config,
            pvs1_cap_points=acmg_config["pvs1"]["sensitivity_cap_points"],
            gnomad_row=gnomad_row,
        )
        reasons = review_reasons(
            scored["total_points"],
            scored["evidence_items"],
            has_predictor_score,
            group in prior_only_groups,
            row["alt"] in {"", "."},
            acmg_config,
        )
        confidence = confidence_label(
            scored["evidence_items"], reasons, acmg_config
        )
        for reason in reasons:
            review_counts[reason] += 1

        def display_number(value: float | None) -> str:
            if value is None:
                return ""
            if math.isinf(value):
                return "inf"
            return f"{value:.12g}"

        evidence_text = "|".join(
            f"{item['code']}:{item['points']}:{item['detail']}"
            for item in scored["evidence_items"]
        )
        points_text = "|".join(
            f"{item['code']}={item['points']}" for item in scored["evidence_items"]
        )
        acmg_rows.append(
            {
                "VariationID": variation_id,
                "chrom": row["chrom"],
                "pos": row["pos"],
                "ref": row["ref"],
                "alt": row["alt"],
                "model_group": group,
                "split": row["split"],
                "label_broad": row["label_broad"],
                **{
                    field: display_number(scored["af_values"].get(field))
                    for field in population_frequency["clinvar_info_fields"]
                },
                **{
                    field: gnomad_row.get(field, "")
                    for field in (
                        "gnomad_exomes_found",
                        "gnomad_exomes_AF",
                        "gnomad_exomes_grpmax",
                        "gnomad_exomes_AF_grpmax",
                        "gnomad_exomes_nhomalt",
                        "gnomad_exomes_FILTER",
                        "gnomad_genomes_found",
                        "gnomad_genomes_AF",
                        "gnomad_genomes_grpmax",
                        "gnomad_genomes_AF_grpmax",
                        "gnomad_genomes_nhomalt",
                        "gnomad_genomes_FILTER",
                    )
                },
                "population_AF_source": str(scored["af_source"]),
                "AF_max": display_number(scored["highest_af"]),
                "predictor_score_available": str(int(has_predictor_score)),
                "M6_model_score_available": str(int(has_model_score)),
                "M6_without_ClinVar_probability": display_number(scored["probability"]),
                "train_prevalence": f"{train_prevalence:.12g}",
                "likelihood_ratio": display_number(scored["likelihood_ratio"]),
                "evidence": evidence_text,
                "evidence_points": points_text,
                "total_points": (
                    "" if scored["total_points"] is None else str(scored["total_points"])
                ),
                "tier": scored["tier"],
                "BA1_forces_benign": str(int(scored["ba1_forces_benign"])),
                "PVS1_annotation": scored["pvs1_annotation"],
                "flags": "|".join(reasons),
                "confidence": confidence,
            }
        )

        if row["split"] == "test" and row["label_broad"] in {"0", "1"}:
            evaluation_records.append(
                {
                    "VariationID": variation_id,
                    "label": int(row["label_broad"]),
                    "model_group": group,
                    "tier": scored["tier"] or "No tier",
                    "has_predictor_score": has_predictor_score,
                    "has_m6_score": has_model_score,
                }
            )
            sensitivity_records.append(
                {
                    "VariationID": variation_id,
                    "label": int(row["label_broad"]),
                    "model_group": group,
                    "tier": capped["tier"] or "No tier",
                    "has_predictor_score": has_predictor_score,
                    "has_m6_score": has_model_score,
                }
            )

    review_rows = build_review_queue(acmg_rows, acmg_config)
    class_predictions = {
        str(record["VariationID"]): int(
            prior_rates.get(record["model_group"], 0.0)
            > acmg_config["baseline"]["pathogenic_probability_threshold"]
        )
        for record in evaluation_records
    }
    groups = list(
        dict.fromkeys(
            model_group(row["router_class"])
            for row in feature_rows
            if row["router_class"]
        )
    )
    sensitivity_counts, sensitivity_accuracy = _sensitivity_comparison(
        evaluation_records, sensitivity_records, acmg_config
    )

    output_dir = Path(out_dir)
    write_tsv(output_dir / "acmg_table.tsv", ACMG_COLUMNS, acmg_rows)
    write_tsv(output_dir / "review_queue.tsv", REVIEW_COLUMNS, review_rows)
    if not external:
        _write_rules_report(REPO_ROOT / "reports" / "acmg_rules.md", acmg_config)
        _write_evaluation_report(
            REPO_ROOT / "reports" / "phase4_acmg.md",
            evaluation_records,
            groups,
            prior_only_groups,
            class_predictions,
            af_counts,
            len(af_by_id),
            acmg_rows,
            review_rows,
            review_counts,
            sensitivity_counts,
            sensitivity_accuracy,
            acmg_config,
        )
    print(
        f"ACMG records={len(acmg_rows)}; test labelled={len(evaluation_records)}; "
        f"priority queue={len(review_rows)}; "
        f"prior-only groups={','.join(sorted(prior_only_groups))}"
    )
    print(
        f"wrote {output_dir / 'acmg_table.tsv'}, {output_dir / 'review_queue.tsv'} "
        + ("and reports/acmg_rules.md, reports/phase4_acmg.md" if not external else "")
    )
    return {
        "acmg_table": str(output_dir / "acmg_table.tsv"),
        "review_queue": str(output_dir / "review_queue.tsv"),
    }
