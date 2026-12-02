from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import yaml
from jsonschema import validate


REGISTRY_VERSION = "1.0"
UNSPECIFIED_RANGE = "not stated in source documentation"
TRAINING_STATUSES = {
    "yes",
    "no",
    "not_documented",
    "not_applicable",
    "mixed",
}


def _read_yaml(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        value = yaml.safe_load(handle)
    if not isinstance(value, dict):
        raise ValueError(f"Expected a YAML mapping in {path}")
    return value


def _read_directions(path: Path) -> tuple[list[dict[str, str]], dict[str, dict[str, str]]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"predictor", "input_columns", "direction", "calibrated_column"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Direction table is missing columns: {sorted(required)}")
        rows = list(reader)

    by_field: dict[str, dict[str, str]] = {}
    for row in rows:
        for field in row["input_columns"].split(","):
            normalized = field.strip()
            if normalized:
                previous = by_field.get(normalized)
                if previous and previous["direction"] != row["direction"]:
                    raise ValueError(
                        f"Conflicting directions for score field {normalized}"
                    )
                by_field[normalized] = row
    return rows, by_field


def _training_data(value: dict[str, Any]) -> dict[str, Any]:
    result = {
        "clinvar": value.get("clinvar"),
        "hgmd": value.get("hgmd"),
        "note": value.get("note", ""),
        "references": value.get("references", []),
    }
    for dataset in ("clinvar", "hgmd"):
        if result[dataset] is True:
            result[dataset] = "yes"
        elif result[dataset] is False:
            result[dataset] = "no"
        if result[dataset] not in TRAINING_STATUSES:
            raise ValueError(
                f"Invalid or missing {dataset} training status: {result[dataset]}"
            )
    return result


def build_registry(
    tools_dir: Path,
    routing_path: Path,
    directions_path: Path,
    schema_path: Path,
) -> dict[str, Any]:
    routing = _read_yaml(routing_path)
    router_classes = [
        item["name"] for item in routing["classes"]
    ] + [routing.get("fallback", "unclassified")]
    directions, direction_by_field = _read_directions(directions_path)

    tool_files = sorted(tools_dir.glob("*/tool.yaml"))
    if not tool_files:
        raise ValueError(f"No tools/*/tool.yaml files found in {tools_dir}")

    metadata = []
    for tool_file in tool_files:
        tool = _read_yaml(tool_file)
        name = tool.get("name")
        catalog = tool.get("catalog")
        if not isinstance(name, str) or not isinstance(catalog, dict):
            raise ValueError(f"{tool_file} must define name and catalog metadata")
        if not isinstance(catalog.get("version"), str):
            raise ValueError(f"{tool_file} catalog must include a version string")
        metadata.append((tool, catalog))

    generated_tools = []
    for tool, catalog in metadata:
        name = tool["name"]
        scope_predictors = tool.get("scope", {}).get("predictors", {})
        score_fields = []

        if name == "m5":
            for direction in directions:
                source_fields = [
                    field.strip()
                    for field in direction["input_columns"].split(",")
                    if field.strip()
                ]
                score_fields.append(
                    {
                        "name": direction["calibrated_column"],
                        "score_range": "[0, 1]",
                        "direction": "higher = pathogenic (calibrated)",
                        "source_direction": direction["direction"],
                        "source_fields": source_fields,
                        "calibrated_field": direction["calibrated_column"],
                        "applicable_router_classes": router_classes,
                        "training_data": _training_data(catalog["trained_on"]),
                    }
                )
        elif name == "m6":
            for field in catalog.get("score_fields", []):
                score_fields.append(
                    {
                        "name": field["name"],
                        "score_range": field["score_range"],
                        "direction": field["direction"],
                        "source_direction": None,
                        "source_fields": ["m6_predictions.tsv:probability"],
                        "calibrated_field": None,
                        "applicable_router_classes": catalog.get(
                            "applicable_router_classes", router_classes
                        ),
                        "training_data": _training_data(catalog["trained_on"]),
                    }
                )
        else:
            for predictor in scope_predictors.values():
                field_name = predictor.get("feature_column")
                if not isinstance(field_name, str):
                    continue
                direction = direction_by_field.get(field_name)
                status = catalog.get("predictor_training", {}).get(
                    field_name, catalog["trained_on"]
                )
                if not isinstance(status, dict):
                    raise ValueError(
                        f"Missing training metadata for {name}.{field_name}"
                    )
                applicable = predictor.get(
                    "router_classes",
                    catalog.get("applicable_router_classes", router_classes),
                )
                score_fields.append(
                    {
                        "name": field_name,
                        "score_range": predictor.get(
                            "score_range", UNSPECIFIED_RANGE
                        ),
                        "direction": (
                            "lower = pathogenic"
                            if direction
                            and direction["direction"] == "lower_is_more_damaging"
                            else "higher = pathogenic"
                            if direction
                            else "not a pathogenicity score"
                        ),
                        "source_direction": direction["direction"] if direction else None,
                        "source_fields": (
                            [
                                field.strip()
                                for field in direction["input_columns"].split(",")
                                if field.strip()
                            ]
                            if direction
                            else [field_name]
                        ),
                        "calibrated_field": (
                            direction["calibrated_column"] if direction else None
                        ),
                        "applicable_router_classes": applicable,
                        "training_data": _training_data(status),
                    }
                )

        declared_classes = catalog.get("applicable_router_classes")
        if declared_classes is not None:
            applicable_classes = declared_classes
        elif score_fields:
            applicable_classes = list(
                dict.fromkeys(
                    router_class
                    for field in score_fields
                    for router_class in field["applicable_router_classes"]
                )
            )
        else:
            applicable_classes = router_classes

        generated_tools.append(
            {
                "name": name,
                "version": catalog["version"],
                "applicable_router_classes": applicable_classes,
                "score_fields": score_fields,
                "source": catalog.get("sources", []),
                "license_note": catalog.get(
                    "license_note", "License or access terms not documented."
                ),
                "trained_on": _training_data(catalog["trained_on"]),
            }
        )

    registry = {
        "schema_version": REGISTRY_VERSION,
        "generated_from": [
            "tools/*/tool.yaml",
            routing_path.as_posix(),
            directions_path.as_posix(),
        ],
        "tools": generated_tools,
    }
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    validate(instance=registry, schema=schema)
    return registry


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tools-dir", type=Path, default=Path("tools"))
    parser.add_argument("--routing", type=Path, default=Path("config/routing.yaml"))
    parser.add_argument(
        "--directions", type=Path, default=Path("reports/m5_directions.tsv")
    )
    parser.add_argument(
        "--schema", type=Path, default=Path("registry/tool_registry.schema.json")
    )
    parser.add_argument(
        "--output", type=Path, default=Path("registry/tool_registry.json")
    )
    args = parser.parse_args()

    registry = build_registry(
        args.tools_dir, args.routing, args.directions, args.schema
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary_path.write_text(
        json.dumps(registry, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    temporary_path.replace(args.output)
    print(f"Generated and schema-validated {args.output} ({len(registry['tools'])} tools)")


if __name__ == "__main__":
    main()
