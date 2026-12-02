import json
from pathlib import Path

from jsonschema import validate

from scripts.build_tool_registry import build_registry


ROOT = Path(__file__).resolve().parents[1]


def test_generated_registry_matches_tool_metadata_and_schema(monkeypatch):
    monkeypatch.chdir(ROOT)
    schema_path = ROOT / "registry" / "tool_registry.schema.json"
    registry_path = ROOT / "registry" / "tool_registry.json"
    generated = build_registry(
        Path("tools"),
        Path("config/routing.yaml"),
        Path("reports/m5_directions.tsv"),
        Path("registry/tool_registry.schema.json"),
    )
    validate(instance=generated, schema=json.loads(schema_path.read_text()))
    assert json.loads(registry_path.read_text()) == generated

    tools = {tool["name"]: tool for tool in generated["tools"]}
    assert len(tools) == len(generated["tools"])
    assert "unclassified" in tools["cadd"]["applicable_router_classes"]
    assert next(
        field for field in tools["dbnsfp_adapter"]["score_fields"]
        if field["name"] == "dbnsfp_sift_score"
    )["direction"] == "lower = pathogenic"
    assert next(
        field for field in tools["dbnsfp_adapter"]["score_fields"]
        if field["name"] == "dbnsfp_clinpred_score"
    )["training_data"]["clinvar"] == "yes"
    assert tools["m5"]["score_fields"]
    assert tools["m6"]["score_fields"][0]["score_range"] == "[0, 1]"
