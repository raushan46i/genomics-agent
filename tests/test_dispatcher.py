"""Do mock tools: b, a ke output ko automatically use karta hai."""
import textwrap
import sys
from pathlib import Path
import pytest
from core import dispatcher, store, registry
from core.chromosome import resolve_chromosome_config
from core import cli


def make_tool(base, name, consumes, produces, body):
    d = Path(base) / name
    d.mkdir(parents=True)
    (d / "tool.yaml").write_text(
        f"name: {name}\nconsumes: {consumes}\nproduces: {produces}\n")
    (d / "run.py").write_text(textwrap.dedent(body))


@pytest.fixture
def env(tmp_path):
    tools = tmp_path / "tools"
    make_tool(tools, "a", "[]", "{x: a.txt}", """
        def run(inputs, out_dir, params):
            open(out_dir + '/a.txt', 'w').write('hello')
            return {}
    """)
    make_tool(tools, "b", "[x]", "{y: b.txt}", """
        def run(inputs, out_dir, params):
            txt = open(inputs['x']).read()
            open(out_dir + '/b.txt', 'w').write(txt.upper())
            return {}
    """)
    cfg = {"output_dir": str(tmp_path / "out"), "db_path": str(tmp_path / "db.sqlite")}
    return str(tools), cfg


def test_chain_passes_output_automatically(env):
    tools, cfg = env
    dispatcher.call("a", "22", cfg, tools)
    res = dispatcher.call("b", "22", cfg, tools)
    assert Path(res["y"]).read_text() == "HELLO"
    assert store.latest(cfg["db_path"], "y", "22") == res["y"]


def test_missing_input_gives_clear_error(env):
    tools, cfg = env
    with pytest.raises(FileNotFoundError, match="pehle 'a' chalao"):
        dispatcher.call("b", "22", cfg, tools)


def test_existing_output_is_reused(env, tmp_path):
    tools, cfg = env
    src = tmp_path / "manual_a.txt"
    src.write_text("manual")
    cfg["existing"] = {"a": str(tmp_path / "manual_{chrom}.txt").replace("manual_", "manual_a_")}
    (tmp_path / "manual_a_22.txt").write_text("manual")
    dispatcher.call("a", "22", cfg, tools)
    res = dispatcher.call("b", "22", cfg, tools)
    assert Path(res["y"]).read_text() == "MANUAL"


def test_real_registry_is_consistent():
    reg = registry.load_all("tools")
    assert registry.check(reg) == []
    assert {"normalise", "annovar", "snpeff", "router"} <= set(reg)


def test_chromosome_templates_resolve_with_overrides():
    config = {
        "chromosome_templates": {
            "input_vcf": "data/{chrom}.vcf.gz",
            "resource_paths": {"cadd": "resources/cadd_{chrom}.tsv.gz"},
        },
        "chromosome_overrides": {
            "22": {"input_vcf": "data/legacy_chr22.vcf.gz"},
        },
    }

    chr21 = resolve_chromosome_config(config, "21")
    chr22 = resolve_chromosome_config(config, "22")

    assert chr21["input_vcf"] == "data/21.vcf.gz"
    assert chr21["resource_paths"]["cadd"] == "resources/cadd_21.tsv.gz"
    assert chr22["input_vcf"] == "data/legacy_chr22.vcf.gz"
    assert chr22["resource_paths"]["cadd"] == "resources/cadd_22.tsv.gz"
    assert config["chromosome_templates"]["input_vcf"] == "data/{chrom}.vcf.gz"


def test_cli_passes_external_validation_override(monkeypatch, tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text("external_validation: false\n", encoding="utf-8")
    captured = {}

    def fake_call(name, chrom, config):
        captured.update(name=name, chrom=chrom, external=config["external_validation"])
        return {}

    monkeypatch.setattr(cli.dispatcher, "call", fake_call)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "core.cli",
            "run",
            "--tool",
            "m5",
            "--chrom",
            "21",
            "--config",
            str(config_path),
            "--external-validation",
            "true",
        ],
    )

    cli.main()

    assert captured == {"name": "m5", "chrom": "21", "external": True}
