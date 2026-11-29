"""Do mock tools: b, a ke output ko automatically use karta hai."""
import textwrap
from pathlib import Path
import pytest
from core import dispatcher, store, registry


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
