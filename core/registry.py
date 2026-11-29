"""tools/ ke andar har folder ki tool.yaml padhta hai."""
from pathlib import Path
import yaml


def load_all(tools_dir="tools"):
    reg = {}
    for meta_file in sorted(Path(tools_dir).glob("*/tool.yaml")):
        meta = yaml.safe_load(meta_file.read_text())
        meta["dir"] = str(meta_file.parent)
        meta.setdefault("consumes", [])
        meta.setdefault("produces", {})
        reg[meta["name"]] = meta
    return reg


def producers(reg):
    """data type -> tool jo use banata hai."""
    out = {}
    for name, meta in reg.items():
        for dtype in meta["produces"]:
            if dtype in out:
                raise ValueError(f"'{dtype}' do tools banate hain: {out[dtype]} aur {name}")
            out[dtype] = name
    return out


def check(reg):
    """Har consumed type ka koi producer hona chahiye (ya wo 'input' type ho)."""
    prod = producers(reg)
    problems = []
    for name, meta in reg.items():
        for dtype in meta["consumes"]:
            if dtype not in prod:
                problems.append(f"{name} ko '{dtype}' chahiye par koi tool use nahi banata")
    return problems
