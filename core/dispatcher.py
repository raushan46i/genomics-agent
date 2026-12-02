"""Naam se tool call karta hai; input pichle tool ke output se khud lagata hai."""
import importlib.util
import os
from pathlib import Path

from core import registry, store
from core.chromosome import resolve_chromosome_config


def _load_module(meta):
    path = Path(meta["dir"]) / meta.get("entry", "run.py")
    spec = importlib.util.spec_from_file_location(f"tool_{meta['name']}", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def expected_paths(meta, cfg, chrom):
    out_dir = Path(cfg.get("output_dir", "data/outputs")) / meta["name"] / str(chrom)
    return out_dir, {t: out_dir / f for t, f in meta["produces"].items()}


def call(name, chrom, cfg, tools_dir="tools"):
    cfg = resolve_chromosome_config(cfg, chrom)
    reg = registry.load_all(tools_dir)
    if name not in reg:
        raise KeyError(f"Tool '{name}' nahi mila. Available: {sorted(reg)}")
    meta = reg[name]
    prod = registry.producers(reg)
    db_path = cfg.get("db_path", "data/genomics.db")
    out_dir, expected = expected_paths(meta, cfg, chrom)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1) Agar user ne is stage ka output pehle se bana ke diya hai
    existing = (cfg.get("existing") or {}).get(name)
    if existing:
        if len(expected) != 1:
            raise ValueError(f"'existing' sirf single-output tool ke liye: {name}")
        src = Path(os.path.expanduser(existing.format(chrom=chrom))).resolve()
        if not src.exists():
            raise FileNotFoundError(f"existing file nahi mili: {src}")
        (dtype, dst), = expected.items()
        if dst.exists() or dst.is_symlink():
            dst.unlink()
        dst.symlink_to(src)
        for ext in (".tbi", ".csi"):
            idx = Path(str(src) + ext)
            if idx.exists():
                link = Path(str(dst) + ext)
                if link.exists() or link.is_symlink():
                    link.unlink()
                link.symlink_to(idx)
        store.save(db_path, name, dtype, dst, chrom, source="existing")
        return {dtype: str(dst)}

    # 2) Inputs: jo tool ye type banata hai, uska output path
    inputs = {}
    for dtype in meta["consumes"]:
        producer = reg[prod[dtype]]
        _, exp = expected_paths(producer, cfg, chrom)
        p = exp[dtype]
        if not p.exists():
            raise FileNotFoundError(
                f"{name} ko '{dtype}' chahiye; pehle '{producer['name']}' chalao ({p})")
        inputs[dtype] = str(p)

    # 3) Tool chalao
    params = dict(cfg.get("tools", {}).get(name, {}))
    params.update(chrom=str(chrom), global_cfg=cfg)
    mod = _load_module(meta)
    outputs = mod.run(inputs, str(out_dir), params)

    # 4) Output verify + record
    for dtype, path in expected.items():
        if not Path(path).exists():
            raise RuntimeError(f"{name} ne '{dtype}' nahi banaya (expected {path})")
        store.save(db_path, name, dtype, path, chrom)
    return {t: str(p) for t, p in expected.items()}
