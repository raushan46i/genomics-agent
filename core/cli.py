"""Usage:
  python -m core.cli list
  python -m core.cli run --tool snpeff --chrom 22 --config config.yaml
  python -m core.cli artifacts --config config.yaml
"""
import argparse
import yaml

from core import registry, store, dispatcher


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list")
    r = sub.add_parser("run")
    r.add_argument("--tool", required=True)
    r.add_argument("--chrom", required=True)
    r.add_argument("--config", default="config.yaml")
    r.add_argument("--external-validation", choices=("true", "false"))
    a = sub.add_parser("artifacts")
    a.add_argument("--config", default="config.yaml")
    args = ap.parse_args()

    if args.cmd == "list":
        reg = registry.load_all()
        for n, m in reg.items():
            print(f"{n:12} consumes={m['consumes']} produces={list(m['produces'])}")
        for p in registry.check(reg):
            print("WARNING:", p)
    elif args.cmd == "run":
        cfg = yaml.safe_load(open(args.config))
        if args.external_validation is not None:
            cfg["external_validation"] = args.external_validation == "true"
        print(dispatcher.call(args.tool, args.chrom, cfg))
    elif args.cmd == "artifacts":
        cfg = yaml.safe_load(open(args.config))
        for row in store.listing(cfg.get("db_path", "data/genomics.db")):
            print(*row, sep="\t")


if __name__ == "__main__":
    main()
