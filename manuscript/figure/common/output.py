"""Individual scripts write next to plot.py unless --out is supplied."""
import argparse
from pathlib import Path


def arguments(script, sweep=False):
    parser = argparse.ArgumentParser(description=Path(script).parent.name)
    parser.add_argument("--out", type=Path, help="Directory for figure exports")
    if sweep:
        parser.add_argument("--results", type=Path, help="Use a completed 219-start CSV")
    args = parser.parse_args()
    if not args.out:
        args.out = Path(script).resolve().parent
        if getattr(args, "results", None):
            args.out = args.out / "figures219"
    args.out.mkdir(exist_ok=True, parents=True)
    return args
