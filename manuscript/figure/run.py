"""Run the calculation, reproduce individual figures, or do both."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--figure", type=int, choices=range(1, 12))
    mode.add_argument("--figures", action="store_true", help="Draw all figures")
    mode.add_argument("--s2", action="store_true", help="Draw the original overlap integral")
    mode.add_argument("--sweep", choices=("test", "figure6", "ideal", "ere", "kmap", "all"))
    parser.add_argument("--results", type=Path, help="Use a 219-start sweep CSV for Figures 5–11")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    python = [sys.executable, "-B", "-X", "utf8"]
    if args.results and not (args.figures or args.s2 or (args.figure or 0) >= 5):
        parser.error("--results needs --figures, --s2 or --figure 5 through 11")
    if not (args.figure or args.figures or args.s2):
        command = [*python, ROOT.parents[1] / "raw data/run.py", "--out", args.out,
                   "--workers", str(args.workers)]
        if args.sweep:
            command.extend(["--sweep", args.sweep])
        subprocess.run(command, check=True)
        if args.sweep not in ("all", "figure6"):
            return
        args.results = args.out / (args.sweep + ".csv")
        if args.sweep == "figure6":
            args.figure = 6
    folder = args.out / "figures219"
    numbers = [args.figure] if args.figure else range(1, 12)
    if args.sweep == "all":
        numbers = range(5, 12)
    elif args.sweep == "figure6":
        numbers = (5, 6)
    for number in ([] if args.s2 else numbers):
        script, = ROOT.glob(f"Figure {number:02} - */plot.py")
        command = [*python, script, "--out", folder]
        if number >= 5 and args.results:
            command.extend(["--results", args.results])
        subprocess.run(command, check=True)
        print(f"Figure {number} saved in {folder}", flush=True)
    if args.s2 or not args.figure:
        script, = ROOT.glob("Figure S2 - */plot.py")
        command = [*python, script, "--out", folder]
        if args.results:
            command.extend(["--results", args.results])
        subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
