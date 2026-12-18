"""Reproduce the 219-start numerical LSC optimization."""
import argparse
import os
from pathlib import Path
import sys

# Match the reference quadrature reduction order. Optimization uses its own pool.
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from solver import Solver
from starts import export
from sweep import SECTIONS, fingerprint, run
from validate import check


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sweep", choices=SECTIONS, help="Run optimization after input validation")
    parser.add_argument("--workers", type=int, default=os.cpu_count() or 1, help="Concurrent optimizations")
    parser.add_argument("--out", type=Path, default=Path("results"), help="Output directory")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    folder = args.out.resolve()
    folder.mkdir(exist_ok=True, parents=True)
    signature = fingerprint()
    stamp = folder / "signature.txt"
    if stamp.exists() and stamp.read_text().strip() != signature:
        parser.error("Code or inputs changed. Choose a fresh --out directory.")
    stamp.write_text(signature + "\n")
    x = export(folder)
    solver = Solver(folder, signature)
    check(folder, x, solver)
    if args.sweep:
        run(args.sweep, args.workers, folder, x, solver)
        if args.sweep == "all":
            run("iv", args.workers, folder, x, solver)


if __name__ == "__main__":
    main()
