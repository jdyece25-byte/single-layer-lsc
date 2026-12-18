# Reproduce Figures 1–11 and S2

Run these commands in this directory with Python 3.12.

```sh
python -m pip install -r "../../raw data/requirements.txt"
python run.py --figures
```

Outputs go to `results/figures219/`. Use `python run.py --figure 5` for one figure or `python run.py --s2` for the supplement. Each numbered folder also has a standalone entry point. Run `python plot.py --out OUTPUT_DIRECTORY` from that folder. Keep the relative locations of this directory and [raw data](../../raw%20data/README.md).

## Inputs included with the figures

- Figure 1 uses annual counts. Figure 2 uses 91 full fits and 100 repetitions each of random fivefold and tenfold cross-validation in `scores.csv`. These scores are independent of the device optimization.
- Figures 3 and 4 show the forward calculation and optimization.
- Figures 5–11 and S2 share the 8,160 target winners in `common/targets219.csv`. Each target used 91 intact fits + 128 discrete Sobol designs. There was no initial absorption cutoff.
- Figures 5 and 6 show SWA and AVT separately using `common/spectra219.npz`. They share the power and reabsorption table `common/balance219.csv` with Figure 10.
- Figure 11 uses `iv219.csv` for the six fixed-aperture designs. The middle stage adds series resistance to each first-stage design. Figure S2 uses `peaks219.csv` for 126 optima.

## Recalculate the device model

See the [calculation guide](../../raw%20data/README.md) for compiler requirements. The commands below write to a separate directory.

```sh
python run.py --sweep test --out rerun
python run.py --sweep figure6 --out rerun
python run.py --sweep all --out rerun
python run.py --figure 11 --results rerun/all.csv --out rerun
```

The test runs four targets. The option `figure6` computes the 34 targets for Figures 5 and 6. The full run computes 8,160 main targets and 136 additional fixed-aperture targets, then draws Figures 5–11 and S2. Keep `starts.sqlite` and `iv.csv` alongside `all.csv`. Use `--workers` to set concurrency. Rerunning a command resumes completed targets.
