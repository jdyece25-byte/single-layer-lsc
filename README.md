# Single-layer LSC simulation data and code

This repository contains the device model, numerical results and figure scripts for a study of the practical efficiency limit of single-layer luminescent solar concentrators (LSCs). It covers photon transport, spectral optimization, and the effects of photovoltaic losses on power conversion efficiency.

## Reproduce the figures

Use Python 3.12 and run the commands from the repository root. The figure scripts read the included tables, so plotting does not require a new optimization.

```sh
python -m pip install -r "raw data/requirements.txt"
python "manuscript/figure/run.py" --figure 5
python "manuscript/figure/run.py" --figures
```

The full command writes Figures 1–11 and an additional overlap-integral plot (S2) to `results/figures219/`. See the [figure guide](manuscript/figure/README.md) for individual plots and input tables.

## Run the model

Install a C++20 compiler with `g++` on the system path. Start with the four-target test. The second command runs the full optimization and can take substantially longer.

```sh
python "raw data/run.py" --sweep test --workers 4 --out test-results
python "raw data/run.py" --sweep all --workers 4 --out full-results
```

Each target uses 91 fitted spectra and 128 discrete Sobol designs. The model applies no upper cutoff to the initial peak absorption coefficient. The main sweep covers 8,160 targets. A further 136 targets support the fixed-aperture current–voltage comparison. The [calculation guide](raw%20data/README.md) describes the inputs, model assumptions and stationarity checks.

## What the data contain

- [Fitted spectra](raw%20data/data/fc3_91.csv) contain parameters derived from 91 distinct luminophore spectra in the [de Bruin and van Sark study](https://doi.org/10.1002/adpr.202400068).
- [Model validation](manuscript/figure/Figure%2002%20-%20FC%20Validation/scores.csv) includes full-fit losses and the median losses from 100 repeats of each cross-validation scheme.
- [Optimization results](manuscript/figure/common/targets219.csv) record the highest efficiency found at each main target and whether the selected solution met the stationarity criterion. A full rerun saves the final state of each optimization locally.

The release provides derived data and model inputs. The original third-party spectral databases and publication records are not redistributed here.

## Citation

*Single-layer LSC simulation data and code*, version 1.0.0 (2026). [GitHub release](https://github.com/jdyece25-byte/single-layer-lsc/releases/tag/v1.0.0).

