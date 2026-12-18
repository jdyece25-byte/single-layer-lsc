# Numerical LSC optimization

The optimizer uses 91 intact fits + 128 discrete Sobol designs (219 total) for a square luminescent solar concentrator with three Franck–Condon transition series.

## Reproduce a small calculation

Tested on Windows x64 with Python 3.12.10 and GNU C++ 16.1. Put `g++` on the system path and run these commands from this directory.

```sh
python -m pip install -r requirements.txt
python run.py --sweep test
```

The driver compiles the C++ model automatically. Running `python run.py` alone checks 219 starting points against 17 targets each for solar-weighted absorption (SWA) and average visible transmittance (AVT). All 7,446 absolute residuals must be below 10⁻⁷ in fractional units.

The test also optimizes four cases at geometric gain G = 8, thickness 0.10 cm and quantum yield Q = 0.90. Each PV model is run separately for SWA = 40% and AVT = 40%. Expect four rows in `results/test.csv`, each with 219 starts.

## Inputs and design

- The 91 fitted spectra in data/fc3_91.csv preserve each complete parameter set. The duplicate entry 89 is excluded. A seeded permutation assigns the 11 PV bandgaps as evenly as possible. For traceability, the file lists the 128 grid starts first (ranks 0–127) and the fitted spectra second (ranks 128–218), with the original curve identifiers.
- A scrambled 14-dimensional Sobol sequence (seed 20261217, 30 bits, 128 points) indexes discrete levels in order. The first 12 coordinates specify three groups of four parameters. The origin energy spans 0.4–3.8 eV in 0.2 eV steps. Vibrational spacing spans 0.04–0.60 eV in 0.04 eV steps. The Huang–Rhys factor doubles from 0.125 to 4 and the Gaussian width doubles from 0.02 to 0.32 eV.
- Coordinate 13 selects one of 36 positive triples of tenths summing to one or equal thirds. Coordinate 14 selects a PV bandgap from 0.4 to 2.4 eV in 0.2 eV steps. Sorting by origin energy preserves each series and its weight.
- Each target uses all 219 rows in starts219.csv. The model sets the amplitude to match SWA or AVT. The initial peak absorption coefficient is recorded for diagnostics without a rejection threshold. When the initial PCE is at most 1e-10 percent, the solver searches for a more productive starting bandgap before BFGS. The bandgap can vary from 0.30 to 4.45 eV.
- [Solar weights](data/solar.csv) cover 416 energies from 0.30 to 4.45 eV. [Irradiance](data/irradiance.json) supplies the AM1.5G power and photon flux. The [NumericalLSC](https://github.com/TyredMayfly/NumericalLSC/blob/6f599f1bed2da5a296871a6a63d21154435b7f8b/algorithm/numerical_algorithms.py) square path distribution is integrated with 96 Gauss–Legendre nodes per interval. The model uses five emission generations, a refractive index of 1.50, zero host absorption and 300 K.

## Full calculation and interpretation

This directory runs the numerical model only. To also draw the figures, use the [figure driver](../manuscript/figure/README.md). Use `python run.py --sweep figure6` here to calculate only the 34 targets for Figures 5 and 6.

`python run.py --sweep all --workers 4` runs 8,160 main targets with 219 starts each, then 136 additional fixed-aperture targets for Figure 11. The latter use G = 8 and 64, thickness 0.10/G cm and masks 0 and 2 at Q = 90%. Run them separately with `--sweep iv`. G = 1 reuses the main grid. SWA and AVT each range from 10% to 90% in 5 percentage point steps.

| Option | Conditions |
|---|---|
| `ideal` | G = 1, 2, 4, 8, 16, 32, 64 and Q = 0.1 to 0.9 in steps of 0.1 at 0.10 cm. G = 8 also uses 0.15, 0.20, 0.25 and 0.30 cm. |
| `ere` | Same grid with all three electrical losses enabled. |
| `kmap` | All eight loss combinations at each G, Q = 0.9 and 0.10 cm. Shared targets are counted once in `all`. |

The mask sums the active terms. A value of 1 selects 1% external radiative efficiency, 2 enables series resistance and 4 enables shunt conductance. The diode ideality factor is 1.

Use `results/starts219.csv` for the optimizer inputs. `target_checks.csv` reports initial residuals and peak absorption on the energy grid. No material feasibility cutoff is applied.

## Calculation flow

Figure 3 follows the forward model in [forward.hpp](src/model/forward.hpp). The solver matches the absorption amplitude, normalizes the emission spectrum, propagates photons through five generations and passes the collected current to the single-diode model. Figure 4 follows [optimizer.cpp](src/model/optimizer.cpp) for each start and [sweep.py](src/sweep.py) for the comparisons across starts and targets.

For each complete device grid, the driver writes a second CSV ending in `-best.csv`. Each row preserves the winning target, starting rank, stationarity flag, optimized shape, log amplitude and PV bandgap. The solver reevaluates the winning design without optimization to check its PCE. The four-case test omits this file because it samples only one target per axis.

The sweep CSV reports the highest power conversion efficiency (%) across all endpoints and separately across stationary endpoints. A stationary endpoint requires efficiency above 10⁻¹⁰% and projected gradient infinity norm at most 10⁻⁴. Check `best_stationary` before interpreting the highest value. The 320-iteration search does not establish a global maximum.

The SQLite file retains every endpoint. Repeating a command reuses complete targets. Use `--out DIRECTORY` for a fresh run. Floating-point differences across platforms can change local optima.
