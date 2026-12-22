# Figure code

Each script draws one or more figures from the tables in `out/`. They were
written as analysis cells and are kept here as recovered, with the data paths
pointing at the published table locations; adjust the paths at the top of each
to your own `out/` layout before running.

| Script | Figures | Reads |
|---|---|---|
| `figure1_and_4.py` | 1 (cohort and validation), 4 (application) | section, grid, purity, radius, control |
| `figure2_organisation.py` | 2 (organisation asymmetry) | grid, asym, depth |
| `figure3_calibration.py` | 3 (null calibration on a lattice) | null_simulation |
| `figure5_and_6.py` | 5 (robustness to analysis choices), 6 (stratification) | grid, pooled, asym, radius |
| `figure7_power.py` | 7 (power and effective sample size) | fig7_simulation |
| `figure8_correlogram.py` | 8 (asymmetry across spatial lag) | correlogram |

`figure3_calibration.py` and `figure7_power.py` read the outputs of
`src/simulate.py`. `figure7_power.py` expects columns named `morans_I` and
`sd_tor`; `simulate.py` writes `I` and `n_eff_torus`, so derive them with
`morans_I = I` and `sd_tor = sqrt(1/(n_eff_torus - 1))`.

Figures 1 to 7 use plotnine at 180 mm width with Liberation Sans and are
assembled from panels into a single raster. Figure 8 uses matplotlib.
