# Figure code

Each script draws one or more of the paper's six figures from the tables in
`out/`. Run them from the repository root after the cluster jobs have finished:

    python3 src/figures/figure2_organisation.py out .
    python3 src/figures/figure3_simulation.py out .

Each takes an output directory and a destination directory, both optional
(default `out` and `.`), and writes `FigureN.png` and `FigureN.tif` at 180 mm
and 300 dpi.

| Script | Figures | Reads |
|---|---|---|
| `figure1_and_4.py` | 1 (cohort and validation), 4 (application) | main, variants, purity, radius, control |
| `figure2_organisation.py` | 2 (organisation asymmetry, and across spatial lag) | depth, asym, correlogram |
| `figure3_simulation.py` | 3 (null calibration, information loss and power) | simulation |
| `figure5_and_6.py` | 5 (robustness to analysis choices), 6 (stratification) | variants, pooled, asym, radius |

`figure3_simulation.py` reads both outputs of `src/simulate.py` and recomputes
Moran's *I* for its lattice panels with the same hex offsets and weighting that
`simulate.py` uses, so the values printed on the panels are on the same scale as
the simulation's own `morans_I` column.

All figures use plotnine at 180 mm width with Liberation Sans, and are assembled
from rendered panels onto a single raster with each row centred on the page.

Panel jitter is precomputed from an explicit seed rather than left to
`geom_jitter`. plotnine's `position_jitter` tests its seed with `if not
random_state`, so a seed of `0` is treated as unset and the global RNG is used
instead, which does not reproduce across runs.

## Status

`figure2_organisation.py` and `figure3_simulation.py` reproduce Figures 2 and 3
of the paper exactly from `out/`.

`figure1_and_4.py` and `figure5_and_6.py` have not yet been ported: they still
read from hard-coded sandbox paths rather than `out/`, assemble panel rows flush
left rather than centred, and `figure1_and_4.py` loads a plotting helper from a
path that only exists in the authoring environment. They therefore do not
reproduce Figures 1, 4, 5 and 6 as published. Porting them is the remaining work
before this repository is a complete reproduction.
