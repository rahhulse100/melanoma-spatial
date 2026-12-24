# Figure code

Each script draws one or more of the paper's seven figures from the tables in
`out/`. Run them from the repository root after the cluster jobs have finished:

    for f in src/figures/figure*.py; do python3 "$f" out .; done

Each takes an output directory and a destination directory, both optional
(default `out` and `.`), and writes `FigureN.png` and `FigureN.tif` at 180 mm
and 300 dpi.

| Script | Figures | Reads |
|---|---|---|
| `figure1_and_4.py` | 1 (cohort and validation), 4 (application) | main, variants, purity, radius, control |
| `figure2_organization.py` | 2 (organization asymmetry, and across spatial lag) | depth, asym, correlogram |
| `figure3_simulation.py` | 3 (null calibration, information loss and power) | simulation |
| `figure5_and_6.py` | 5 (robustness to analysis choices) | variants, pooled, asym, radius |
| `figure6_and_7.py` | 6 (stratification), 7 (cellular attribution) | asym, attrib |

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

## Reproduction

Each script reads only from `out/`, and two runs against the same `out/` tree
agree by checksum.

`out/` is written by the cluster jobs and is not committed. That is the one
real gap: the code is all here, the tables are not. Verified on 2026-12-24
against the tree recovered from the cluster, Figures 2, 3, 4 and 5 regenerate
**pixel-identical**, and Figure 1 differs only in panel B, for the reason
below.

**Which pipeline is authoritative.** `src/pipeline2_enum.py` is the one the
paper used: it enumerates the admissible torus offsets, capping the largest
arrays at 4000. `src/pipeline2.py` is an earlier variant that samples 199
offsets at random; it produced none of the published results, and tables left
in the results tree from it disagree with the paper. Read `_enum` as the
authoritative suffix throughout: the same holds for `pipeline_enum.py`,
`purity_enum.py`, `radius_enum.py` and `maskcal_enum.py`, and their
`run_*_enum.sbatch` scripts.

One defect fixed on 2026-12-24: Figure 1B plotted all 31 rows of
`section_table.csv`, including two GSE320041 sections excluded by the grid
check as Visium HD square-bin arrays, so its bars summed to 31 where panel A
of the same figure says 29. It is now drawn over the 29 analysed sections.

Figures 1 and 4 are drawn with matplotlib, the rest with plotnine.

## Figure file numbering (read before rerunning any script)

The scripts are named for the figure numbers used **before** the tissue figure was
inserted as Figure 2. The deck in `results/figs_final/` uses the **manuscript**
numbers. The two disagree from Figure 6 on, and `build.py` refreshes `tex/FigureN.png`
from `figs_final/FigureN.png` by filename, so running a script directly into
`figs_final/` silently puts an image under the wrong legend.

| Script | Its output | Deck / manuscript figure |
| --- | --- | --- |
| `figure5_and_6.py` | `Figure5.png` (robustness) | **Figure 6** |
| `figure5_and_6.py` | `Figure6.png` (stratification) | superseded — do not use |
| `figure6_and_7.py` | `Figure6.png` (stratification, corrected donors) | **Figure 7** |
| `figure6_and_7.py` | `Figure7.png` (cellular attribution) | **Figure 8** |

Render to a scratch directory and copy into `figs_final/` under the deck number:

    python3 src/figures/figure6_and_7.py release/tables /tmp/stage
    cp /tmp/stage/Figure6.png figs_final/Figure7.png
    cp /tmp/stage/Figure7.png figs_final/Figure8.png

After any figure rebuild, check each page of `melanoma-spatial-figures.pdf` against
its legend; the eight deck files must be eight distinct images.
