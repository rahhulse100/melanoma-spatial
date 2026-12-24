# Spatial association testing in melanoma Visium sections

Code for *Calibrated inference for spot-level tumour-to-immune spatial
association in melanoma*. The repository contains the analysis pipeline, the
lattice simulations behind the calibration and power figures, and the scripts
that regenerate every number and figure in the manuscript.

The question the pipeline answers is how reliably a spot-level correlation
between a tumour cell-state score and a neighbourhood immune score can be
tested, given that expression in tissue is spatially smooth and spots are
therefore not independent. The answer is supplied as a calibrated null, a
closed-form effective sample size, and a per-section minimum detectable effect.

## Layout

```
src/            analysis scripts, one per step; each writes one result row per section
manifests/      the 31 candidate sections with their GEO URLs, patient and tissue site
out/            per-section outputs and the concatenated tables (created by the jobs)
figures/        figures, generated from the tables alone
```

## Pipeline

Each step is a Slurm array job over sections. A step writes one CSV per
section; the table for an analysis is the concatenation of those files.

| Step | Script | Job | Output |
|---|---|---|---|
| Fetch matrices and positions from GEO | `fetch.py` | - | `data/<section>/` |
| Scoring, Moran's *I*, torus-shift null, permutation comparator | `pipeline_enum.py` | `run_array_enum.sbatch` | `results/enum/` |
| Analysis variants (state definition, rings, selection quantile) | `pipeline2_enum.py` | `run_grid_enum.sbatch` | `results/enum/` |
| Expression-matched nulls | `asym.py` | `run_asym.sbatch` | `out/asym/` |
| Depth residualisation | `depth.py` | `run_depth.sbatch` | `out/depth/` |
| Purity adjustment by partial correlation | `purity_enum.py` | `run_purity_enum.sbatch` | `results/enum/` |
| Physical-distance neighbourhoods | `radius_enum.py` | `run_radius_enum.sbatch` | `results/enum/` |
| Stromal and keratinocyte positive controls | `control2.py` | `run_control2.sbatch` | `out/control/` |
| Null calibration and power on real masks | `maskcal_enum.py` | `run_maskcal_enum.sbatch` | `results/enum/` |
| Compartment-resolved spatial correlogram | `correlogram.py` | `run_corr.sbatch` | `out/correlogram/` |
| Lattice simulations | `simulate.py` | `run_sim.sbatch` | `out/simulation/` |
| Cross-variant pooling with duplicate detection | `pool.py` | - | `out/pooled_table.csv` |

**Which scripts produced the published results.** The table above names the
`_enum` scripts. These enumerate the admissible torus offsets deterministically.
The unsuffixed siblings (`pipeline.py`, `pipeline2.py`, `maskcal.py`,
`purity.py`, `radius.py`) sample offsets at random with `--n-perm`, and none of
them produced a number reported in the manuscript as a driver. `pipeline.py` is
still imported as a library by `pipeline2_enum.py`, which takes `HEX`,
`torus_shift`, `morans_I`, `zs` and the signature definitions from it; only its
command-line entry point is unused. Running an unsuffixed script will give
different p-values from the published tables, because a sampled null of 199
draws cannot resolve a p-value below 1/200.

`sectionio.py` holds the position-file reader and the hexagonal-grid check that
excludes Visium HD sections. `src/figures/` draws every figure from the tables
alone; see the README there for which script makes which figure.
`src/build_pdf.py` turns the manuscript markdown and the figures into three
documents: the manuscript, a figure supplement, and a combined paper with each
figure placed at its first citation.

## Reproducing

```bash
python3 src/fetch.py --manifest manifests/manifest.tsv --outdir data
sbatch --array=0-30   src/run_array.sbatch
sbatch --array=0-123  src/run_grid.sbatch      # variant x section
sbatch --array=0-30   src/run_asym.sbatch
sbatch --array=0-30   src/run_depth.sbatch
sbatch --array=0-30   src/run_purity.sbatch
sbatch --array=0-30   src/run_radius.sbatch
sbatch --array=0-30   src/run_control2.sbatch
sbatch --array=0-30   src/run_maskcal.sbatch
sbatch --array=0-30   src/run_corr.sbatch
sbatch --array=0-1    src/run_sim.sbatch
python3 src/pool.py out
for f in src/figures/figure*.py; do python3 "$f"; done
python3 src/build_pdf.py
```

The manifest holds 31 sections on lines 2 to 32, so every per-section array is
`0-30`. Two of the 31 are Visium HD and fail the grid check by design, leaving
29 analysable sections; their failure is recorded per section rather than
aborting the array. The variant array is indexed as variant x section, so it
needs `0-123` rather than `0-30`.

## Notes on the statistics

**The torus shift respects the lattice parity.** On a standard Visium array the
sum of array row and array column has constant parity, so a translation maps
the lattice onto itself only when the two offsets sum to an even number.
Offsets are drawn subject to that constraint. A generator that forces one
offset even and draws the other freely yields an inadmissible shift about half
the time, and samples only one of the two translation families; the published
results were regenerated after correcting this.

**The neighbourhood is the first and second rings together**, eighteen spots.
`hex_neighbours(ring=2)` returns the union of rings 1 and 2, so concatenating
it with ring 1 would weight the first ring twice; the neighbourhood mean
deduplicates. `hex_neighbours` branches only on ring 1 and cannot return a
third ring. `correlogram.py` builds true disjoint rings by breadth-first search
on the hex adjacency graph, giving 6k offsets at ring k.

**Two naive comparators are reported.** `pipeline.py` computes both a genuine
label-permutation p-value and the asymptotic Spearman p-value, which is the
large-sample limit of that permutation distribution. Both make the
independence assumption the torus shift is designed to avoid.

**p-values use (count + 1) / (ndraw + 1)** throughout, and rejection is at a
strict `p < 0.05`. With 99 draws the attainable levels are multiples of 0.01,
so the realised level is 0.04 rather than 0.05.

**The null is evaluated on the overlap.** A shifted field is compared with the
unshifted one only where the two overlap, so each null draw uses a subset of
the spots contributing to the observed statistic. This widens the null and
makes the test conservative by an amount set by the mask geometry.

**Random-effects pooling is weighted by the torus-null dispersion**, which under
the null coincides with the standard error of a correlation but is not the
sampling variance of the observed estimate.

## Requirements

Python 3.11 with scanpy 1.9.8, anndata, numpy, pandas, scipy. On the cluster
these come from `module load scanpy/1.9.8-foss-2023a`.

## Data

All sections are public, from GEO series GSE320041, GSE250636, GSE271422 and
GSE316760. `manifests/manifest.tsv` carries the per-section download URLs.
No new human tissue was collected.

## Contact for data download

`fetch.py` identifies itself to NCBI as its guidance asks. Set your address
before fetching:

```bash
export MELSPAT_CONTACT="you@example.edu"
```

## Revision of 2026-12-24

`src/pipeline_enum.py` and `src/pipeline2_enum.py` now route the shift p-value
through `shift_pvalue()`, which returns missing (with a reason) when the
observed statistic is non-finite, and drops non-finite null draws from the
denominator. Before this, an undefined observed correlation produced
p = 1/(n+1); GSM9532660 under the `pham_r2` variant reported p = 0.00025 from
4000 draws with no defined rho. No published count changes, because the
analysis already restricted to the 86 section-tests with a defined statistic.

`tests/test_shift_null.py` covers constant observed fields, invalid shifted
fields, insufficient overlap, no valid shifts, the overlap boundary at exactly
50 spots, ties, and the attainable-p floor. Run with
`python3 -I -m pytest tests/test_shift_null.py -q`.

Note that `src/maskcal_enum.py` is **not** the deployed tissue procedure: it
caps its null at 199 evenly spaced shift maps, discards shifts leaving exactly
50 overlapping spots (the deployed test retains them), and scores association
by a standardized rank-score product rather than `scipy.stats.spearmanr`. The
manuscript describes it as a closely related procedure on real masks.
