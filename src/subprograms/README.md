# Myeloid program decomposition

These scripts produce the seven-program decomposition and its donor-level
inference. They were run outside the Slurm pipeline and were missing from this
repository until 2026-12-24, so the Results section on program decomposition
could not previously be reproduced from the repository alone.

| Script | Produces |
|---|---|
| `run_subprograms.py` | per-section program scores, split-half reliability |
| `run_subprograms2.py` | the same across the three state-axis variants |
| `infer_subprograms.py` | donor-level inference, kill conditions, BH over 14 tests |
| `infer_v2.py` | donor-level inference on the corrected neighbourhood, BH over 21 |
| `attrib_v2.py`, `angio_dissect.py`, `confound_check.py`, `stroma_control.py` | attribution and confounder checks |

The primary program contrast is IFN_IFNG minus Angiogenic at donor level, from
`subprogram_v2.csv` restricted to `variant == "zscore_r2"`, pivoted by donor,
with a 20,000-draw donor bootstrap seeded 20261223. That reproduces exactly:
+0.1535, 95% CI +0.0849 to +0.2220, positive in 17 of 20 donors, p = 2.61e-4
under the two-patient reading of GSE316760, and +0.1543, +0.0828 to +0.2254,
16 of 19, p = 5.23e-4 under the pooled reading used in the manuscript.

Not reproducible from the deposited tables: the "positive in N patients" count
for the reliability-adjusted contrast comes from a weighted-least-squares
pooling across gene-count draws whose per-patient values were not retained.
The deposited disattenuated tables give 13 of 19 (depth-residualized) and
12 of 19 (raw), which is what the manuscript now reports.
