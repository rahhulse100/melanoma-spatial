# Verifying this manuscript

Fast path, no cluster and no credentials. The tables the table checks need ship
in `verification_data/` and are the default data root, so a fresh clone verifies
with nothing but the manuscript path:

    python verify_manuscript.py --manuscript /path/to/manuscript.md
    python verify_manuscript.py --mode figures
    python verify_manuscript.py --mode full --pdf melanoma-spatial-complete.pdf
    python -m pytest -q

`verify_manuscript.py` reads `claims/registry.json`, pulls each published value
out of the manuscript with that claim's anchor, recomputes the same quantity from
source tables with `src/recompute.py`, and compares the two. The expected and the
computed value come from different places by construction, so a claim cannot pass
by being compared with itself. The recomputation does not read the manuscript,
and it does not read the historical cross-check file.

## What the statuses mean

| Status | Meaning |
|---|---|
| PASS | recomputed and published agree within the claim's tolerance |
| FAIL | they disagree |
| SKIP | outside the requested mode |
| BLOCKED | a required input or anchor was missing, so nothing was checked |
| MANUAL | needs a human; never evidence of correctness |

The counts always sum to the registry total, and the verifier prints what
fraction of claims was actually tested. A missing file, an empty registry, a
duplicated claim id, an exception or zero executed checks can never produce a
success: those paths exit non-zero.

Exit codes: `0` success for the requested scope, `1` any FAIL, `2` anything
BLOCKED, `3` nothing executed or the counts failed to reconcile. `--strict` also
fails on SKIP and MANUAL, so a release run cannot pass while manual items are
outstanding.

## Current state

From a fresh clone with only the shipped tables and the manuscript path:
41 PASS, 0 FAIL, 2 SKIP (figure checks, which need the rendered deck), 0 BLOCKED,
3 MANUAL, 46 total.

With the figure deck and rendered PDF also supplied, `--mode full` gives
43 PASS, 0 FAIL, 0 SKIP, 0 BLOCKED, 3 MANUAL, 46 total. The rendered PDF agrees on 33 claims and could not
be located for 6, which is reported rather than counted as agreement. The three
MANUAL items are the site coding of GSE320041, the stain identity in Figure 2 and
the historical single-section selection rule.

## Scope, honestly

The manuscript source is deliberately not in the repository; pass it with
`--manuscript`. The figure deck and the rendered PDF are not in it either, so
`--mode figures` and the PDF comparison need `--figdir`, `--figures-pdf` and
`--pdf`.

**Tables mode** recomputes group-level statistics, the leave-one-out family, the
site strata, the null-testing counts, the transfer cohort and the cellular
attribution from the shipped per-section tables. It does not re-derive those
tables from spot-level data.

**Figures mode** checks that the eight deck files are eight distinct images and
that each page of the figures PDF carries the legend for the figure drawn on it.
It does not yet re-render every panel from its source table and compare plotted
series; a pre-rendered PNG copied into a new PDF would pass the current check.
That is the main gap.

**Full mode** currently runs tables and figures together. A raw replay from GEO
matrices through QC, signatures, spatial graphs and simulations is not wired into
this entry point; the pipeline scripts under `src/` do that work and are driven
separately. Until that is connected, nobody should describe this as
accession-to-PDF reproduction.

## Tests

`tests/test_verifier.py` breaks one thing at a time and asserts the named claim
fails with a non-zero exit: stale values restored in the text, separate labels
reinstated in one analysis while the primary stays correct, a changed
denominator, an altered interval endpoint, a wrong p-value, a duplicated
accession in the map, a grouping that no longer gives 19 groups, a missing input,
an orphan claim, an empty registry and duplicate claim ids. It also asserts the
clean fixture passes, that a difference confined to the last printed digit still
passes, that the counters sum to the registry and that strict mode refuses to
pass while manual items remain.

`tests/test_shift_null.py` covers the enumerated shift null: an undefined
observed statistic yielding a missing p rather than 1/(n+1), invalid draws
dropped from the denominator, the all-invalid case, the attainable-p floor and
the overlap boundary at 49, 50 and 51 spots.

30 tests, all passing.
