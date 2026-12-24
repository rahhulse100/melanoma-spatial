# Correction ledger — 2026-12-24

Every change made in this cycle, with the evidence behind it. Values were derived
from source rows by `src/recompute.py`; the historical cross-check file was used
only afterwards, as a regression fixture, never as a source for manuscript text.

## 1. Patient grouping propagated to its dependents

Pooling the two GSE316760 sections into one analytical group was agreed earlier,
but several dependent results were left at the 20-group values. Each row below was
recomputed from `release/tables/asym/asym_table.csv` joined to the canonical map.

| Location | Was | Now | Evidence |
|---|---|---|---|
| Methods, Data assembly | 20 distinct patients | 19 analytical groups | `n_groups_primary` |
| Methods, Data assembly | Four patients contribute >1 section | Five | pooled pair contributes two sections |
| Abstract | non-CNS 15 of 17, p = 2.1 × 10⁻⁴ | 14 of 16, p = 4.3 × 10⁻⁴ | `noncns_positive`, `noncns_p` |
| Results, stratification | non-CNS mean +0.198 (CI +0.127 to +0.265) | +0.196 (CI +0.123 to +0.266) | `noncns_mean`, `noncns_ci_*` |
| Results, stratification | omit largest: 7 patients, 6 positive, +0.115, CI +0.017 to +0.209, p = 0.11 | 6 patients, 5 positive, +0.096, CI −0.006 to +0.195, p = 0.22 | `omit_largest_*` |
| Results, stratification | min attainable p at n = 7 is 0.016 | at n = 6 is 0.031 | `min_attainable_p` |
| Results, stratification | other three series p = 4.2 × 10⁻⁴, 2.9 × 10⁻⁴, 1.0 × 10⁻³ | 8.4 × 10⁻⁴, 5.8 × 10⁻⁴, 1.0 × 10⁻³ | `omit_*_p` |
| Results, stratification | weakest leave-one-out p = 5.2 × 10⁻⁴ | 1.0 × 10⁻³ across all 19 runs | `logo_worst_p` |
| Results, transfer | discovery comparator +0.171 | +0.168 | `primary_mean` |
| Results, reliability | unadjusted contrast +0.171 | +0.168 | `primary_mean` |
| Figure 7D and legend | five donors shown alike | four confirmed filled, pooled pair open and dashed | linkage status in the map |

**The one change that weakens a conclusion.** Dropping the largest series now
gives a bootstrap interval that includes zero (−0.006 to +0.195), where the
seven-group version excluded it (+0.017 to +0.209). The text no longer calls this
a limit on power alone; it reports the direction and says the interval includes
zero. The prior interval was not carried across.

## 2. Pseudoreplication presentation in Figure 7D

Panel D previously showed the pooled GSE316760 pair among the confirmed repeated
donors, and the legend described all of them as showing within-donor concordance.
The donor linkage for mel2 and mel3 is unresolved, so their agreement is not
evidence about within-person variation. The pair is now drawn with open markers
and a dashed median, ordered last, labelled unresolved, and the legend and the
Results sentence both say why. Pooling limits potential pseudoreplication; it does
not assert that the two sections come from one known person.

## 3. Cellular attribution claim in Figure 8

The legend said malignant cells were lowest for both genes in both references.
Recomputed from `release/tables/attrib/`, that is false in one cell: for VCAN in
the later reference, endothelial detection is 7.5% against 9.5% for malignant.
The legend now states the exception and adds that detection fractions cannot
localize the cells carrying the spatial covariance. `malignant_lowest_everywhere`
is a registered claim whose expected value is `false`.

## 4. Figure deck numbering

The figure scripts are named for the numbering used before the tissue figure
became Figure 2, so `figure6_and_7.py` writes `Figure6.png` and `Figure7.png`
while the deck needs those as Figures 7 and 8. `build.py` refreshes the build
directory from `figs_final/` by filename, so running a script straight into
`figs_final/` puts an image under the wrong legend. This happened during this
cycle and was caught by checking the rebuilt PDF page by page. The mapping is now
documented in `src/figures/README.md`, and `figure.caption_image_match` and
`figure.deck_images_distinct` are registered claims checked in `--mode figures`.

## 5. Table 1 placement

Table 1 described the cohort but sat in the Data availability statement on the
last page. It now sits in Methods under Data assembly, where the cohort is
defined, with a patients column added, and the prose that duplicated it was cut.

## 6. Duplicate byline

A plain author line left over from replacing a placeholder was rendering as body
text between the keywords and the Introduction. The template already builds the
title block. The stray line was deleted.

## Unresolved, carried to the author

- **Site coding.** 15 of the 21 non-CNS sections, all of GSE320041, carry site
  evidence `verify` in the map and were coded non-CNS by default. The site
  contrast rests on that default. Registered as `manual.site_coding_gse320041`.
- **Stain identity.** Neither series records the stain; the caption says
  brightfield as deposited. Registered as `manual.stain_identity`.
- **Single-section selection rule.** The historical rule is not recoverable from
  code or dated records, and several selection combinations reproduce the
  reported pair of numbers, so matching them does not recover it. Registered as
  `manual.single_section_rule`.
- **Reliability-adjusted count.** The "positive in 16 of 20 patients" figure in an
  earlier draft could not be reconciled with either deposited table, which give
  14 of 20 and 13 of 20. The text now reports the reproducible counts. The origin
  of the 16 remains unknown.
