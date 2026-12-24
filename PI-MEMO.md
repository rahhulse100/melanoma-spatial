# Memo — what changed in the 19-group correction cycle

Not sent anywhere. For your review before anything goes to Dr. Liu or a journal.

## Which numbers changed

Pooling the two GSE316760 sections into one analytical group had been agreed, but
the change had only reached some of the text. This cycle derived every dependent
result from source rows and propagated it. The headline result is unchanged:
myeloid signal is more spatially organized than tumor state in 24 of 29 sections
and 16 of 19 patients, p = 5.2 × 10⁻⁴.

What moved: the non-CNS stratum from 15 of 17 to 14 of 16 (p = 2.1 × 10⁻⁴ to
4.3 × 10⁻⁴), the discovery mean from +0.171 to +0.168, the leave-one-study-out
p-values, and the weakest leave-one-out result from 5.2 × 10⁻⁴ to 1.0 × 10⁻³.
None of these changes a conclusion.

## The one result that got weaker

Dropping the largest series leaves six groups rather than seven. The mean falls
from +0.115 to +0.096 and the bootstrap interval now **includes zero**
(−0.006 to +0.195) where before it excluded zero (+0.017 to +0.209). The signed
rank p goes from 0.11 to 0.22, against a smallest attainable value of 0.031 at
six groups.

The text no longer presents this as a power limit alone. It reports the direction,
says the interval includes zero, and does not claim significance. This is the
sentence a reviewer is most likely to press on, and it is now the honest version.

## Two errors found that were not about grouping

**Figure 8.** The legend said malignant cells were lowest for both genes in both
references. For VCAN in the later reference endothelial detection is lower, 7.5%
against 9.5%. Corrected, with a sentence added that detection fractions cannot
localize the cells carrying the spatial covariance.

**Figure 7D.** The pooled GSE316760 pair had been plotted among the confirmed
repeated donors, and the legend described all of them as showing within-donor
concordance. Since mel2 and mel3 may not be one person, that was a claim the data
do not support. The pair is now drawn open, ordered last, labelled unresolved, and
excluded from the concordance statement.

## Strongest remaining limitation

**The site contrast rests on an assumption.** 15 of the 21 non-CNS sections, all
of GSE320041, carry site evidence "verify" in the map; they were coded non-CNS by
default. The non-CNS versus CNS contrast, and the claim that the asymmetry is
carried by non-CNS tissue, both depend on that default being right. The paper
already reports the site contrast as unresolved because site is confounded with
study, so this does not overturn anything, but it is a second reason for the same
caution and a reviewer may well notice it.

## What needs you

1. **Confirm the GSE320041 tissue sites** from the original records, or we keep
   the dependent interpretation narrowed as it now stands.
2. **Confirm the Figure 2 stain.** Neither series records it; the caption says
   brightfield as deposited.
3. **The single-section selection rule** is not recoverable from code or dated
   records. Several selection combinations reproduce the reported pair of
   numbers, so matching them does not recover the original rule. Either you
   remember the rule, or that sentence becomes a labelled retrospective
   sensitivity, or it comes out.
4. **The "16 of 20" reliability-adjusted count** from an earlier draft reconciles
   with neither deposited table, which give 14 of 20 and 13 of 20. The text now
   reports the reproducible counts. If you know where the 16 came from, say so;
   otherwise it stays as it is.

## Reproducibility

`python verify_manuscript.py --mode full` recomputes 43 of 46 registered claims
from source tables and compares them against the values parsed out of the
manuscript and the rendered PDF. 43 pass, none fail, three are flagged for you as
the items above. 30 tests, including 18 that deliberately corrupt the manuscript
and assert the verifier catches it.

What a reviewer can reproduce today: every group-level statistic, the
leave-one-out family, the site strata, the null-testing counts, the transfer
cohort and the cellular attribution, from a clean clone plus the result tables.
What is not yet wired up: a raw replay from GEO matrices through to the PDF.
Nobody should describe this as accession-to-PDF reproduction until that exists.

Nothing has been pushed, published or sent.
