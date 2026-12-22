#!/usr/bin/env python3
"""Figure 8: the organisation asymmetry across spatial lag.

Reads the correlogram table written by src/correlogram.py and draws the
compartment decay curves and the per-ring paired comparison.
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

D = pd.read_csv("out/correlogram/correlogram_table.csv")
D = D[D.morans_I.notna()]
FIELDS = [("stroma_all", "stroma", "#8172B3"),
          ("myeloid_all", "myeloid, all spots", "#4C72B0"),
          ("myeloid_tumour", "myeloid, tumour", "#55A868"),
          ("state", "tumour state", "#C44E52"),
          ("lineage_tumour", "tumour lineage", "#DD8452"),
          ("kera_all", "keratinocyte", "#999999")]

med = D.pivot_table(index="ring", columns="field", values="morans_I", aggfunc="median")
rings = sorted(D.ring.unique())
cnt, pvals, nsec = [], [], []
for r in rings:
    w = D[D.ring == r].pivot_table(index="section_id", columns="field", values="morans_I")
    a, b = w["myeloid_tumour"].values, w["state"].values
    ok = ~(np.isnan(a) | np.isnan(b)); a, b = a[ok], b[ok]
    cnt.append(int((a > b).sum())); nsec.append(len(a)); pvals.append(wilcoxon(a, b).pvalue)

fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, 3.0))
for f, lab, col in FIELDS:
    if f in med:
        axA.plot(med.index, med[f], marker="o", ms=3, lw=1.3, color=col, label=lab)
axA.set_xlabel("ring (lag)"); axA.set_ylabel("median Moran's $I$")
axA.set_xticks(rings)
axA.legend(fontsize=7, frameon=False, loc="upper right", handlelength=1.4,
           borderpad=0.2, labelspacing=0.25)
axA.margins(0.05); axA.set_ylim(-0.02, 0.70)

axB.bar(rings, cnt, color="#55A868", width=0.65)
axB.axhline(nsec[0] / 2, ls=":", lw=0.9, color="#6B6B6B")
for r, c, p in zip(rings, cnt, pvals):
    if p < 0.05:
        axB.text(r, c + 0.4, "*", ha="center", fontsize=8)
axB.set_xlabel("ring (lag)"); axB.set_ylabel(f"sections, myeloid > state (of {nsec[0]})")
axB.set_xticks(rings); axB.set_ylim(0, nsec[0] + 3)

fig.tight_layout(); fig.savefig("figures/Figure8.png", dpi=400)
print("ring  myeloid>state   p")
for r, c, n, p in zip(rings, cnt, nsec, pvals):
    print(f"{r:>4}  {c:>2}/{n:<2}  {p:.2e}")
