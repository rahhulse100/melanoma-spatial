#!/usr/bin/env python3
"""Pool per-section results across analysis variants.

Two things are pooled: (1) how often a section is called significant under the
naive null versus the autocorrelation-preserving torus-shift null, per variant
and overall; (2) the per-section association rho, combined by DerSimonian-Laird
random effects, which reports tau^2 and I^2 rather than assuming one true value.
"""
import os, sys
import numpy as np, pandas as pd

OUT = sys.argv[1] if len(sys.argv) > 1 else "out"

def dersimonian_laird(y, se):
    ok = np.isfinite(y) & np.isfinite(se) & (se > 0)
    y, se = y[ok], se[ok]
    if len(y) < 2:
        return dict(k=len(y), mu=np.nan, se=np.nan, Q=np.nan, tau2=np.nan, I2=np.nan)
    w = 1.0 / se**2
    mu_f = (w * y).sum() / w.sum()
    Q = (w * (y - mu_f) ** 2).sum()
    df = len(y) - 1
    C = w.sum() - (w**2).sum() / w.sum()
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    ws = 1.0 / (se**2 + tau2)
    mu = (ws * y).sum() / ws.sum()
    return dict(k=len(y), mu=mu, se=np.sqrt(1 / ws.sum()), Q=Q, tau2=tau2,
                I2=max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0)

g = pd.read_csv(os.path.join(OUT, "variants", "grid_table.csv"))
# rows without an observed rho are sections the pipeline could not analyse
# (non-hex grids); they are not tests and must not enter any denominator.
g = g[g.rho_state_nbmyeloid.notna()]

# Variants that are computationally identical must not be pooled twice.
# hex_neighbours() branches only on ring == 1, so rings=2 and rings=3 give the
# same neighborhood; zscore_r3 duplicates zscore_r2 exactly.
num = [c for c in g.select_dtypes("number").columns if c != "rings"]
seen, dup = {}, []
for v, d in g.groupby("variant"):
    key = d.set_index("section_id")[num].sort_index().round(12).to_csv()
    if key in seen:
        dup.append((v, seen[key]))
    else:
        seen[key] = v
if dup:
    for v, orig in dup:
        print(f"DUPLICATE variant dropped: {v} is identical to {orig}")
    g = g[~g.variant.isin([v for v, _ in dup])]
    print()
rows = []
for v, d in g.groupby("variant"):
    n_nai = int(d.p_naive.notna().sum()); n_tor = int(d.p_torus_shift.notna().sum())
    s_nai = int((d.p_naive < 0.05).sum());  s_tor = int((d.p_torus_shift < 0.05).sum())
    dl = dersimonian_laird(d.rho_state_nbmyeloid.values, d.se_rho_shift.values)
    rows.append(dict(variant=v, n_sections=len(d),
                     sig_naive=s_nai, n_naive=n_nai, pct_naive=100*s_nai/max(n_nai,1),
                     sig_torus=s_tor, n_torus=n_tor, pct_torus=100*s_tor/max(n_tor,1),
                     **{f"dl_{k}": val for k, val in dl.items()}))
P = pd.DataFrame(rows)
DEST = os.path.join(OUT, "pooled_table.csv")
P.to_csv(DEST, index=False)
# The headline pool runs over the three variants of the STATE AXIS. zscore_r3
# varies the neighbourhood size instead, and its per-section correlations agree
# with zscore_r2 at Spearman 0.985, so folding it in would weight the z-score
# family three to one against the published-threshold definition without adding
# independent information. It is reported on its own row and in the radius
# analysis, which covers the same axis in physical units.
STATE_VARIANTS = ["pham_r2", "zscore_r2", "zscore_q50"]
Pp = P[P.variant.isin(STATE_VARIANTS)]
tot_sn, tot_nn = int(Pp.sig_naive.sum()), int(Pp.n_naive.sum())
tot_st, tot_nt = int(Pp.sig_torus.sum()), int(Pp.n_torus.sum())
print(P[["variant","n_sections","sig_naive","n_naive","sig_torus","n_torus",
         "dl_k","dl_mu","dl_tau2","dl_I2"]].to_string(index=False,
      float_format=lambda x: f"{x:.3f}"))
print()
print(f"POOLED naive   (3 state variants): {tot_sn}/{tot_nn} = {100*tot_sn/tot_nn:.1f}%")
print(f"POOLED spatial (3 state variants): {tot_st}/{tot_nt} = {100*tot_st/tot_nt:.1f}%")
print("wrote", DEST)
