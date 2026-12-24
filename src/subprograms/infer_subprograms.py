#!/usr/bin/env python3
"""Donor-level inference for the prespecified myeloid subprogram analysis.

Follows PRESPEC-myeloid-subprograms.md. Kill conditions are evaluated BEFORE
the primary test and can stop it. Every program is reported whether or not it
reaches significance.
"""
import sys
import numpy as np, pandas as pd
from scipy import stats

AB = {"GSM7983359": "GSE250636_A", "GSM7983360": "GSE250636_A", "GSM7983366": "GSE250636_A",
      "GSM7983358": "GSE250636_B", "GSM7983361": "GSE250636_B", "GSM7983362": "GSE250636_B",
      "GSM7983363": "GSE250636_B", "GSM7983364": "GSE250636_B", "GSM7983365": "GSE250636_B"}

def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p)
    q = np.full(p.shape, np.nan); v = p[ok]; n = len(v)
    o = np.argsort(v); r = np.empty(n, int); r[o] = np.arange(1, n + 1)
    adj = np.minimum.accumulate((v[o] * n / r[o])[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(adj, 0, 1); q[ok] = out
    return q

def donor_test(d, col, rng, B=20000):
    g = d.groupby("donor")[col].mean().dropna()
    n = len(g)
    if n < 6: return dict(n=n, mean=g.mean(), lo=np.nan, hi=np.nan,
                          pos=int((g > 0).sum()), p=np.nan)
    bs = np.array([rng.choice(g.values, n, replace=True).mean() for _ in range(B)])
    return dict(n=n, mean=g.mean(), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5),
                pos=int((g > 0).sum()), p=stats.wilcoxon(g.values)[1])

def main(sections_csv, out_csv):
    rng = np.random.default_rng(20261223)
    d = pd.read_csv(sections_csv)
    d = d[d.status == "ok"].copy()
    # Donor ids come from the frozen pipeline's patient_id (WU/YU codes for
    # GSE320041), with the GEO-corrected GSE250636 A/B map applied on top.
    # Keying on section_id alone would split WU1384 and WU2130 replicate pairs.
    meta = pd.read_csv("/home/claude/results/depth_table.csv")[["section_id", "patient_id"]]
    pid = dict(zip(meta.section_id, meta.patient_id))
    d["donor"] = d.section_id.map(lambda x: AB.get(x, pid.get(x, x)))
    miss = sorted(set(d.section_id) - set(pid))
    if miss: print("  WARNING sections absent from depth_table:", miss)
    print(f"sections with usable rows: {d.section_id.nunique()}  donors: {d.donor.nunique()}")

    print("\n" + "=" * 76); print("KILL CONDITIONS (evaluated before the primary test)")
    w = d.pivot_table(index=["section_id", "donor"], columns="program", values="assoc")
    both = w[["IFN_IFNG", "Angiogenic"]].dropna()
    k1_donors = both.reset_index().donor.nunique()
    k1 = k1_donors >= 15
    print(f"  K1 donors with both IFNG and Angiogenic : {k1_donors}/20 -> "
          f"{'PASS' if k1 else 'FIRES: underpowered, primary not run'}")
    r = d.dropna(subset=["rho_IFNG_Angio"]).groupby("section_id").rho_IFNG_Angio.first()
    k2_frac = float((r.abs() > 0.8).mean()) if len(r) else np.nan
    k2 = k2_frac <= 0.5
    print(f"  K2 |rho(IFNG,Angio)| > 0.8 in {k2_frac:.0%} of sections -> "
          f"{'PASS' if k2 else 'FIRES: programs not separable'} (median |rho| {r.abs().median():.2f})")
    rel = d.groupby("program").reliability.median()
    k3_bad = rel[rel < 0.2].index.tolist()
    print(f"  K3 programs with median reliability < 0.2: {k3_bad or 'none'}")
    print("     median reliability by program:")
    for pname, v in rel.sort_values(ascending=False).items():
        print(f"       {pname:<14} {v:.3f}{'   <- too noisy, no claim' if v < 0.2 else ''}")

    print("\n" + "=" * 76); print("PRIMARY TEST (one, prespecified)")
    if not (k1 and k2):
        print("  NOT RUN: a kill condition fired.")
    else:
        b = both.reset_index().copy(); b["diff"] = b.IFN_IFNG - b.Angiogenic
        res = donor_test(b, "diff", rng)
        print(f"  IFNG assoc minus Angiogenic assoc, donor level")
        print(f"  n={res['n']}  mean{res['mean']:+.4f} [{res['lo']:+.4f},{res['hi']:+.4f}] "
              f">0 in {res['pos']}/{res['n']}  p={res['p']:.4g}")
        print(f"  -> {'DIFFERENT (H1 supported)' if res['p'] < 0.05 else 'NOT DISTINGUISHABLE (H1 not supported)'}")

    print("\n" + "=" * 76); print("SECONDARY: every program, reported whether or not significant")
    rows = []
    for pname in sorted(d.program.dropna().unique()):
        s = d[d.program == pname]
        for col in ["assoc", "I_program"]:
            r_ = donor_test(s, col, rng)
            rows.append(dict(program=pname, quantity=col, **r_,
                             reliability=s.reliability.median()))
    R = pd.DataFrame(rows)
    R["q_BH"] = np.nan
    m = R.quantity == "assoc"
    R.loc[m, "q_BH"] = bh(R.loc[m, "p"].values)
    for _, r_ in R[m].sort_values("p").iterrows():
        flag = "" if r_.reliability >= 0.2 else "  (reliability < 0.2, no claim)"
        print(f"  {r_.program:<14} assoc n={int(r_.n):<3} mean{r_['mean']:+.4f} "
              f"[{r_.lo:+.4f},{r_.hi:+.4f}] >0 {int(r_.pos)}/{int(r_.n)} "
              f"p={r_.p:.3g} q={r_.q_BH:.3g}{flag}")
    R.to_csv(out_csv, index=False)
    print("\nwrote", out_csv)

if __name__ == "__main__":
    main(*sys.argv[1:3])
