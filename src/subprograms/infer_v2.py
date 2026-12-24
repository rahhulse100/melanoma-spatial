#!/usr/bin/env python3
"""Donor-level inference, corrected neighbourhood, full 21-test secondary family."""
import numpy as np, pandas as pd
from scipy import stats
rng = np.random.default_rng(20261223)
AB = {"GSM7983359":"GSE250636_A","GSM7983360":"GSE250636_A","GSM7983366":"GSE250636_A",
      "GSM7983358":"GSE250636_B","GSM7983361":"GSE250636_B","GSM7983362":"GSE250636_B",
      "GSM7983363":"GSE250636_B","GSM7983364":"GSE250636_B","GSM7983365":"GSE250636_B"}
PRIMARY = "zscore_r2"

def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p)
    q = np.full(p.shape, np.nan); v = p[ok]; n = len(v)
    o = np.argsort(v); adj = np.minimum.accumulate((v[o]*n/np.arange(1, n+1))[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(adj, 0, 1); q[ok] = out
    return q

def dt(g, B=20000):
    g = g.dropna(); n = len(g)
    if n < 6: return dict(n=n, mean=g.mean(), lo=np.nan, hi=np.nan, pos=int((g>0).sum()), p=np.nan)
    bs = np.array([rng.choice(g.values, n, replace=True).mean() for _ in range(B)])
    return dict(n=n, mean=g.mean(), lo=np.percentile(bs,2.5), hi=np.percentile(bs,97.5),
                pos=int((g>0).sum()), p=stats.wilcoxon(g.values)[1])

meta = pd.read_csv("/home/claude/results/depth_table.csv")[["section_id","patient_id"]]
pid = dict(zip(meta.section_id, meta.patient_id))
d = pd.read_csv("/home/claude/results/subprog/subprogram_v2.csv")
d["donor"] = d.section_id.map(lambda x: AB.get(x, pid.get(x, x)))
print("sections %d | donors %d | variants %s"
      % (d.section_id.nunique(), d.donor.nunique(), sorted(d.variant.unique())))

print("\n" + "="*78); print("PRIMARY TEST (variant %s, corrected neighbourhood)" % PRIMARY)
w = d[d.variant == PRIMARY].pivot_table(index="donor", columns="program", values="assoc")
if {"IFN_IFNG","Angiogenic"} <= set(w.columns):
    r = dt(w["IFN_IFNG"] - w["Angiogenic"])
    print(f"  IFNG minus Angiogenic  n={r['n']} mean{r['mean']:+.4f} "
          f"[{r['lo']:+.4f},{r['hi']:+.4f}] >0 {r['pos']}/{r['n']} p={r['p']:.4g}")
    print(f"  -> {'H1 supported' if r['p']<0.05 else 'H1 NOT supported'}")

print("\n" + "="*78); print("SECONDARY FAMILY: 3 state definitions x 7 programs = 21 tests, BH over 21")
rows = []
for v in sorted(d.variant.unique()):
    for p_ in sorted(d.program.unique()):
        s = d[(d.variant==v) & (d.program==p_)]
        if s.empty: continue
        rows.append(dict(variant=v, program=p_, reliability=s.reliability.median(),
                         **dt(s.groupby("donor").assoc.mean())))
R = pd.DataFrame(rows); R["q_BH"] = bh(R.p.values)
print(f"  tests in family: {len(R)}")
for _, r in R.sort_values("p").iterrows():
    sig = "*" if r.q_BH < 0.05 else " "
    print(f" {sig} {r.variant:<11} {r.program:<13} n={int(r.n):<3} mean{r['mean']:+.4f} "
          f"[{r.lo:+.4f},{r.hi:+.4f}] p={r.p:.3g} q={r.q_BH:.3g}")
R.to_csv("/home/claude/results/subprog/subprogram_v2_inference.csv", index=False)
print("\n  survive BH q<0.05:", R[R.q_BH<0.05].program.tolist() or "none")

print("\n" + "="*78); print("v1 (ring1, tumour spots) vs v2 (ring2, all spots) -- how much did it move?")
try:
    v1 = pd.read_csv("/home/claude/results/subprog/subprogram_sections.csv")
    v1 = v1[v1.status=="ok"][["section_id","program","assoc"]].rename(columns={"assoc":"v1"})
    v2 = d[d.variant==PRIMARY][["section_id","program","assoc"]].rename(columns={"assoc":"v2"})
    m = v1.merge(v2, on=["section_id","program"])
    print(f"  matched rows {len(m)}  Spearman(v1,v2) = "
          f"{stats.spearmanr(m.v1, m.v2).statistic:.3f}")
    for p_ in sorted(m.program.unique()):
        s = m[m.program==p_]
        print(f"    {p_:<13} mean v1 {s.v1.mean():+.4f}  v2 {s.v2.mean():+.4f}  "
              f"delta {s.v2.mean()-s.v1.mean():+.4f}")
except Exception as e:
    print("  comparison unavailable:", e)
