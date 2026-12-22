"""Lattice simulations behind the null-calibration and power figures.

Reconstructs both simulation tables from scratch:

  null_simulation.csv  size of each null against autocorrelation, with no
                       relationship between the fields by construction
  fig7_simulation.csv  power against coupling strength, with the effective
                       sample size by closed form and by torus-shift variance

Two fields are generated on a periodic square lattice by convolving independent
standard normal noise with a Gaussian kernel and standardising. One serves as
the state score; the neighbourhood mean of the other serves as the myeloid
score. Because the fields are independent at alpha = 0, every rejection there
is a false positive and the rejection rate estimates the realised size.

Moran's I uses the Visium hexagonal offsets evaluated on the periodic lattice,
matching the statistic computed on real sections.

p-value convention: this script reports (count + 1) / (ndraw + 1), the same
convention pipeline.py uses. An earlier version of these tables used
count / ndraw, which admits p = 0; both are emitted so the two can be compared.
"""
import argparse
import numpy as np
from scipy.stats import spearmanr
from scipy.ndimage import gaussian_filter

HEX = [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1)]


def smooth_field(rng, R, C, sigma):
    z = rng.standard_normal((R, C))
    if sigma > 0:
        z = gaussian_filter(z, sigma=sigma, mode="wrap")
    return (z - z.mean()) / z.std()


def morans_I_grid(f):
    """Moran's I on a periodic lattice using the hex offsets, binary weights."""
    d = f - f.mean()
    num = 0.0
    for dr, dc in HEX:
        num += float(np.sum(d * np.roll(np.roll(d, dr, 0), dc, 1)))
    den = float(np.sum(d * d))
    w = len(HEX) * f.size
    return (f.size / w) * (num / den)


def neighbourhood_mean(f):
    acc = np.zeros_like(f)
    for dr, dc in HEX:
        acc += np.roll(np.roll(f, dr, 0), dc, 1)
    return acc / len(HEX)


def autocorr_2d(f):
    """Normalised 2-D autocorrelation by FFT, periodic."""
    d = f - f.mean()
    F = np.fft.fft2(d)
    ac = np.real(np.fft.ifft2(F * np.conj(F)))
    return ac / ac.flat[0]


def n_eff_crh(x, y):
    """Clifford-Richardson-Hemon effective sample size for a correlation.

    n_eff = 1 + n * [sum_d rho_x(d) rho_y(d)]^-1, the lag sum taken over the
    whole periodic lattice so each lag contributes once.
    """
    ax, ay = autocorr_2d(x), autocorr_2d(y)
    s = float(np.sum(ax * ay))
    n = x.size
    if s <= 0:
        return float(n)
    return 1.0 + n / s


def torus_null(x, y, rng, ndraw):
    """Spearman correlations between x shifted on the torus and y held fixed."""
    R, C = x.shape
    out = []
    for _ in range(ndraw):
        dr = int(rng.integers(0, R)); dc = int(rng.integers(0, C))
        if dr == 0 and dc == 0:
            dc = 1
        sh = np.roll(np.roll(x, dr, 0), dc, 1)
        out.append(spearmanr(sh.ravel(), y.ravel()).statistic)
    return np.array(out)


def perm_null(x, y, rng, ndraw):
    flat = x.ravel()
    return np.array([spearmanr(rng.permutation(flat), y.ravel()).statistic
                     for _ in range(ndraw)])


def p_both(null, obs):
    """Return (count+1)/(n+1) and the older count/n convention."""
    k = int(np.sum(np.abs(null) >= abs(obs)))
    return (k + 1) / (len(null) + 1), k / len(null)


def run_null(path, R, C, sigmas, nrep, ndraw, seed):
    rng = np.random.default_rng(seed)
    rows = ["sigma,rep,morans_I,rho,p_naive,p_torus,p_naive_countonly,"
            "p_torus_countonly,sd_naive,sd_torus"]
    for sg in sigmas:
        for rep in range(nrep):
            x = smooth_field(rng, R, C, sg)
            y = neighbourhood_mean(smooth_field(rng, R, C, sg))
            I = morans_I_grid(x)
            rho = spearmanr(x.ravel(), y.ravel()).statistic
            pn = perm_null(x, y, rng, ndraw)
            pt = torus_null(x, y, rng, ndraw)
            a1, a0 = p_both(pn, rho)
            b1, b0 = p_both(pt, rho)
            rows.append(f"{sg},{rep},{I},{rho},{a1},{b1},{a0},{b0},"
                        f"{np.std(pn, ddof=1)},{np.std(pt, ddof=1)}")
        print(f"  sigma {sg} done", flush=True)
    open(path, "w").write("\n".join(rows) + "\n")
    print(f"wrote {path}: {len(rows)-1} rows")


def run_power(path, R, C, sigmas, alphas, nrep, ndraw, seed):
    rng = np.random.default_rng(seed)
    rows = ["sigma,rep,alpha,I,rho,p,p_countonly,n_eff_torus,n_eff_crh"]
    for sg in sigmas:
        for rep in range(nrep):
            x = smooth_field(rng, R, C, sg)
            y0 = smooth_field(rng, R, C, sg)
            I = morans_I_grid(x)
            for al in alphas:
                y = al * x + np.sqrt(1 - al * al) * y0
                ynb = neighbourhood_mean(y)
                rho = spearmanr(x.ravel(), ynb.ravel()).statistic
                pt = torus_null(x, ynb, rng, ndraw)
                p1, p0 = p_both(pt, rho)
                sd = float(np.std(pt, ddof=1))
                rows.append(f"{sg},{rep},{al},{I},{rho},{p1},{p0},"
                            f"{1 + 1/sd**2 if sd > 0 else np.nan},"
                            f"{n_eff_crh(x, ynb)}")
        print(f"  sigma {sg} done", flush=True)
    open(path, "w").write("\n".join(rows) + "\n")
    print(f"wrote {path}: {len(rows)-1} rows")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--which", choices=["null", "power", "both"], default="both")
    ap.add_argument("--rows", type=int, default=60)
    ap.add_argument("--cols", type=int, default=60)
    ap.add_argument("--nrep-null", type=int, default=100)
    ap.add_argument("--nrep-power", type=int, default=60)
    ap.add_argument("--ndraw", type=int, default=99)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()
    if a.which in ("null", "both"):
        run_null(f"{a.outdir}/null_simulation.csv", a.rows, a.cols,
                 [0.0, 0.75, 1.5, 2.5, 4.0], a.nrep_null, a.ndraw, a.seed)
    if a.which in ("power", "both"):
        run_power(f"{a.outdir}/fig7_simulation.csv", a.rows, a.cols,
                  [0.75, 1.5, 2.5], [0.0, 0.1, 0.2, 0.3, 0.5, 0.7],
                  a.nrep_power, a.ndraw, a.seed + 1)
