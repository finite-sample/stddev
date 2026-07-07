"""
common.py — the analysis engine + shared plumbing for the pipeline (scripts/01..06).

Holds repo-relative output paths, the plotting palette, small numeric helpers, and the
model-free diagnostics (concentration, trim curve, elbow DGP, Wiley-Wiley, drift/bounce).
The data layer (loaders, harmonization dictionary, NA policy) lives in recode.py and is
re-exported here, so the driver scripts import one module (`import common as C`) and reach
both the recode API (C.load_gss, C.extract_waves, C.MONTHLY, …) and the diagnostics.

No global RNG is seeded at import — each driver that draws from the global RNG seeds
np.random.seed(8675309) itself, so its record files reproduce byte-for-byte.
"""
import os
import numpy as np
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

# the data layer (harmonization dictionary, loaders, NA policy) — re-exported for the drivers
from recode import (extract_waves, clean, spec, load_gss, gss_unit, load_anes, anes_units,
                    unit_panels, GSS_BASE, GSS_PANELS, GSS_ITEMS, ANES_ZIPS, ANES_UNITS, MONTHLY)

# ------------------------------------------------------------------- output paths
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # parent of scripts/
OUT  = os.path.join(ROOT, "tabs"); os.makedirs(OUT, exist_ok=True)
FIGS = os.path.join(ROOT, "figs"); os.makedirs(FIGS, exist_ok=True)

# ------------------------------------------------------------------- plotting palette
plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.grid":True,"grid.alpha":0.25,"figure.dpi":140})
INK="#1a1a1a"; RED="#c0392b"; GRAY="#9a9a9a"; BLUE="#2471a3"; GREEN="#27ae60"

# ------------------------------------------------------------------- small numeric helpers
def corr(a, b): return float(np.corrcoef(a, b)[0, 1])
def spear(a, b): return float(stats.spearmanr(a, b)[0])
def z(a): a = np.asarray(a, float); return (a - a.mean()) / a.std()

def drift_bounce(Y):
    """Exact split of three-wave churn: systematic drift D = x3-x1 and reversible bounce
    B = x2-(x1+x3)/2, with churn = D^2/2 + 2 B^2. Returns (systematic D^2/2, stochastic 2B^2)."""
    D = Y[:,2]-Y[:,0]; B = Y[:,1]-(Y[:,0]+Y[:,2])/2
    return D**2/2, 2*B**2

# ========================================================================= core statistics
def meanr(Y):
    R = np.corrcoef(Y, rowvar=False); return (R[0,1]+R[0,2]+R[1,2])/3

def pairwise(Y):
    R = np.corrcoef(Y, rowvar=False); return R[0,1], R[1,2], R[0,2]

def partial_13_2(Y):
    r12,r23,r13 = pairwise(Y); den = np.sqrt((1-r12**2)*(1-r23**2))
    return (r13 - r12*r23)/den if den>0 else np.nan

def wiley(Y):
    """3-wave quasi-simplex (Heise 1969): reliability and true-score stability 1->3."""
    r12,r23,r13 = pairwise(Y)
    if r13 <= 0: return np.nan, np.nan
    rel = r12*r23/r13
    stab13 = (r13/r23)*(r13/r12)  # product of the two adjacent true-score stabilities
    return rel, stab13

def churn(Y):
    return (np.diff(Y, axis=1)**2).sum(1)

def concentration(Y, frac):
    c = np.sort(churn(Y))[::-1]; tot = c.sum()
    return c[:max(1,int(frac*len(Y)))].sum()/tot if tot>0 else np.nan

def copula_null(Y, nsim):
    """Gaussian-copula null: identical per-wave marginals, single homogeneous latent
    dependence — no person-level volatility type. The benchmark a uniform public produces."""
    n,k = Y.shape; Z = np.empty_like(Y)
    for j in range(k):
        Z[:,j] = stats.norm.ppf(stats.rankdata(Y[:,j], method="average")/(n+1))
    L = np.linalg.cholesky(np.corrcoef(Z, rowvar=False) + 1e-9*np.eye(k))
    sim = np.random.randn(nsim,k) @ L.T; out = np.empty_like(sim)
    for j in range(k): out[:,j] = np.quantile(Y[:,j], stats.norm.cdf(sim[:,j]))
    return out

def black_white(Y, nsim, pi):
    """Converse black-and-white DGP: fraction pi respond at random each wave (drawn
    from the marginal), the rest are perfectly stable. Matched to the item's marginals."""
    out = np.empty((nsim,3)); rnd = np.random.rand(nsim) < pi
    c0,c1,c2 = Y[:,0], Y[:,1], Y[:,2]
    for i in range(nsim):
        if rnd[i]: out[i] = np.random.choice(c0), np.random.choice(c1), np.random.choice(c2)
        else: v = np.random.choice(c0); out[i] = v, v, v
    return out

def calibrate_pi(Y, target, nsim=4000, reps=3):
    grid = np.linspace(0.05, 0.92, 18); best = (np.nan, np.inf, np.nan)
    for pi in grid:
        r = np.mean([meanr(black_white(Y, nsim, pi)) for _ in range(reps)])
        if abs(r-target) < best[1]: best = (pi, abs(r-target), r)
    return best[0]

KS = np.linspace(0, 0.5, 11)
def trim_curve(Y, ks=KS):
    order = np.argsort(Y.std(1, ddof=0)); out = []
    for k in ks:
        m = int(round(len(Y)*(1-k))); Yk = Y[order[:m]]
        out.append(meanr(Yk) if len(Yk) >= 30 else np.nan)
    return np.array(out)
