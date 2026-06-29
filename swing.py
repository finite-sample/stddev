"""
swing.py — How concentrated is attitude instability, and is there a "swinger class"?

Descriptive diagnostics for response instability in three-wave panel survey data. Two
sources, identical diagnostics:

  * GSS   — three rolling three-wave panels (2006-08-10, 2008-10-12, 2010-12-14),
            downloaded automatically from NORC.
  * ANES  — the 1956-58-60 panel (Converse's original data), the 1972-74-76 panel, and
            the 2008-09 online panel (three spaced waves). Files are not redistributed;
            drop the NORC/ANES zips in data/anes/ (see README) and they are read locally.

Three model-free diagnostics:
  (1) CONCENTRATION  — what share of total over-time "churn" comes from the most
                       volatile respondents, benchmarked against a homogeneous-noise
                       null. The excess ratio (real / null) is the genuine over-
                       concentration, with the mechanical skew of squared change netted out.
  (2) TRIM CURVE     — remove the top-k% most volatile respondents and recompute the
                       over-time correlation, overlaying the same null. Shows how much
                       of the "stability revealed by trimming" is a regression-to-the-mean
                       artifact of conditioning on a noisy change score.
  (3) ELBOW TEST     — compare the trim curve to a calibrated Converse "black-and-white"
                       data-generating process (a true discrete stable/random mixture).
                       A real discrete class produces a sharp elbow (remainder pins at r=1);
                       continuous heterogeneity produces a smooth climb.

Also reports the Wiley-Wiley three-wave decomposition (reliability vs true-score stability)
and the partial correlation r13.2 (a stable-trait signature).

Every source emits two tidy record files in tabs/ (no intermediate/binary artifacts):
  tabs/<unit>_results_by_item.csv   one row per panel x item, all statistics
  tabs/<unit>_curves_by_item.csv    the trim/elbow curves in long form

Run:  python3 swing.py
Deps: pandas numpy scipy pyreadstat
"""
import os, glob, urllib.request
import numpy as np, pandas as pd
from scipy import stats

np.random.seed(8675309)
ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "tabs"); os.makedirs(OUT, exist_ok=True)
DATA = os.path.join(ROOT, "data")

# ============================================================================== cleaning
def extract_waves(df, cols, lo, hi, min_n=100):
    """Shared NA policy for every source: take the three wave columns, coerce to numeric,
    map anything outside the item's valid substantive range [lo, hi] to NaN (this absorbs
    each survey's own missing/DK/refused/INAP codes — coded differently across GSS and the
    three ANES eras), keep complete cases across all three waves. Returns the N x 3 matrix
    if at least min_n complete cases survive, else None."""
    if not all(c in df.columns for c in cols): return None
    s = df[cols].apply(pd.to_numeric, errors="coerce")
    for c in cols: s.loc[(s[c] < lo) | (s[c] > hi), c] = np.nan
    s = s.dropna()
    return s.values.astype(float) if len(s) >= min_n else None

def spec(key, label, cols, lo, hi):
    return dict(key=key, label=label, cols=cols, lo=lo, hi=hi)

# ============================================================================ GSS source
GSS_BASE = "https://gss.norc.org/content/dam/gss/get-the-data/documents/stata"
GSS_PANELS = {
    "2006-10": ("GSS_2006_Panel_Stata.zip", "gss06"),
    "2008-12": ("GSS_2008_Panel_stata.zip", "gss08"),
    "2010-14": ("GSS_2010_Panel_stata.zip", "gss10"),
}
# item stem -> (label, valid_lo, valid_hi). partyid drops code 7 (other party).
GSS_ITEMS = {
    "polviews":("Liberal-conservative",1,7), "partyid":("Party identification",0,6),
    "eqwlth":("Reduce income gap",1,7),       "helppoor":("Govt help the poor",1,5),
    "helpnot":("Govt do more/less",1,5),      "helpblk":("Govt help Blacks",1,5),
    "natfare":("Spend: welfare",1,3),         "natheal":("Spend: health",1,3),
    "nateduc":("Spend: education",1,3),       "natenvir":("Spend: environment",1,3),
    "natcrime":("Spend: crime",1,3),          "natrace":("Spend: Black aid",1,3),
    "abany":("Abortion, any reason",1,2),     "cappun":("Death penalty",1,2),
    "gunlaw":("Gun permits",1,2),
}
def load_gss():
    out = {}
    for tag,(zipname,sub) in GSS_PANELS.items():
        d = os.path.join(DATA, sub)
        dta = glob.glob(f"{d}/*.dta")
        if not dta:
            os.makedirs(d, exist_ok=True)
            z = os.path.join(DATA, zipname)
            if not os.path.exists(z):
                urllib.request.urlretrieve(f"{GSS_BASE}/{zipname}", z)
            os.system(f"unzip -o '{z}' -d '{d}' >/dev/null 2>&1")
            dta = glob.glob(f"{d}/*.dta")
        import pyreadstat
        df,_ = pyreadstat.read_dta(dta[0])
        out[tag] = df
    return out

def gss_unit():
    """GSS: one unit, three panels, the same item map (stem -> three wave columns)."""
    specs = [spec(s, lab, [f"{s}_{w}" for w in (1,2,3)], lo, hi)
             for s,(lab,lo,hi) in GSS_ITEMS.items()]
    return [(tag, df, specs) for tag, df in load_gss().items()]

# =========================================================================== ANES source
# ANES renames the same item every wave, so each item supplies explicit per-wave variable
# triples and a valid range. Triples and ranges were verified by EDA against each file's
# value labels and wave-to-wave correlations (all positive: no reverse-coded waves). Items
# are restricted to the consistently-coded ordinal scales, so the shared [lo, hi] NA policy
# applies unchanged. 1956-60 no-opinion is coded 7 (vs 0 in other waves) and is dropped by
# the 1..5 range; the 2008-09 derived scales code all missingness as negatives.
ANES_ZIPS = {  # unit -> (zip in data/anes/, glob for the data file inside)
    "anes5660": ("anes_panel_1956to1960dta.zip", "*.dta"),
    "anes7276": ("anes_mergedfile_1972to1976_dta.zip", "*.dta"),
    "anes0809": ("anes2008_2009panelpor.zip", "*.por"),
}
ANES_UNITS = {
    "anes5660": ("1956-60", [
        spec("guar_employ",  "Govt guarantee employment",         ["V560032","V580321","V600620"], 1, 5),
        spec("isolationism", "Isolationism best for US",          ["V560035","V580323","V600622"], 1, 5),
        spec("aid_education","Federal aid to education",          ["V560053","V580325","V600624"], 1, 5),
        spec("foreign_aid",  "Foreign economic aid",              ["V560041","V580327","V600626"], 1, 5),
        spec("govt_housing", "Govt role in housing/utilities",    ["V560059","V580319","V600618"], 1, 5),
        spec("fepc_jobs",    "Fair employment for Black Americans",["V560044","V580329","V600628"],1, 5),
        spec("school_integ", "Federal school integration",        ["V560074","V580333","V600636"], 1, 5),
        spec("mil_communism","Military action vs communism",      ["V560056","V580331","V600630"], 1, 5),
        spec("partyid",      "Party identification",              ["V560088","V580360","V600657"], 0, 6),
    ]),
    "anes7276": ("1972-76", [
        spec("partyid",   "Party identification",  ["V720140","V742204","V763174"], 0, 6),
        spec("guar_jobs", "Govt guarantee jobs",   ["V720172","V742265","V763241"], 1, 7),
    ]),
    "anes0809": ("2008-09", [
        spec("partyid", "Party identification",  ["DER08W1","DER08W10","DER08W19"], 0, 6),
        spec("libcon",  "Liberal-conservative",  ["DER09W1","DER09W6","DER09W11"],  1, 7),
    ]),
}
def load_anes(unit):
    """Read one ANES panel from data/anes/, extracting its zip on first run. Returns the
    DataFrame, or None if the zip is absent (the unit is then skipped, not fatal)."""
    zipname, pat = ANES_ZIPS[unit]
    z = os.path.join(DATA, "anes", zipname)
    if not os.path.exists(z): return None
    d = os.path.join(DATA, "anes", unit)
    files = glob.glob(os.path.join(d, pat))
    if not files:
        os.makedirs(d, exist_ok=True)
        os.system(f"unzip -o '{z}' -d '{d}' >/dev/null 2>&1")
        files = glob.glob(os.path.join(d, pat))
    if not files: return None
    import pyreadstat
    read = pyreadstat.read_por if pat.endswith("por") else pyreadstat.read_dta
    df,_ = read(files[0])
    return df

def anes_units():
    """Each ANES panel is its own unit (one panel each)."""
    out = []
    for unit,(ptag,specs) in ANES_UNITS.items():
        df = load_anes(unit)
        if df is None:
            print(f"[skip] {unit}: drop {ANES_ZIPS[unit][0]} in data/anes/ to include it")
            continue
        out.append((unit, [(ptag, df, specs)]))
    return out

# ====================================================================== core statistics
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

# ------------------------------------------------------------------- null + class DGPs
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

# =============================================================================== analysis
def analyze(panels, n_null=24):
    """panels: [(panel_tag, df, specs)]. Items are iterated in first-seen order across the
    unit's panels; each item is pooled across whatever panels carry it."""
    item_order = []; seen = set()
    for tag,df,specs in panels:
        for sp in specs:
            if sp["key"] not in seen: seen.add(sp["key"]); item_order.append(sp["key"])
    rows = []; pooled = {}
    for key in item_order:
        mats = []
        for tag,df,specs in panels:
            sp = next((x for x in specs if x["key"] == key), None)
            if sp is None: continue
            Y = extract_waves(df, sp["cols"], sp["lo"], sp["hi"])
            if Y is None: continue
            mats.append(Y)
            r12,r23,r13 = pairwise(Y); base = meanr(Y)
            nulls = [copula_null(Y, len(Y)) for _ in range(n_null)]
            c10 = concentration(Y,.10); c20 = concentration(Y,.20)
            n10 = np.mean([concentration(N,.10) for N in nulls])
            n20 = np.mean([concentration(N,.20) for N in nulls])
            rel,stab = wiley(Y)
            rng = Y.max(1)-Y.min(1); npts = sp["hi"]-sp["lo"]+1
            rows.append(dict(panel=tag, item=key, label=sp["label"], pts=npts, N=len(Y),
                r12=r12, r23=r23, r13=r13, base=base, partial_13_2=partial_13_2(Y),
                reliability=rel, true_stab_13=stab,
                pct_flat=np.mean((Y[:,0]==Y[:,1])&(Y[:,1]==Y[:,2])),
                pct_bigswing=np.mean(rng >= (npts-1)/2),
                conc10=c10, null10=n10, excess10=c10/n10,
                conc20=c20, null20=n20, excess20=c20/n20))
        if mats: pooled[key] = np.vstack(mats)
    return pd.DataFrame(rows), pooled

def curves_for(pooled):
    """Pooled trim/elbow curves per item (more N, esp. ballot-rotated items)."""
    curves = {}
    for key,Y in pooled.items():
        base = meanr(Y)
        real = trim_curve(Y)
        null = np.mean([trim_curve(copula_null(Y, len(Y))) for _ in range(24)], 0)
        pi = calibrate_pi(Y, base)
        disc = np.mean([trim_curve(black_white(Y, 8000, pi)) for _ in range(6)], 0)
        curves[key] = dict(real=real, null=null, disc=disc, pi=pi, base=base)
    return curves

def write_results(unit, res):
    res = res.copy(); res.insert(0, "source", unit)
    res.to_csv(os.path.join(OUT, f"{unit}_results_by_item.csv"), index=False)

def write_curves(unit, curves):
    rows = [dict(source=unit, item=key, k=KS[i], real=d["real"][i], null=d["null"][i],
                 disc=d["disc"][i], pi=d["pi"], base=d["base"])
            for key,d in curves.items() for i in range(len(KS))]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, f"{unit}_curves_by_item.csv"), index=False)

def main():
    # GSS first so its global-RNG draws are identical to the single-source pipeline.
    units = [("gss", gss_unit())] + anes_units()
    for unit, panels in units:
        res, pooled = analyze(panels)
        if res.empty:
            print(f"[skip] {unit}: no items with enough complete cases"); continue
        write_results(unit, res)
        write_curves(unit, curves_for(pooled))
        print(f"\n===== {unit} =====")
        print(res.groupby("item").agg(
            pts=("pts","first"), N=("N","sum"), r13=("r13","mean"),
            partial=("partial_13_2","mean"), reliab=("reliability","mean"),
            true_stab=("true_stab_13","mean"), excess10=("excess10","mean")
        ).round(3).to_string())

if __name__ == "__main__":
    main()
