"""
02_diagnostics.py — the core analysis. Run the three model-free diagnostics on every source
and write two tidy record files per source to tabs/:  <unit>_results_by_item.csv (one row per
panel x item) and <unit>_curves_by_item.csv (the trim/elbow curves, long form).

Run after 01_recode.py, from the repo root:  python3 scripts/02_diagnostics.py
Deps: pandas numpy scipy pyreadstat
"""
import numpy as np, pandas as pd
import common as C

def analyze(panels, n_null=24):
    """panels: [(panel_tag, df, specs)]. Items iterated in first-seen order across the unit's
    panels; each item is pooled across whatever panels carry it."""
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
            Y = C.extract_waves(df, sp["cols"], sp["lo"], sp["hi"])
            if Y is None: continue
            mats.append(Y)
            r12,r23,r13 = C.pairwise(Y); base = C.meanr(Y)
            nulls = [C.copula_null(Y, len(Y)) for _ in range(n_null)]
            c10 = C.concentration(Y,.10); c20 = C.concentration(Y,.20)
            n10 = np.mean([C.concentration(N,.10) for N in nulls])
            n20 = np.mean([C.concentration(N,.20) for N in nulls])
            rel,stab = C.wiley(Y)
            rng = Y.max(1)-Y.min(1); npts = sp["hi"]-sp["lo"]+1
            rows.append(dict(panel=tag, item=key, label=sp["label"], pts=npts, N=len(Y),
                r12=r12, r23=r23, r13=r13, base=base, partial_13_2=C.partial_13_2(Y),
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
        base = C.meanr(Y)
        real = C.trim_curve(Y)
        null = np.mean([C.trim_curve(C.copula_null(Y, len(Y))) for _ in range(24)], 0)
        pi = C.calibrate_pi(Y, base)
        disc = np.mean([C.trim_curve(C.black_white(Y, 8000, pi)) for _ in range(6)], 0)
        curves[key] = dict(real=real, null=null, disc=disc, pi=pi, base=base)
    return curves

def write_results(unit, res):
    res = res.copy(); res.insert(0, "source", unit)
    res.to_csv(f"{C.OUT}/{unit}_results_by_item.csv", index=False)

def write_curves(unit, curves):
    rows = [dict(source=unit, item=key, k=C.KS[i], real=d["real"][i], null=d["null"][i],
                 disc=d["disc"][i], pi=d["pi"], base=d["base"])
            for key,d in curves.items() for i in range(len(C.KS))]
    pd.DataFrame(rows).to_csv(f"{C.OUT}/{unit}_curves_by_item.csv", index=False)

def main():
    np.random.seed(8675309)   # fixed seed + GSS-first order => byte-identical numbers
    units = [("gss", C.gss_unit())] + C.anes_units()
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
