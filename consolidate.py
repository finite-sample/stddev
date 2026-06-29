"""
consolidate.py — pool every source into one table and one headline figure.

One thesis, four surveys, sixty years (ANES 1956-60, ANES 1972-76, GSS 2006-14, ANES
2008-09 monthly): apparent attitude instability is overwhelmingly reversible noise, not a
discrete swinger class. This script states that quantitatively by combining four readings
of the same panels (all computed from swing.py's record files plus the raw data):

  1. SYSTEMATIC vs STOCHASTIC.  Each three-wave trajectory splits exactly into a systematic
     drift D = x3 - x1 and a reversible bounce B = x2 - (x1+x3)/2, with
     churn = (x2-x1)^2 + (x3-x2)^2 = D^2/2 + 2 B^2. The stochastic share 2B^2 / churn is how
     much movement is mean-reverting noise rather than genuine drift.
  2. CONCENTRATION, BENCHMARKED.  Top-10% churn share (real) vs a homogeneous-noise null;
     the excess ratio is the genuine over-concentration (from swing.py's results files).
  3. GENUINE RECOVERY.  Trimming the volatile decile lifts the over-time correlation, but
     most of that is regression to the mean; the diff-in-difference against the null trim is
     the only genuine part (from swing.py's curve files).
  4. VOLATILITY AS A TRAIT.  Split-half reliability of individual volatility across items
     (GSS) and the libcon-vs-partyid volatility correlation (2008-09): is "being volatile"
     a person or just item-specific noise?

Writes  tabs/consolidated_summary.csv  and  figs/consolidated.png.
Run:  python3 consolidate.py   (after swing.py)
"""
import os, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import swing

plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.grid":True,"grid.alpha":0.25,"figure.dpi":140})
ROOT=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.join(ROOT,"tabs"); FIGS=os.path.join(ROOT,"figs")
INK="#1a1a1a"; RED="#c0392b"; GRAY="#9a9a9a"; BLUE="#2471a3"; GREEN="#27ae60"

# display order, label, and approximate per-respondent observation window
UNITS=[("anes5660","ANES 1956-60","~4 yr"),
       ("anes7276","ANES 1972-76","~4 yr"),
       ("gss","GSS 2006-14","~4 yr/panel"),
       ("anes0809","ANES 2008-09","~1.5 yr, monthly")]

def unit_panels(unit):
    if unit=="gss": return swing.gss_unit()
    ptag,specs=swing.ANES_UNITS[unit]; df=swing.load_anes(unit)
    return [(ptag,df,specs)] if df is not None else []

def stochastic_share(unit):
    """Pool every item's three-wave matrix and split churn into systematic drift vs
    reversible bounce. Returns (stochastic share of all churn, share within the top decile)."""
    mats=[]
    for tag,df,specs in unit_panels(unit):
        for sp in specs:
            Y=swing.extract_waves(df,sp["cols"],sp["lo"],sp["hi"])
            if Y is not None: mats.append(Y)
    if not mats: return np.nan,np.nan
    Y=np.vstack(mats)
    D=Y[:,2]-Y[:,0]; B=Y[:,1]-(Y[:,0]+Y[:,2])/2
    sto=2*B**2; tot=D**2/2+sto
    top=np.argsort(tot)[::-1][:max(1,len(tot)//10)]
    return sto.sum()/tot.sum(), sto[top].sum()/tot[top].sum()

def churn_vec(df,cols,lo,hi):
    s=df[cols].apply(pd.to_numeric,errors="coerce")
    for c in cols: s.loc[(s[c]<lo)|(s[c]>hi),c]=np.nan
    return (s.diff(axis=1).iloc[:,1:]**2).sum(1,min_count=2)

def volatility_trait(unit):
    """Is volatility a person trait? GSS: split-half reliability of per-person volatility
    across items (Spearman-Brown). 2008-09: Spearman corr of libcon vs partyid volatility.
    The other ANES panels have too few clean items, so they report NaN."""
    rng=np.random.default_rng(7)
    if unit=="gss":
        rs=[]
        for tag,df in swing.load_gss().items():
            M=pd.DataFrame({k:churn_vec(df,[f"{k}_{w}" for w in (1,2,3)],lo,hi)
                            for k,(lab,lo,hi) in swing.GSS_ITEMS.items()})
            Z=M.apply(lambda c:(c-c.mean())/c.std()); items=list(Z.columns)
            keep=Z[Z.notna().sum(1)>=8]
            h1=rng.choice(items,len(items)//2,replace=False); h2=[i for i in items if i not in h1]
            a,b=keep[h1].mean(1),keep[h2].mean(1); m=pd.concat([a,b],axis=1).dropna()
            r=np.corrcoef(m.iloc[:,0],m.iloc[:,1])[0,1]; rs.append(2*r/(1+r))
        return float(np.mean(rs))
    if unit=="anes0809":
        from scipy import stats
        df=swing.load_anes("anes0809")
        lc=churn_vec(df,["DER09W1","DER09W2","DER09W6","DER09W10","DER09W11"],1,7)
        pid=churn_vec(df,["DER08W1","DER08W9","DER08W10","DER08W11","DER08W17","DER08W19"],0,6)
        both=pd.DataFrame({"lc":lc,"pid":pid}).dropna()
        return float(stats.spearmanr(both.lc,both.pid).correlation)
    return np.nan

def recovery(unit):
    """Genuine vs mechanical correlation recovery from trimming the volatile 10% (diff-in-
    diff of the real vs null trim curves at k=0.10), averaged over the unit's items."""
    cur=pd.read_csv(f"{OUT}/{unit}_curves_by_item.csv")
    nv=[]; mc=[]; gn=[]
    for item,g in cur.groupby("item"):
        g=g.sort_values("k"); k=g["k"].values; r=g["real"].values; n=g["null"].values
        i0=int(np.argmin(np.abs(k-0.0))); i1=int(np.argmin(np.abs(k-0.10)))
        nv.append(r[i1]-r[i0]); mc.append(n[i1]-n[i0]); gn.append((r[i1]-r[i0])-(n[i1]-n[i0]))
    nv,gn=np.mean(nv),np.mean(gn)
    return nv,np.mean(mc),gn,(gn/nv if nv>0 else np.nan)

def main():
    rows=[]
    for unit,label,window in UNITS:
        res=pd.read_csv(f"{OUT}/{unit}_results_by_item.csv")
        sto,sto_top=stochastic_share(unit)
        nv,mc,gn,gf=recovery(unit)
        rows.append(dict(source=unit,label=label,window=window,n_estimates=len(res),
            conc10=res.conc10.mean(), null10=res.null10.mean(), excess10=res.excess10.mean(),
            stochastic_share=sto, stochastic_share_top10=sto_top,
            genuine_recovery10=gn, genuine_frac10=gf,
            reliability=res.reliability.mean(), true_stab=res.true_stab_13.mean(),
            vol_trait_reliab=volatility_trait(unit)))
    df=pd.DataFrame(rows)
    # pooled row: mean weighted by number of item x panel estimates where it makes sense
    allr=pd.concat([pd.read_csv(f) for f in glob.glob(f"{OUT}/*_results_by_item.csv")],ignore_index=True)
    pooled=dict(source="pooled",label="All sources",window="1 month - 4 yr",n_estimates=len(allr),
        conc10=allr.conc10.mean(), null10=allr.null10.mean(), excess10=allr.excess10.mean(),
        stochastic_share=np.average(df.stochastic_share,weights=df.n_estimates),
        stochastic_share_top10=np.average(df.stochastic_share_top10,weights=df.n_estimates),
        genuine_recovery10=np.average(df.genuine_recovery10,weights=df.n_estimates),
        genuine_frac10=np.average(df.genuine_frac10,weights=df.n_estimates),
        reliability=allr.reliability.mean(), true_stab=allr.true_stab_13.mean(),
        vol_trait_reliab=np.nan)
    df=pd.concat([df,pd.DataFrame([pooled])],ignore_index=True)
    for c in df.columns:
        if df[c].dtype==float: df[c]=df[c].round(3)
    df.to_csv(f"{OUT}/consolidated_summary.csv",index=False)

    # ---- headline figure ----
    u=df[df.source!="pooled"]; labs=list(u.label); x=np.arange(len(u))
    fig,ax=plt.subplots(1,3,figsize=(16.5,5.0))
    # (A) most movement is reversible noise
    ax[0].bar(x,u.stochastic_share*100,color=RED,label="stochastic (reversible bounce)")
    ax[0].bar(x,(1-u.stochastic_share)*100,bottom=u.stochastic_share*100,color=GREEN,alpha=0.8,label="systematic (drift)")
    for i,v in zip(x,u.stochastic_share): ax[0].text(i,v*100/2,f"{v:.0%}",ha="center",color="white",fontsize=10,weight="bold")
    ax[0].set_ylim(0,100); ax[0].set_ylabel("% of total churn"); ax[0].set_xticks(x); ax[0].set_xticklabels(labs,rotation=20,ha="right",fontsize=9)
    ax[0].legend(loc="lower center",fontsize=8.5,frameon=False); ax[0].set_title("Most attitude change is reversible noise",fontsize=12,weight="bold",loc="left")
    ax[0].grid(axis="x",visible=False)
    # (B) concentration is mostly mechanical
    w=0.38
    ax[1].bar(x-w/2,u.conc10*100,w,color=RED,label="real data")
    ax[1].bar(x+w/2,u.null10*100,w,color=GRAY,label="homogeneous-noise null")
    ax[1].set_ylabel("top-10% share of all churn (%)"); ax[1].set_xticks(x); ax[1].set_xticklabels(labs,rotation=20,ha="right",fontsize=9)
    ax[1].legend(loc="lower right",fontsize=8.5,frameon=False); ax[1].set_ylim(0,70)
    ax[1].set_title("Concentration is mostly mechanical",fontsize=12,weight="bold",loc="left"); ax[1].grid(axis="x",visible=False)
    # (C) excess ratio: modest and consistent across 60 years
    ax[2].axhline(1.0,color=INK,lw=1.2,ls="--"); ax[2].bar(x,u.excess10,color=BLUE)
    for i,v in zip(x,u.excess10): ax[2].text(i,v+0.01,f"{v:.2f}",ha="center",fontsize=9.5,weight="bold")
    ax[2].set_ylim(1.0,1.6); ax[2].set_ylabel("genuine excess ratio (real / noise)"); ax[2].set_xticks(x); ax[2].set_xticklabels(labs,rotation=20,ha="right",fontsize=9)
    ax[2].set_title("Genuine over-concentration is modest",fontsize=12,weight="bold",loc="left"); ax[2].grid(axis="x",visible=False)
    fig.suptitle("Across four surveys and sixty years: most attitude change is reversible noise",
                 y=1.03,fontsize=14,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/consolidated.png",bbox_inches="tight")

    print(df.to_string(index=False))
    p=df[df.source=="pooled"].iloc[0]
    print(f"\nTHESIS (pooled): {p.stochastic_share:.0%} of attitude change is reversible noise; "
          f"top-10% carry {p.conc10:.0%} of churn vs {p.null10:.0%} under noise "
          f"(excess {p.excess10:.2f}x); reliability {p.reliability:.2f} on true-score stability {p.true_stab:.2f}.")
    print("wrote tabs/consolidated_summary.csv, figs/consolidated.png")

if __name__=="__main__":
    main()
