"""
08_crossissue.py — the "organized" side, and over-time side-switching (fickle vs organized).

The same data that makes voters look fickle over time also looks organized cross-sectionally.
This dichotomizes single-wave ANES issue batteries and asks, per era, how much ONE latent
dimension classifies vs TWO (Jessee's metric), alongside the mean cross-issue correlation
(Converse's constraint). Then, over time, how many people switch sides across waves — crossing
the midpoint vs a full pole-to-pole swing — the "is it safe to drop the switchers" question.

No new dependency: the ideal points are the leading singular vectors of the column-centered
binary matrix; each item is classified by an OLS linear-probability rule on the person scores.
Battery variables were EDA-verified (single occasion, 1-5 or 1-7 valid, midpoint dropped).

Writes tabs/anes_crossissue.csv, tabs/sideswitch.csv, figs/crossissue.png.
Run after 01_recode.py:  python3 scripts/08_crossissue.py
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import recode as R
from common import INK, RED, BLUE, GRAY, GREEN, OUT, FIGS, corr  # noqa: F401

# single-occasion issue batteries (variable, lo, hi); dichotomized at the scale midpoint
BATTERIES={
  "ANES 1956": ("anes5660",[("V560032",1,5),("V560035",1,5),("V560041",1,5),("V560044",1,5),
                            ("V560053",1,5),("V560056",1,5),("V560059",1,5),("V560074",1,5)]),
  "ANES 1972": ("anes7276",[(v,1,7) for v in ["V720178","V720184","V720190","V720196",
                            "V720202","V720208","V720214","V720232"]]),  # all pre-election
}

def dichot(df,var,lo,hi):
    mid=(lo+hi)/2; s=pd.to_numeric(df[var],errors="coerce"); s[(s<lo)|(s>hi)]=np.nan
    return np.where(s<mid,0.0,np.where(s>mid,1.0,np.nan))

def classify(B):
    """1-D and 2-D correct-classification %, majority baseline, sv1/sv2, mean |inter-item r|."""
    keep=np.isnan(B).sum(1) <= max(1,B.shape[1]//4); B=B[keep]      # answered >= ~3/4 of items
    B=B[:,~np.isnan(B).all(0)]                                       # drop all-missing items
    col=np.nanmean(B,0); Bi=np.where(np.isnan(B),col,B)             # mean-impute for the SVD
    U,s,_=np.linalg.svd(Bi-Bi.mean(0),full_matrices=False)
    def pcc(d):
        X=np.column_stack([np.ones(len(Bi))]+[U[:,i]*s[i] for i in range(d)]); ok=tot=0
        for j in range(Bi.shape[1]):
            b,*_=np.linalg.lstsq(X,Bi[:,j],rcond=None); pred=(X@b>0.5).astype(float)
            m=~np.isnan(B[:,j]); ok+=(pred[m]==B[m,j]).sum(); tot+=m.sum()
        return ok/tot
    base=float(np.mean([max(col[j],1-col[j]) for j in range(Bi.shape[1])]))
    Cc=np.ma.corrcoef(np.ma.masked_invalid(B).T); mr=float(np.ma.mean(np.abs(Cc[np.triu_indices(B.shape[1],1)])))
    return dict(N=len(Bi),K=Bi.shape[1],mean_interitem_r=round(mr,3),baseline=round(base,3),
                pcc_1d=round(pcc(1),3),pcc_2d=round(pcc(2),3),lift_2d=round(pcc(2)-pcc(1),3),
                sv1_sv2=round(float(s[0]/s[1]),2))

def sideswitch():
    """Over-time: dichotomize each harmonized item at its midpoint and, across the three waves,
    the share who cross the midpoint vs make a full pole-to-pole swing."""
    rows=[]
    for src in ["gss","anes5660","anes7276","anes0809"]:
        both=[]; full=[]
        for tag,df,specs in R.unit_panels(src):
            for sp in specs:
                Y=R.extract_waves(df,sp["cols"],sp["lo"],sp["hi"])
                if Y is None: continue
                mid=(sp["lo"]+sp["hi"])/2; span=sp["hi"]-sp["lo"]
                both.append((Y<mid).any(1)&(Y>mid).any(1)); full.append((Y.max(1)-Y.min(1))>=span)
        if not both: continue
        both=np.concatenate(both); full=np.concatenate(full)
        rows.append(dict(source=src,n_person_items=len(both),
            pct_crossed_midpoint=round(float(both.mean()),4),
            pct_full_endtoend_swing=round(float(full.mean()),4)))
    return rows

def main():
    ci=[]
    for name,(unit,batt) in BATTERIES.items():
        df=R.load_anes(unit)
        if df is None: print(f"[skip] {name}: {unit} not in data/anes/"); continue
        B=np.column_stack([dichot(df,v,lo,hi) for v,lo,hi in batt])
        ci.append(dict(battery=name,unit=unit,**classify(B)))
    ci=pd.DataFrame(ci); ci.to_csv(f"{OUT}/anes_crossissue.csv",index=False)
    ss=pd.DataFrame(sideswitch()); ss.to_csv(f"{OUT}/sideswitch.csv",index=False)

    # ---- figure: (A) 1-D vs 2-D classification vs baseline; (B) over-time side-switching ----
    fig,ax=plt.subplots(1,2,figsize=(13,4.8))
    x=np.arange(len(ci)); w=0.26
    ax[0].bar(x-w,ci.baseline*100,w,color=GRAY,label="majority baseline")
    ax[0].bar(x,ci.pcc_1d*100,w,color=BLUE,label="one dimension")
    ax[0].bar(x+w,ci.pcc_2d*100,w,color=GREEN,label="two dimensions")
    for i,r in ci.iterrows(): ax[0].text(i,r.pcc_1d*100+1,f"r̄={r.mean_interitem_r:.2f}",ha="center",fontsize=9)
    ax[0].set_xticks(x); ax[0].set_xticklabels(ci.battery); ax[0].set_ylim(50,100)
    ax[0].set_ylabel("% of issue responses correctly classified")
    ax[0].set_title("One dimension classifies ~80%  (r̄ = mean cross-issue corr)",fontsize=11,weight="bold",loc="left")
    ax[0].legend(fontsize=9,frameon=False); ax[0].grid(axis="x",visible=False)
    labs={"gss":"GSS 2006-14","anes5660":"ANES 1956-60","anes7276":"ANES 1972-76","anes0809":"ANES 2008-09"}
    xs=np.arange(len(ss))
    ax[1].bar(xs-0.2,ss.pct_crossed_midpoint*100,0.4,color=BLUE,label="crossed midpoint")
    ax[1].bar(xs+0.2,ss.pct_full_endtoend_swing*100,0.4,color=RED,label="full pole-to-pole swing")
    ax[1].set_xticks(xs); ax[1].set_xticklabels([labs.get(s,s) for s in ss.source],rotation=20,ha="right",fontsize=9)
    ax[1].set_ylabel("% of person-items"); ax[1].set_title("How many switch sides across waves?",fontsize=11,weight="bold",loc="left")
    ax[1].legend(fontsize=9,frameon=False); ax[1].grid(axis="x",visible=False)
    fig.suptitle("Fickle and organized from the same data: low cross-issue correlation, yet ~1-D structure",
                 y=1.02,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/crossissue.png",bbox_inches="tight")

    print("=== ANES cross-issue: one vs two dimensions (dichotomized, single occasion) ===")
    print(ci.to_string(index=False))
    print("\n=== over-time side-switching (dichotomized at midpoint) ===")
    print(ss.to_string(index=False))
    print("\nwrote tabs/anes_crossissue.csv, tabs/sideswitch.csv, figs/crossissue.png")

if __name__=="__main__":
    main()
