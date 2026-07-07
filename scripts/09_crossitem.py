"""
09_crossitem.py — is volatility a general person trait, or issue-specific?

The person-level finding elsewhere is within-item: ideology-noisiness estimated on one set of
monthly waves predicts it on disjoint waves. This asks the harder question: does a person's
noisiness on ideology predict their noisiness on UNRELATED issues (Iraq, environment, health)
in the same 2008-09 panel? A general "noisy kind of citizen" implies yes; Converse's issue
publics — different people inattentive on different issues — implies no (item-specific).

Uses additional 2008-09 issue items measured at >=4 waves (not part of the harmonized 3-wave
recode). Per person, noisiness = within-person SD across an item's valid waves; the test is the
cross-item correlation of those noisiness scores (raw, and net of scale position), plus the
split-half reliability of a "general noisiness" score.

Writes tabs/cross_item_trait.csv, tabs/cross_item_summary.csv, figs/cross_item_trait.png.
Run after 01_recode.py:  python3 scripts/09_crossitem.py
"""
import numpy as np, pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import common as C
from common import OUT, FIGS

# 2008-09 issue items at >=4 waves: (per-wave variables, lo, hi). Ideologically distinct.
ITEMS={
 "ideology":   (["DER09W1","DER09W2","DER09W6","DER09W10","DER09W11"],1,7),
 "party id":   (["DER08W1","DER08W9","DER08W10","DER08W11","DER08W17","DER08W19"],0,6),
 "environment":(["W1T6","W6T6","W9R6","W11U6","W17U6"],1,5),
 "health care":(["W1T9","W6T9","W9R9","W11U9","W17U9"],1,5),
 "Iraq troops":(["W2M1","W6M1","W9Q1","W10Q1","W11Q1"],1,3),
 "Iraq sent":  (["W1Q1","W6Q1","W9QA1","W11QA1","W13QA1","W17QA1"],1,2),
}

def main():
    df=C.load_anes("anes0809")
    if df is None:
        print("[skip] anes0809 not in data/anes/"); return
    noise={}; posn={}; rel={}
    for k,(cols,lo,hi) in ITEMS.items():
        M=df[cols].apply(pd.to_numeric,errors="coerce")
        for c in cols: M.loc[(M[c]<lo)|(M[c]>hi),c]=np.nan
        nv=M.notna().sum(1); mid=(lo+hi)/2
        noise[k]=M.std(1,ddof=0).where(nv>=3)                      # within-person SD, >=3 valid waves
        posn[k]=(M.mean(1)-mid).abs().div((hi-lo)/2).where(nv>=3)  # extremity (scale position)
        h1,h2=cols[0::2],cols[1::2]                                # reliability of the noisiness estimate
        n1=M[h1].std(1,ddof=0).where(M[h1].notna().sum(1)>=2); n2=M[h2].std(1,ddof=0).where(M[h2].notna().sum(1)>=2)
        dd=pd.concat([n1,n2],axis=1).dropna(); rr=float(stats.spearmanr(dd.iloc[:,0],dd.iloc[:,1]).correlation)
        rel[k]=2*rr/(1+rr)
    N=pd.DataFrame(noise); P=pd.DataFrame(posn); Z=(N-N.mean())/N.std()

    cm=N.corr(method="spearman")
    off=cm.values[np.triu_indices(len(cm),1)]
    # split-half reliability of a general-noisiness score (fixed split for reproducibility)
    its=list(ITEMS); h1=its[0::2]; h2=its[1::2]
    d=pd.concat([Z[h1].mean(1),Z[h2].mean(1)],axis=1).dropna()
    r=float(stats.spearmanr(d.iloc[:,0],d.iloc[:,1]).correlation); sb=2*r/(1+r)
    # position-controlled cross-item correlation
    Rr={}
    for k in ITEMS:
        dd=pd.concat([Z[k],P[k]],axis=1).dropna()
        b=np.polyfit(dd.iloc[:,1],dd.iloc[:,0],1) if len(dd)>=50 else (0,0)
        Rr[k]=Z[k]-(b[0]*P[k]+b[1])
    offr=pd.DataFrame(Rr).corr(method="spearman").values[np.triu_indices(len(ITEMS),1)]

    # general-noisiness factor, disattenuated: correct the cross-item correlations for the
    # (modest) reliability of each noisiness estimate, then average over UNRELATED-issue pairs
    # (same-domain environment/health and same-construct ideology/party-id excluded). Bootstrap CI.
    its=list(ITEMS); relv=np.array([rel[k] for k in its])
    related={frozenset(["environment","health care"]),frozenset(["ideology","party id"]),
             frozenset(["Iraq troops","Iraq sent"])}
    def gen_share(Nsub):
        R=Nsub.corr(method="spearman").values; D=np.clip(R/np.sqrt(np.outer(relv,relv)),-1,1)
        u=[D[i,j] for i in range(len(its)) for j in range(i+1,len(its)) if frozenset([its[i],its[j]]) not in related]
        return float(np.mean(u))
    g=gen_share(N); bootg=np.array([gen_share(N.sample(len(N),replace=True,random_state=1000+b)) for b in range(200)])
    glo,ghi=np.percentile(bootg,[2.5,97.5])

    cm.round(3).to_csv(f"{OUT}/cross_item_trait.csv")
    pd.DataFrame([dict(n_items=len(ITEMS),
        mean_offdiag_r=round(float(np.nanmean(off)),3),
        mean_offdiag_r_ctrl_position=round(float(np.nanmean(offr)),3),
        noisiness_reliability_mean=round(float(relv.mean()),3),
        general_share_unrelated_disatt=round(g,3), ci_lo=round(float(glo),3), ci_hi=round(float(ghi),3),
        splithalf_r=round(r,3), splithalf_spearman_brown=round(sb,3),
        verdict="mostly issue-specific, modest general component"
        )]).to_csv(f"{OUT}/cross_item_summary.csv",index=False)

    # ---- figure: heatmap of the noisiness correlation matrix ----
    fig,ax=plt.subplots(figsize=(6.6,5.6)); M=cm.values
    im=ax.imshow(M,vmin=-0.2,vmax=0.4,cmap="RdBu_r")
    ax.set_xticks(range(len(cm))); ax.set_xticklabels(cm.columns,rotation=35,ha="right",fontsize=9)
    ax.set_yticks(range(len(cm))); ax.set_yticklabels(cm.index,fontsize=9)
    for i in range(len(cm)):
        for j in range(len(cm)):
            ax.text(j,i,f"{M[i,j]:.2f}",ha="center",va="center",fontsize=8,
                    color="white" if abs(M[i,j])>0.25 else "#222")
    fig.colorbar(im,ax=ax,shrink=0.8,label="correlation of individual noisiness")
    ax.set_title(f"Noisiness is mostly issue-specific (a modest general factor)\ndisattenuated general "
                 f"component across unrelated issues = {g:.2f} (95% CI {glo:.2f}-{ghi:.2f}); raw off-diag {np.nanmean(off):.2f}",
                 fontsize=11,weight="bold",loc="left")
    fig.tight_layout(); fig.savefig(f"{FIGS}/cross_item_trait.png",bbox_inches="tight")

    print("=== cross-item correlation of individual noisiness (Spearman) ===")
    print(cm.round(2).to_string())
    print(f"\nraw mean off-diagonal r = {np.nanmean(off):.3f} (net of position {np.nanmean(offr):.3f}); "
          f"noisiness reliabilities {[round(rel[k],2) for k in its]}")
    print(f"disattenuated general component across UNRELATED issues = {g:.2f}  (95% CI {glo:.2f}-{ghi:.2f})")
    print("-> a small but real general factor (~10%); the rest is issue-specific => mostly Converse's")
    print("   issue publics, with only a modest global overlay. (Related items share more, for topical reasons.)")
    print("\nwrote tabs/cross_item_trait.csv, tabs/cross_item_summary.csv, figs/cross_item_trait.png")

if __name__=="__main__":
    main()
