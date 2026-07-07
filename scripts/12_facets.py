"""
12_facets.py — decompose noisiness into person / item / person×item / sampling facets, and show
the covariate ceiling.

M3 wrote noise as a person parameter v_i. The cross-item result (09) says that is too person-
centric: the honest object is person×item, log v_ij = person + item + person×item. This is a
generalizability-theory decomposition (Cronbach et al. 1972). We estimate the facet shares from
each item's noisiness reliability (split-half over its own waves → true vs sampling) and the
disattenuated cross-item correlation of noisiness (→ person-general vs person×item), consistent
with 09_crossitem.

Then the payoff you cannot get from 09: the *covariate ceiling*. A person-level covariate
(education, political interest) can only explain person-level variance in noisiness, so the person
facet is a hard ceiling on how much sophistication can predict. We report education/interest R^2 on
the general person factor against that ceiling.

Writes tabs/facets.csv, tabs/facets_covariates.csv, figs/facets.png.  Run after 01_recode.py.
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import common as C
from common import RED, BLUE, GRAY, GREEN, OUT, FIGS

ITEMS={
 "ideology":   (["DER09W1","DER09W2","DER09W6","DER09W10","DER09W11"],1,7),
 "party id":   (["DER08W1","DER08W9","DER08W10","DER08W11","DER08W17","DER08W19"],0,6),
 "environment":(["W1T6","W6T6","W9R6","W11U6","W17U6"],1,5),
 "health care":(["W1T9","W6T9","W9R9","W11U9","W17U9"],1,5),
 "Iraq sent":  (["W1Q1","W6Q1","W9QA1","W11QA1","W13QA1","W17QA1"],1,2),
}
COVARS={"education":"W1Y5","political interest":"W1K1"}

def main():
    df=C.load_anes("anes0809")
    noise={}; rel={}
    for k,(cols,lo,hi) in ITEMS.items():
        M=df[cols].apply(pd.to_numeric,errors="coerce")
        for c in cols: M.loc[(M[c]<lo)|(M[c]>hi),c]=np.nan
        noise[k]=M.std(1,ddof=0).where(M.notna().sum(1)>=3)
        h1,h2=cols[0::2],cols[1::2]                                   # within-item reliability
        n1=M[h1].std(1,ddof=0).where(M[h1].notna().sum(1)>=2); n2=M[h2].std(1,ddof=0).where(M[h2].notna().sum(1)>=2)
        d=pd.concat([n1,n2],axis=1).dropna(); r=float(stats.spearmanr(d.iloc[:,0],d.iloc[:,1]).correlation)
        rel[k]=2*r/(1+r)
    N=pd.DataFrame(noise); its=list(ITEMS); relv=np.array([rel[k] for k in its])

    # person-general share of TRUE noisiness = disattenuated mean cross-item correlation (unrelated pairs)
    related={frozenset(["environment","health care"]),frozenset(["ideology","party id"])}
    R=N.corr(method="spearman").values; D=np.clip(R/np.sqrt(np.outer(relv,relv)),-1,1)
    rho_gen=float(np.mean([D[i,j] for i in range(len(its)) for j in range(i+1,len(its))
                           if frozenset([its[i],its[j]]) not in related]))
    mean_rel=float(relv.mean())
    share_person=mean_rel*rho_gen; share_pi=mean_rel*(1-rho_gen); share_samp=1-mean_rel
    pd.DataFrame([dict(mean_item_reliability=round(mean_rel,3), rho_general=round(rho_gen,3),
        share_person=round(share_person,3), share_person_x_item=round(share_pi,3),
        share_sampling=round(share_samp,3),
        person_share_of_reliable=round(rho_gen,3), ceiling_note="a person covariate can explain at most share_person of total noisiness"
        )]).to_csv(f"{OUT}/facets.csv",index=False)

    # ---- covariate ceiling ----
    Z=(N-N.mean())/N.std(); a_hat=Z.mean(1)                          # general person noisiness factor
    a_rel=None
    d=pd.concat([Z[its[0::2]].mean(1),Z[its[1::2]].mean(1)],axis=1).dropna()
    rr=float(stats.spearmanr(d.iloc[:,0],d.iloc[:,1]).correlation); a_rel=2*rr/(1+rr)
    cov={}
    for name,var in COVARS.items():
        s=pd.to_numeric(df[var],errors="coerce"); cov[name]=s.where((s>=0)&(s<=90))
    Cov=pd.DataFrame(cov)
    def r2(y):
        dd=pd.concat([y.rename("y"),Cov],axis=1).dropna()
        if len(dd)<50: return np.nan,0
        X=np.column_stack([np.ones(len(dd))]+[stats.zscore(dd[c]) for c in Cov.columns])
        b,*_=np.linalg.lstsq(X,dd["y"].values,rcond=None); pred=X@b
        ss=1-((dd["y"].values-pred)**2).sum()/((dd["y"].values-dd["y"].mean())**2).sum()
        return float(ss),len(dd)
    r2_gen,n_gen=r2(a_hat); r2_gen_dis=r2_gen/a_rel if r2_gen==r2_gen else np.nan
    per_item={k:r2(Z[k])[0] for k in its}
    rows=[dict(target="general person factor (a_hat)",r2=round(r2_gen,3),
               r2_disattenuated=round(r2_gen_dis,3),N=n_gen,ceiling_share_person=round(share_person,3))]
    for k in its: rows.append(dict(target=f"item-specific: {k}",r2=round(per_item[k],3),r2_disattenuated=np.nan,N=n_gen,ceiling_share_person=np.nan))
    pd.DataFrame(rows).to_csv(f"{OUT}/facets_covariates.csv",index=False)

    # ---- figure ----
    fig,ax=plt.subplots(1,2,figsize=(12.5,4.8))
    ax[0].bar([0],[share_person],color=BLUE,label=f"person (general): {share_person:.0%}")
    ax[0].bar([0],[share_pi],bottom=[share_person],color=GREEN,label=f"person×item (issue-specific): {share_pi:.0%}")
    ax[0].bar([0],[share_samp],bottom=[share_person+share_pi],color=GRAY,label=f"sampling: {share_samp:.0%}")
    ax[0].set_xticks([]); ax[0].set_ylabel("share of noisiness variance"); ax[0].set_xlim(-1,1.6)
    ax[0].set_title("Noisiness is person×item, not a person trait\n(person facet = the ceiling on any covariate)",
                    fontsize=11,weight="bold",loc="left"); ax[0].legend(fontsize=9,frameon=False,loc="upper right")
    labs=["general\nfactor"]+[k for k in its]
    vals=[r2_gen]+[per_item[k] for k in its]
    ax[1].bar(range(len(vals)),vals,color=[BLUE]+[GREEN]*len(its))
    ax[1].axhline(share_person,color=RED,ls="--",lw=1.2); ax[1].text(len(vals)-2.2,share_person+0.003,f"ceiling ≈ {share_person:.0%}",color=RED,fontsize=9)
    ax[1].set_xticks(range(len(vals))); ax[1].set_xticklabels(labs,fontsize=8.5)
    ax[1].set_ylabel("R² of education + political interest"); ax[1].set_ylim(0,max(0.05,max(vals)*1.3))
    ax[1].set_title("How much can sophistication predict?\ntiny on the general factor; the action is issue-specific",
                    fontsize=11,weight="bold",loc="left")
    fig.suptitle("A variance-components view (M3′): the general noisy 'type' is small, and it caps covariate prediction",
                 y=1.03,fontsize=12.5,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/facets.png",bbox_inches="tight")

    print(f"=== facet shares of noisiness (monthly 5-issue battery, N={len(N.dropna(thresh=3))}) ===")
    print(f"  person (general)      {share_person:.1%}")
    print(f"  person×item (issue)   {share_pi:.1%}")
    print(f"  sampling              {share_samp:.1%}")
    print(f"  of the RELIABLE part: person-general {rho_gen:.0%}, person×item {1-rho_gen:.0%}")
    print(f"\n=== covariate ceiling (education + political interest) ===")
    print(f"  R² on general person factor = {r2_gen:.3f} (disattenuated {r2_gen_dis:.3f}); ceiling = share_person = {share_person:.1%}")
    print("  R² on each item's noisiness:", {k:round(per_item[k],3) for k in its})
    print("\nwrote tabs/facets.csv, tabs/facets_covariates.csv, figs/facets.png")

if __name__=="__main__":
    main()
