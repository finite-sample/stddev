"""
people.py — is "being noisy" a real, predictable kind of person, and how much do you gain
by removing them?

Three person-level questions, each benchmarked so we don't mistake mechanical effects for
real structure:

  A. IS "NOISY" A REAL PERSON TYPE? (monthly panel)  Split the 2008-09 panel's waves into two
     disjoint halves; does half-A noisiness predict half-B noisiness? Raw persistence looks
     strong, but a homogeneous null ALSO produces persistence — position on a bounded scale
     gives mid-scale people room to wobble on every wave and pins the extremes flat on every
     wave. So we report real persistence AGAINST the null. We also measure the honest removal
     benefit: rank by half-A noisiness (an independent signal), drop the top k%, recompute the
     correlation on half-B waves (vs the inflated in-sample "circular" trim and vs the null).

  B. CONCENTRATION OF NOISE (all sources)  Split churn into systematic drift D = x3 - x1 and
     reversible bounce B = x2 - (x1+x3)/2 (churn = D^2/2 + 2 B^2); top-decile share of the
     stochastic component vs the systematic component, each vs the null.

  C. WHO IS NOISY? (covariate gradient)  Relate per-person noisiness to baseline education /
     interest / age, and check it survives controlling for scale position (a person's
     extremity), so the gradient isn't just mid-scale people having more room to move.

Writes tabs/people_*.csv and figs/people_*.png. Run after swing.py:  python3 people.py
"""
import os
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import swing

plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.grid":True,"grid.alpha":0.25,"figure.dpi":140})
ROOT=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.join(ROOT,"tabs"); FIGS=os.path.join(ROOT,"figs")
INK="#1a1a1a"; RED="#c0392b"; GRAY="#9a9a9a"; BLUE="#2471a3"; GREEN="#27ae60"

def clean(df,cols,lo,hi):
    s=df[cols].apply(pd.to_numeric,errors="coerce")
    for c in cols: s.loc[(s[c]<lo)|(s[c]>hi),c]=np.nan
    return s
def corr(a,b): return float(np.corrcoef(a,b)[0,1])
def spear(a,b): return float(stats.spearmanr(a,b)[0])
def z(a): a=np.asarray(a,float); return (a-a.mean())/a.std()

# ============================================================ A. monthly noise type
MONTHLY={"libcon": ("Liberal-conservative","DER09",[1,2,6,10,11],1,7),
         "partyid":("Party identification","DER08",[1,9,10,11,17,19],0,6)}

def monthly_oos(df, item, n_null=25):
    lab,stem,waves,lo,hi=MONTHLY[item]
    cols=[f"{stem}W{w}" for w in waves]
    M=clean(df,cols,lo,hi); M.columns=waves; M=M.dropna()
    waves=list(np.array(waves)); A=waves[0::2]; B=waves[1::2]
    iA=[waves.index(a) for a in A]; iB=[waves.index(b) for b in B]
    Y=M[waves].values
    nz=lambda X:(X[:,iA].std(1,ddof=0), X[:,iB].std(1,ddof=0))
    nA,nB=nz(Y); real_rel=spear(nA,nB)
    v1,v2=Y[:,iB[0]],Y[:,iB[-1]]; base=corr(v1,v2)
    draws=[swing.copula_null(Y,len(Y)) for _ in range(n_null)]     # one batch, reused
    null_rel=float(np.mean([spear(*nz(S)) for S in draws]))
    rows=[]
    for k in (0.10,0.20):
        keepA=nA<=np.quantile(nA,1-k); keepB=nB<=np.quantile(nB,1-k)
        oos=corr(v1[keepA],v2[keepA])-base; circ=corr(v1[keepB],v2[keepB])-base
        ng=[]
        for S in draws:
            sA=S[:,iA].std(1,ddof=0); s1,s2=S[:,iB[0]],S[:,iB[-1]]; sb=corr(s1,s2)
            keep=sA<=np.quantile(sA,1-k); ng.append(corr(s1[keep],s2[keep])-sb)
        rows.append(dict(item=item,label=lab,k=k,N=len(M),
            real_reliability=round(real_rel,3), null_reliability=round(null_rel,3),
            base_r=round(base,3), oos_gain=round(oos,3), circular_gain=round(circ,3),
            null_oos_gain=round(float(np.mean(ng)),3)))
    return rows

# ============================================================ B. concentration of noise
def unit_panels(unit):
    if unit=="gss": return swing.gss_unit()
    df=swing.load_anes(unit)
    return [(swing.ANES_UNITS[unit][0], df, swing.ANES_UNITS[unit][1])] if df is not None else []

def noisiness_groups(df):
    """The cleanest 'two kinds of people' test. Classify monthly-panel respondents into
    noisiness quartiles using one set of waves, then read each group's over-time correlation
    on a DISJOINT held-out set (error on both sides, no circularity). A stable attentive mass
    shows up as high held-out r in the calm quartiles; a noisy minority as low r in the top."""
    rows=[]
    for item,(lab,stem,waves,lo,hi) in MONTHLY.items():
        cols=[f"{stem}W{w}" for w in waves]; M=clean(df,cols,lo,hi); M.columns=waves; M=M.dropna()
        waves=list(np.array(waves)); A=waves[0::2]; B=waves[1::2]; w1,w2=B[0],B[-1]
        nA=M[A].std(1,ddof=0); q=pd.qcut(nA.rank(method="first"),4,labels=["Q1_calmest","Q2","Q3","Q4_noisiest"])
        rec=dict(item=item,label=lab,N=len(M),heldout_full=round(corr(M[w1],M[w2]),3))
        for g in ["Q1_calmest","Q2","Q3","Q4_noisiest"]:
            sub=M[q==g]; rec[f"heldout_{g}"]=round(corr(sub[w1],sub[w2]),3)
        rec["heldout_calmer_half"]=round(corr(M[nA<=nA.median()][w1],M[nA<=nA.median()][w2]),3)
        rows.append(rec)
    return rows

def fig_groups(grp):
    d=pd.DataFrame(grp)
    cols=["heldout_Q1_calmest","heldout_Q2","heldout_Q3","heldout_Q4_noisiest"]
    fig,ax=plt.subplots(figsize=(8.5,5)); x=np.arange(4)
    for _,r in d.iterrows():
        ax.plot(x,[r[c] for c in cols],"o-",lw=2.4,ms=8,label=f"{r['label']} (full {r['heldout_full']:.2f})")
    ax.set_xticks(x); ax.set_xticklabels(["calmest\nquartile","Q2","Q3","noisiest\nquartile"])
    ax.set_ylabel("held-out over-time correlation"); ax.set_ylim(0.4,1.0)
    ax.set_title("A stable mass and a noisy minority (monthly panel, classified out-of-sample)",
                 fontsize=12,weight="bold",loc="left")
    ax.legend(fontsize=10,frameon=False,loc="lower left"); ax.grid(axis="x",visible=False)
    fig.tight_layout(); fig.savefig(f"{FIGS}/people_groups.png",bbox_inches="tight")

def _em2(s, iters=300, floor=0.25):
    """Two-component 1-D Gaussian mixture on per-person noisiness, by EM. Returns the noisy
    weight, each component's mean/SD, and posterior P(noisy). Component SDs are floored at a
    quarter scale point so the stable class cannot collapse on the coarse discrete scale."""
    s=np.asarray(s,float); s=s[np.isfinite(s)]
    o=np.argsort(s); lo=s[o[:len(s)//2]]; hi=s[o[len(s)//2:]]
    mu=np.array([lo.mean(),hi.mean()]); sd=np.array([lo.std()+1e-6,hi.std()+1e-6]); pi=np.array([.5,.5])
    p=np.full((2,len(s)),0.5)
    for _ in range(iters):
        sd=np.maximum(sd,floor)
        p=np.stack([pi[k]*stats.norm.pdf(s,mu[k],sd[k]) for k in (0,1)]); p=p/p.sum(0)
        w=p.sum(1); pi=w/w.sum(); mu=(p*s).sum(1)/w; sd=np.sqrt((p*(s-mu[:,None])**2).sum(1)/w)
    if mu[0]>mu[1]: mu,sd,pi,p=mu[::-1],sd[::-1],pi[::-1],p[::-1]   # class 1 = noisy (higher mean)
    return dict(pi_noisy=float(pi[1]),mu=mu,sd=np.maximum(sd,floor),post_noisy=p[1])

def mixture_fit(df, item):
    """Fit the two-class mixture for one monthly item: the fraction in the noisy class and
    each class's reliability. Reliability is reported two ways — a model-based
    tau^2/(tau^2+sigma_c^2), and the trustworthy held-out over-time correlation within each
    class (classify on one wave-half, correlate on the disjoint half)."""
    lab,stem,waves,lo,hi=MONTHLY[item]
    cols=[f"{stem}W{w}" for w in waves]; M=clean(df,cols,lo,hi); M.columns=waves; M=M.dropna()
    waves=list(np.array(waves)); A=waves[0::2]; B=waves[1::2]; w1,w2=B[0],B[-1]; T=len(waves)
    s_full=M[waves].std(1,ddof=1).values; fit=_em2(s_full)
    sig2=fit["mu"]**2; m=M[waves].mean(1).values
    tau2=max(m.var()-(fit["pi_noisy"]*sig2[1]+(1-fit["pi_noisy"])*sig2[0])/T, 1e-6)
    rel=tau2/(tau2+sig2)
    fa=_em2(M[A].std(1,ddof=1).values); cls=fa["post_noisy"]>0.5
    r=lambda sel: corr(M.loc[sel,w1],M.loc[sel,w2])
    rec=dict(item=item,label=lab,N=len(M),pi_noisy=round(fit["pi_noisy"],3),
        reliability_stable=round(float(rel[0]),3), reliability_noisy=round(float(rel[1]),3),
        heldout_r_stable=round(r(~cls),3), heldout_r_noisy=round(r(cls),3),
        noisiness_stable=round(float(fit["mu"][0]),3), noisiness_noisy=round(float(fit["mu"][1]),3))
    plot=dict(item=item,label=lab,s=s_full,mu=fit["mu"],sd=fit["sd"],pi=fit["pi_noisy"],
              r_stable=rec["heldout_r_stable"],r_noisy=rec["heldout_r_noisy"])
    return rec, plot

def fig_mixture(plots):
    fig,axes=plt.subplots(1,len(plots),figsize=(6.6*len(plots),4.6),squeeze=False); axes=axes[0]
    for ax,p in zip(axes,plots):
        s=p["s"]; bins=np.linspace(0,max(2.0,s.max()),31); bw=bins[1]-bins[0]; n=len(s)
        ax.hist(s,bins=bins,color="#cfd6dc",edgecolor="white")
        x=np.linspace(0,bins[-1],300)
        ax.plot(x,(1-p["pi"])*n*bw*stats.norm.pdf(x,p["mu"][0],p["sd"][0]),color=BLUE,lw=2.4,
                label=f"stable class  ({1-p['pi']:.0%}, held-out r={p['r_stable']:.2f})")
        ax.plot(x,p["pi"]*n*bw*stats.norm.pdf(x,p["mu"][1],p["sd"][1]),color=RED,lw=2.4,
                label=f"noisy class  ({p['pi']:.0%}, held-out r={p['r_noisy']:.2f})")
        ax.set_title(p["label"],fontsize=11.5,weight="bold"); ax.set_xlabel("individual noisiness (within-person SD, scale points)")
        ax.set_ylabel("respondents"); ax.legend(fontsize=9,frameon=False); ax.grid(axis="x",visible=False)
    fig.suptitle("Two classes fit to the monthly panel: a stable majority and a noisy minority",
                 y=1.02,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/people_mixture.png",bbox_inches="tight")

def clean_removal(unit):
    """Remove the noisy 10% and recompute wave1<->wave3 correlation two ways: by wave-2 bounce
    (a signal independent of r13 -> honest) vs by total within-person volatility (the standard
    trim, which selects on r13 itself -> circular). The gap is the regression-to-the-mean
    artifact. Averaged over the unit's item x panel cells."""
    rows=[]
    for tag,df,specs in unit_panels(unit):
        for sp in specs:
            Y=swing.extract_waves(df,sp["cols"],sp["lo"],sp["hi"])
            if Y is None: continue
            r13=corr(Y[:,0],Y[:,2])
            bounce=np.abs(Y[:,1]-(Y[:,0]+Y[:,2])/2); totvol=Y.std(1,ddof=0)
            kB=bounce<=np.quantile(bounce,0.90); kT=totvol<=np.quantile(totvol,0.90)
            rows.append((r13, corr(Y[kB,0],Y[kB,2]), corr(Y[kT,0],Y[kT,2])))
    if not rows: return None
    a=np.array(rows)
    return dict(source=unit, n_cells=len(rows), base_r13=round(float(a[:,0].mean()),3),
        gain_remove_by_bounce=round(float((a[:,1]-a[:,0]).mean()),3),
        gain_remove_by_totalvol=round(float((a[:,2]-a[:,0]).mean()),3))

def stochastic_systematic(unit):
    mats=[swing.extract_waves(df,sp["cols"],sp["lo"],sp["hi"])
          for _,df,specs in unit_panels(unit) for sp in specs]
    mats=[m for m in mats if m is not None]
    if not mats: return None
    Y=np.vstack(mats)
    def top10(x): x=np.sort(x)[::-1]; return x[:max(1,len(x)//10)].sum()/x.sum() if x.sum()>0 else np.nan
    D=Y[:,2]-Y[:,0]; B=Y[:,1]-(Y[:,0]+Y[:,2])/2
    ns=[]; nsy=[]
    for _ in range(20):
        S=swing.copula_null(Y,len(Y)); Dn=S[:,2]-S[:,0]; Bn=S[:,1]-(S[:,0]+S[:,2])/2
        ns.append(top10(2*Bn**2)); nsy.append(top10(Dn**2/2))
    return dict(source=unit,N=len(Y),
        stoch_top10=round(top10(2*B**2),3), stoch_top10_null=round(float(np.mean(ns)),3),
        stoch_excess=round(top10(2*B**2)/np.mean(ns),3),
        syst_top10=round(top10(D**2/2),3), syst_top10_null=round(float(np.mean(nsy)),3),
        syst_excess=round(top10(D**2/2)/np.mean(nsy),3))

# ============================================================ C. who is noisy
def noise_and_position(df, specs):
    """Per respondent: mean standardized bounce |B| (noisiness) and mean extremity (distance
    from the scale midpoint, 1=at a pole with no room to move, 0=dead center), across items."""
    Bz=[]; Pz=[]
    for sp in specs:
        Y=clean(df,sp["cols"],sp["lo"],sp["hi"]); mid=(sp["lo"]+sp["hi"])/2; half=(sp["hi"]-sp["lo"])/2
        b=(Y.iloc[:,1]-(Y.iloc[:,0]+Y.iloc[:,2])/2).abs()
        Bz.append(((b-b.mean())/b.std()).rename(sp["key"]))
        Pz.append(((Y.mean(1)-mid).abs()/half).rename(sp["key"]))
    B=pd.concat(Bz,axis=1); P=pd.concat(Pz,axis=1)
    keep=B.notna().sum(1)>=2
    return B.mean(1).where(keep), P.mean(1).where(keep)

def covar_gradient(unit):
    if unit=="gss":
        df=swing.load_gss()["2006-10"]
        specs=[dict(key=s,cols=[f"{s}_{w}" for w in (1,2,3)],lo=lo,hi=hi)
               for s,(l,lo,hi) in swing.GSS_ITEMS.items()]
        noise,pos=noise_and_position(df,specs)
        covs={"education (degree)":pd.to_numeric(df["degree_1"],errors="coerce"),
              "age":pd.to_numeric(df["age_1"],errors="coerce").where(lambda a:a.between(18,89))}
    elif unit=="anes7276":
        df=swing.load_anes("anes7276"); specs=swing.ANES_UNITS["anes7276"][1]
        noise,pos=noise_and_position(df,specs)
        covs={"education":pd.to_numeric(df["V720300"],errors="coerce").where(lambda x:x<=87),
              "political interest":6-pd.to_numeric(df["V720476"],errors="coerce").where(lambda x:x.between(1,4)),
              "political info":6-pd.to_numeric(df["V720429"],errors="coerce").where(lambda x:x.between(1,5))}
    else:
        return []
    rows=[]
    for name,c in covs.items():
        d=pd.DataFrame({"noise":noise,"pos":pos,"cov":c}).dropna()
        if len(d)<100: continue
        d["q"]=pd.qcut(d["cov"].rank(method="first"),4,labels=["Q1","Q2","Q3","Q4"])
        m=d.groupby("q",observed=True)["noise"].mean()
        # partial effect of covariate on noise, controlling scale position
        X=np.column_stack([np.ones(len(d)),z(d["cov"]),z(d["pos"])]); b,*_=np.linalg.lstsq(X,z(d["noise"].values),rcond=None)
        rows.append(dict(source=unit,covariate=name,N=len(d),
            noise_lowQ=round(float(m.iloc[0]),3), noise_highQ=round(float(m.iloc[-1]),3),
            low_minus_high=round(float(m.iloc[0]-m.iloc[-1]),3),
            spearman_raw=round(spear(d["cov"],d["noise"]),3),
            beta_cov_ctrl_position=round(float(b[1]),3), beta_position=round(float(b[2]),3)))
    return rows

# ============================================================ figures
def fig_oos(oos):
    d=pd.DataFrame(oos); items=list(MONTHLY); x=np.arange(len(items)); w=0.34
    fig,ax=plt.subplots(1,2,figsize=(13,4.8))
    rl=d.drop_duplicates("item").set_index("item")
    ax[0].bar(x-w/2,[rl.loc[i,"real_reliability"] for i in items],w,color=RED,label="real data")
    ax[0].bar(x+w/2,[rl.loc[i,"null_reliability"] for i in items],w,color=GRAY,label="homogeneous null")
    ax[0].set_xticks(x); ax[0].set_xticklabels([MONTHLY[i][0] for i in items]); ax[0].set_ylim(0,0.6)
    ax[0].set_ylabel("noisiness persistence (half-A → half-B)")
    ax[0].set_title("Is 'noisy' a real type? Only above the null",fontsize=12,weight="bold",loc="left")
    ax[0].legend(fontsize=9,frameon=False); ax[0].grid(axis="x",visible=False)
    d10=d[d.k==0.10].set_index("item"); w2=0.26
    ax[1].bar(x-w2,[d10.loc[i,"oos_gain"] for i in items],w2,color=RED,label="out-of-sample (honest)")
    ax[1].bar(x,[d10.loc[i,"circular_gain"] for i in items],w2,color=GRAY,label="circular (inflated)")
    ax[1].bar(x+w2,[d10.loc[i,"null_oos_gain"] for i in items],w2,color=GREEN,alpha=0.7,label="homogeneous null")
    ax[1].set_xticks(x); ax[1].set_xticklabels([MONTHLY[i][0] for i in items]); ax[1].axhline(0,color=INK,lw=0.8)
    ax[1].set_ylabel("gain in over-time correlation")
    ax[1].set_title("Removing the noisy 10% barely helps",fontsize=12,weight="bold",loc="left")
    ax[1].legend(fontsize=9,frameon=False); ax[1].grid(axis="x",visible=False)
    fig.suptitle("Monthly panel: a real noisy type for ideology, a scale-position mirage for party id",
                 y=1.02,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/people_oos_noise.png",bbox_inches="tight")

def fig_covar(cov):
    d=pd.DataFrame(cov)
    if d.empty: return
    fig,ax=plt.subplots(figsize=(9,4.8)); y=np.arange(len(d))
    ax.barh(y,d["low_minus_high"],color=[RED if v>0 else GRAY for v in d["low_minus_high"]])
    for i,v in enumerate(d["low_minus_high"]): ax.text(v+0.005,i,f"{v:+.2f}",va="center",fontsize=9)
    ax.axvline(0,color=INK,lw=1); ax.set_yticks(y)
    ax.set_yticklabels([f"{r.source}: {r.covariate}" for r in d.itertuples()],fontsize=9); ax.invert_yaxis()
    ax.set_xlabel("excess noisiness of the LOW group  (bottom minus top quartile, z units)")
    ax.set_title("Who is noisy? The less-educated and less-informed (survives scale-position control)",
                 fontsize=11.5,weight="bold",loc="left"); ax.grid(axis="y",visible=False)
    fig.tight_layout(); fig.savefig(f"{FIGS}/people_covariates.png",bbox_inches="tight")

def main():
    df0809=swing.load_anes("anes0809"); oos=[]; grp=[]; mix=[]; mixplots=[]
    if df0809 is not None:
        for item in MONTHLY: oos+=monthly_oos(df0809,item)
        pd.DataFrame(oos).to_csv(f"{OUT}/people_oos_noise.csv",index=False)
        grp=noisiness_groups(df0809)
        pd.DataFrame(grp).to_csv(f"{OUT}/people_groups.csv",index=False)
        for item in MONTHLY:
            rec,plot=mixture_fit(df0809,item); mix.append(rec); mixplots.append(plot)
        pd.DataFrame(mix).to_csv(f"{OUT}/people_mixture.csv",index=False)
    conc=[r for u in ("anes5660","anes7276","gss","anes0809") for r in [stochastic_systematic(u)] if r]
    pd.DataFrame(conc).to_csv(f"{OUT}/people_noise_concentration.csv",index=False)
    rem=[r for u in ("gss","anes5660","anes7276","anes0809") for r in [clean_removal(u)] if r]
    pd.DataFrame(rem).to_csv(f"{OUT}/people_removal.csv",index=False)
    cov=[r for u in ("gss","anes7276") for r in covar_gradient(u)]
    pd.DataFrame(cov).to_csv(f"{OUT}/people_covariates.csv",index=False)
    if oos: fig_oos(oos)
    if grp: fig_groups(grp)
    if df0809 is not None and mixplots: fig_mixture(mixplots)
    fig_covar(cov)
    if grp:
        print("=== A0. two kinds of people: held-out over-time correlation by noisiness quartile ===")
        print(pd.DataFrame(grp).to_string(index=False))
        print("\n=== A0b. fitted two-class mixture (fraction noisy + per-class reliability) ===")
        print(pd.DataFrame(mix).to_string(index=False))
    if oos:
        print("\n=== A. monthly: is 'noisy' a real type? (real vs null persistence) + honest removal ===")
        print(pd.DataFrame(oos).to_string(index=False))
    print("\n=== B. concentration of noise (stochastic) vs drift (systematic), real vs null ===")
    print(pd.DataFrame(conc).to_string(index=False))
    print("\n=== B2. removing the noisy 10%: honest (wave-2 bounce) vs standard (total vol) trim ===")
    print(pd.DataFrame(rem).to_string(index=False))
    print("\n=== C. who is noisy? (bottom-minus-top quartile, and partial effect net of position) ===")
    print(pd.DataFrame(cov).to_string(index=False))
    print("\nwrote tabs/people_groups.csv, tabs/people_mixture.csv, tabs/people_oos_noise.csv, "
          "tabs/people_noise_concentration.csv, tabs/people_removal.csv, tabs/people_covariates.csv, "
          "figs/people_groups.png, figs/people_mixture.png, figs/people_oos_noise.png, figs/people_covariates.png")

if __name__=="__main__":
    main()
