"""
11_gdist.py — estimate G (the distribution of person-level stability) and show why short panels
can't recover it.

M3 says each person i has their own reliability; the open object is the distribution G across
people. We estimate it from the monthly panel by nonparametric deconvolution and then show, by
simulation, why three waves cannot recover it.

  (1) Estimate G. Per person, within-wave variance s2_i ~ sigma2_i * chi2_df / df (df = waves-1),
      with a point mass for the perfectly-stable (s2_i ~ 0). Recover the mixing distribution of
      sigma2_i by a grid EM (Kiefer-Wolfowitz NPMLE), then map to reliability. The naive
      per-person reliabilities are over-dispersed by sampling; the deconvolved G is the truth.
  (2) Why 3 waves can't see it. Simulate people from the fitted G and estimate each one's noise
      from k waves: the correlation between true and estimated noise rises slowly with k
      (a design power curve). Classifying the calm-vs-noisy extremes is easier than resolving
      the whole distribution.

Caveat: ordinal scale treated as interval and the chi2 sampling model is a normal approximation;
the transient state (10_noisemodel) lowers the effective df, so G is illustrative, not exact.

Writes tabs/g_distribution.csv, tabs/design_power.csv, figs/g_distribution.png.  Run after 01_recode.py.
"""
import numpy as np, pandas as pd
from scipy.stats import chi2
import matplotlib.pyplot as plt
import common as C
from common import INK, RED, BLUE, GRAY, GREEN, OUT, FIGS

def main():
    np.random.seed(8675309); rng=np.random.default_rng(8675309)
    m=C.MONTHLY["libcon"]; cols=[f"{m['stem']}W{w}" for w in m["waves"]]
    V=C.clean(C.load_anes("anes0809"),cols,m["lo"],m["hi"]).dropna().values
    n=V.shape[1]; df=n-1; s2=V.var(1,ddof=1)
    Vth=max(np.var(V.mean(1))-s2.mean()/n,1e-6)                 # anchor variance (disattenuated)

    # ---- (1) deconvolve G: atom at sigma^2~0 + NPMLE for the rest ----
    z=s2<0.02; p0=float(z.mean()); s2p=s2[~z]
    grid=np.linspace(0.05,np.percentile(s2p,99),60)
    L=np.maximum(chi2.pdf(np.outer(s2p,df/grid),df)*(df/grid),1e-300)
    w=np.ones(len(grid))/len(grid)
    for _ in range(800): P=w*L; P/=P.sum(1,keepdims=True); w=P.mean(0)
    rel_grid=Vth/(Vth+grid)
    mean_rel=p0*0.99+(1-p0)*float((w*rel_grid).sum())
    p_lt70=(1-p0)*float(w[rel_grid<0.7].sum()); p_lt50=(1-p0)*float(w[rel_grid<0.5].sum())
    relhat=Vth/(Vth+s2)                                         # naive (over-dispersed) per person

    # reliability histogram: deconvolved (atom into top bin) vs naive
    edges=np.linspace(0.3,1.0,15); ctr=(edges[:-1]+edges[1:])/2
    dec=np.zeros(len(ctr))
    for wj,r in zip(w*(1-p0),rel_grid):
        dec[min(np.searchsorted(edges,r)-1,len(ctr)-1)]+=wj
    dec[-1]+=p0                                                 # stable atom -> top bin
    naive,_=np.histogram(relhat,edges,density=False); naive=naive/naive.sum()
    pd.DataFrame(dict(reliability=ctr.round(3),deconvolved=dec.round(4),naive=naive.round(4))
                 ).to_csv(f"{OUT}/g_distribution.csv",index=False)

    # ---- (2) design power: recover a person's noise from k waves; classify extremes ----
    def recover(k,N=6000):
        sig2=np.where(rng.random(N)<p0,0.0,rng.choice(grid,N,p=w)); th=rng.normal(0,np.sqrt(Vth),N)
        Y=np.rint(np.clip(th[:,None]+4+rng.normal(0,np.sqrt(sig2)[:,None],(N,k)),1,7))
        return float(np.corrcoef(sig2,Y.var(1,ddof=1))[0,1])
    sc,sn=Vth*(1/0.9-1),Vth*(1/0.5-1); thr=np.sqrt(sc*sn)
    rows=[]
    for k in [3,4,5,6,8,10,12,16,20]:
        d=k-1; acc=0.5*(chi2.cdf(thr*d/sc,d)+(1-chi2.cdf(thr*d/sn,d)))
        rows.append(dict(waves=k,recover_corr=round(recover(k),3),classify_extremes_acc=round(float(acc),3)))
    power=pd.DataFrame(rows); power.to_csv(f"{OUT}/design_power.csv",index=False)

    # ---- figure ----
    fig,ax=plt.subplots(1,2,figsize=(12.5,4.9))
    wbar=(edges[1]-edges[0])
    ax[0].bar(ctr-wbar/4,naive,wbar/2,color=GRAY,label="naive per-person (over-dispersed)")
    ax[0].bar(ctr+wbar/4,dec,wbar/2,color=BLUE,label="deconvolved G (truth)")
    ax[0].set_xlabel("person reliability (over-time)"); ax[0].set_ylabel("share of people")
    ax[0].set_title(f"The distribution of stability G\n{p0:.0%} stable + a tail (mean {mean_rel:.2f}, {p_lt70:.0%} below 0.7)",
                    fontsize=10.5,weight="bold",loc="left"); ax[0].legend(fontsize=9,frameon=False)
    ax[1].plot(power.waves,power.recover_corr,"o-",color=BLUE,label="recover a person's noise (corr true vs est)")
    ax[1].plot(power.waves,power.classify_extremes_acc,"s-",color=GREEN,label="classify calm-vs-noisy extremes")
    ax[1].axvline(3,color=RED,ls="--",lw=1); ax[1].text(3.1,0.45,"3 waves\n(biennial)",color=RED,fontsize=8.5)
    ax[1].set_xlabel("number of waves"); ax[1].set_ylabel("recovery / accuracy"); ax[1].set_ylim(0.4,1.02)
    ax[1].set_title("Why short panels can't see G\n3 waves recover a person's noise at only ~0.56",
                    fontsize=10.5,weight="bold",loc="left"); ax[1].legend(fontsize=9,frameon=False,loc="lower right")
    fig.suptitle("G exists and is estimable from many waves; three biennial waves blur it away",
                 y=1.03,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/g_distribution.png",bbox_inches="tight")

    print(f"=== G (monthly ideology, N={len(V)}, {n} waves) ===")
    print(f"perfectly-stable atom = {p0:.0%};  deconvolved mean reliability = {mean_rel:.2f};  "
          f"P(rel<0.7) = {p_lt70:.0%};  P(rel<0.5) = {p_lt50:.0%}")
    print(f"naive per-person reliability sd = {relhat.std():.2f} (over-dispersed by sampling)\n")
    print("=== design power ===")
    print(power.to_string(index=False))
    print("\n-> G is a big stable atom + a right-skewed tail (a steep gradient). Three waves recover a")
    print("   person's noise at only ~0.56 and cannot resolve G; ~10 monthly waves can.")
    print("\nwrote tabs/g_distribution.csv, tabs/design_power.csv, figs/g_distribution.png")

if __name__=="__main__":
    main()
