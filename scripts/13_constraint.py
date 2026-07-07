"""
13_constraint.py — the constraint companion (cross-issue coherence), three analyses.

Constraint is a *cross-sectional* construct (do a person's issue positions cohere?), distinct from
the over-time-stability core but linked through the same measurement error. On the 2008-09 monthly
five-issue battery (ideology, party id, Iraq, environment, health):

  (a) Disattenuate constraint. Correct the cross-issue correlations for each item's over-time
      reliability (r_true = r / sqrt(rel_j rel_k)). Much of "low constraint" is measurement noise.
  (b) Same-people link. Is a person's over-time noisiness (on ideology) related to their cross-
      issue inconsistency (residual from the 1-D fit to their OTHER four issues — ideology excluded
      so the link is not mechanical)? And do education / interest predict both?
  (c) Constraint over time. Waves 1 and 11 carry all five issues (~10 months apart): is population
      constraint stable, and is a person's consistency a stable trait?

Writes tabs/constraint_disattenuated.csv, tabs/constraint_link.csv, tabs/constraint_overtime.csv,
figs/constraint.png.  Run after 01_recode.py.
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import common as C
from common import RED, BLUE, GRAY, GREEN, OUT, FIGS

DF=None
def col(v,lo,hi):
    s=pd.to_numeric(DF[v],errors="coerce"); return s.where((s>=lo)&(s<=hi))

# issue: (wave1 var, wave11 var, lo, hi, close test-retest pair for reliability)
ISS={"ideology":("DER09W1","DER09W11",1,7,("DER09W1","DER09W2")),
     "party id":("DER08W1","DER08W11",0,6,("DER08W10","DER08W11")),
     "environment":("W1T6","W11U6",1,5,("W9R6","W11U6")),
     "health care":("W1T9","W11U9",1,5,("W9R9","W11U9")),
     "Iraq":("W1Q1","W11QA1",1,2,("W9QA1","W11QA1"))}

def meanabs_r(X):
    R=X.corr().values; return float(np.mean(np.abs(R[np.triu_indices(X.shape[1],1)])))

def consistency(X):
    """-|residual from the 1-D ideal-point fit| per person (higher = more constrained)."""
    Zc=((X-X.mean())/X.std()).dropna()
    u,s,vt=np.linalg.svd(Zc-Zc.mean(),full_matrices=False)
    rec=np.outer(u[:,0]*s[0],vt[0])
    return pd.Series(-np.abs(Zc.values-rec-Zc.mean().values).mean(1),index=Zc.index)

def main():
    global DF; DF=C.load_anes("anes0809"); ks=list(ISS)
    w1=pd.DataFrame({k:col(v[0],v[2],v[3]) for k,v in ISS.items()})
    rel={k:float(col(v[4][0],v[2],v[3]).corr(col(v[4][1],v[2],v[3]))) for k,v in ISS.items()}

    # (a) disattenuate
    R=w1.corr(); rows=[]; raw=[]; dis=[]
    for i in range(len(ks)):
        for j in range(i+1,len(ks)):
            r=R.iloc[i,j]; t=r/np.sqrt(rel[ks[i]]*rel[ks[j]])
            rows.append(dict(item_a=ks[i],item_b=ks[j],raw_r=round(r,3),disattenuated_r=round(t,3)))
            raw.append(abs(r)); dis.append(abs(t))
    mean_raw,mean_dis=float(np.mean(raw)),float(np.mean(dis))
    da=pd.DataFrame(rows); da.to_csv(f"{OUT}/constraint_disattenuated.csv",index=False)

    # (b) same-people link (ideology excluded from consistency)
    idw=[f"DER09W{w}" for w in [1,2,6,10,11]]; M=pd.DataFrame({w:col(w,1,7) for w in idw})
    noisy=M.std(1).where(M.notna().sum(1)>=3)
    inc=-consistency(w1[[k for k in ks if k!="ideology"]])
    d=pd.concat([noisy.rename("noisy"),inc.rename("incon")],axis=1).dropna()
    link=float(stats.spearmanr(d.noisy,d.incon).correlation)
    inc_all=-consistency(w1); da2=pd.concat([noisy.rename("noisy"),inc_all.rename("incon")],axis=1).dropna()
    link_mech=float(stats.spearmanr(da2.noisy,da2.incon).correlation)
    edu=col("W1Y5",1,90); inter=col("W1K1",1,90); covrows=[]
    for name,y in [("over-time noisiness",noisy),("cross-issue inconsistency",inc)]:
        dd=pd.concat([y.rename("y"),edu.rename("edu"),inter.rename("int")],axis=1).dropna()
        covrows.append(dict(target=name,N=len(dd),
            corr_education=round(float(stats.spearmanr(dd.y,dd.edu).correlation),3),
            corr_interest=round(float(stats.spearmanr(dd.y,dd["int"]).correlation),3)))
    pd.DataFrame([dict(link_genuine=round(link,3),link_with_ideology_mechanical=round(link_mech,3),N=len(d))]
                 +covrows).to_csv(f"{OUT}/constraint_link.csv",index=False)

    # (c) constraint over time (waves 1 and 11)
    w11=pd.DataFrame({k:col(v[1],v[2],v[3]) for k,v in ISS.items()})
    r1,r11=meanabs_r(w1),meanabs_r(w11)
    c1,c11=consistency(w1),consistency(w11); dc=pd.concat([c1,c11],axis=1).dropna()
    trait=float(stats.spearmanr(dc.iloc[:,0],dc.iloc[:,1]).correlation)
    pd.DataFrame([dict(pop_meanr_wave1=round(r1,3),pop_meanr_wave11=round(r11,3),
        person_consistency_autocorr=round(trait,3),N=len(dc))]).to_csv(f"{OUT}/constraint_overtime.csv",index=False)

    # ---- figure ----
    fig,ax=plt.subplots(1,3,figsize=(14,4.4))
    ax[0].bar([0,1],[mean_raw,mean_dis],color=[GRAY,BLUE]); ax[0].set_xticks([0,1]); ax[0].set_xticklabels(["raw","disattenuated"])
    ax[0].set_ylabel("mean |cross-issue correlation|"); ax[0].set_ylim(0,0.7)
    ax[0].set_title(f"Measurement noise hides constraint\n{mean_raw:.2f} → {mean_dis:.2f} once you correct for reliability",fontsize=10.5,weight="bold",loc="left")
    ax[1].bar([0,1],[link_mech,link],color=[GRAY,GREEN]); ax[1].set_xticks([0,1]); ax[1].set_xticklabels(["with ideology\n(mechanical)","ideology excluded\n(genuine)"],fontsize=9)
    ax[1].set_ylabel("corr(over-time noisiness, inconsistency)"); ax[1].set_ylim(0,0.35)
    ax[1].set_title("Same-people link: modest, not identity\nthe noisy are somewhat the unconstrained",fontsize=10.5,weight="bold",loc="left")
    ax[2].bar([0,1,2],[r1,r11,trait],color=[BLUE,BLUE,GREEN]); ax[2].set_xticks([0,1,2])
    ax[2].set_xticklabels(["pop. constraint\nwave 1","pop. constraint\nwave 11","person consistency\nwave1↔wave11"],fontsize=9)
    ax[2].set_ylim(0,0.6); ax[2].set_ylabel("correlation")
    ax[2].set_title("Constraint over time: stable\npopulation flat; consistency a stable trait",fontsize=10.5,weight="bold",loc="left")
    fig.suptitle("Constraint: low raw but higher disattenuated, weakly tied to over-time noise, and stable over time",y=1.03,fontsize=12.5,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/constraint.png",bbox_inches="tight")

    print("test-retest reliabilities:",{k:round(rel[k],2) for k in ks})
    print(f"(a) mean |cross-issue r| raw={mean_raw:.3f} -> disattenuated={mean_dis:.3f}")
    print(f"(b) same-people link: genuine (ideology excluded)={link:+.3f}, mechanical (with ideology)={link_mech:+.3f}  N={len(d)}")
    print(pd.DataFrame(covrows).to_string(index=False))
    print(f"(c) population constraint wave1={r1:.3f}, wave11={r11:.3f}; person consistency autocorr={trait:+.3f}  N={len(dc)}")
    print("\nwrote tabs/constraint_disattenuated.csv, tabs/constraint_link.csv, tabs/constraint_overtime.csv, figs/constraint.png")

if __name__=="__main__":
    main()
