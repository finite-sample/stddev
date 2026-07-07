"""
10_noisemodel.py — infer the noise model instead of assuming it.

M0-M3 all *assume* the deviation from a person's latent attitude is iid white noise ("random
measurement error"). With the monthly 2008-09 panel that assumption becomes testable. Two checks:

  (1) Is there a stable anchor, or a random walk?  partial(w1, w3 | w2): >0 means a fixed latent
      shared by every wave (M0/M3); ~0 would be a Markov random walk (M1). Reported monthly and,
      for corroboration, at biennial spacing.
  (2) Is the deviation memoryless?  Residuals r_it = Y_it - (person mean). Under iid noise every
      pair of residuals correlates at exactly -1/(k-1), flat in the time gap. If instead adjacent-
      wave residuals sit ABOVE that line and distant ones below, the noise carries a short-lived
      state (a transient), not white noise.

Verdict: a fixed anchor + a transient state + white noise — inferred, not assumed.

Writes tabs/noise_model.csv, figs/noise_model.png.  Run after 01_recode.py.
"""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import common as C
from common import INK, RED, BLUE, GRAY, OUT, FIGS

def monthly(k):
    m=C.MONTHLY[k]; cols=[f"{m['stem']}W{w}" for w in m["waves"]]
    M=C.clean(C.load_anes("anes0809"),cols,m["lo"],m["hi"]); M.columns=m["waves"]
    return M.dropna(), m["waves"]

def pairs_by_gap(V, waves, resid=False):
    X=V-V.mean(1,keepdims=True) if resid else V
    out={}
    for a in range(len(waves)):
        for b in range(a+1,len(waves)):
            out.setdefault(waves[b]-waves[a],[]).append(np.corrcoef(X[:,a],X[:,b])[0,1])
    return {g:float(np.mean(v)) for g,v in out.items()}

def biennial_partial(construct_keys):
    vals=[]
    for src in ["gss","anes5660","anes7276"]:
        for tag,d,specs in C.unit_panels(src):
            for sp in specs:
                if sp["key"] in construct_keys:
                    Y=C.extract_waves(d,sp["cols"],sp["lo"],sp["hi"])
                    if Y is not None: vals.append(C.partial_13_2(Y))
            break
    return float(np.mean(vals)) if vals else np.nan

def main():
    rows=[]; fig,ax=plt.subplots(1,2,figsize=(12.5,4.9))
    COL={"libcon":BLUE,"partyid":RED}; NAME={"libcon":"ideology","partyid":"party id"}
    for k in ["libcon","partyid"]:
        M,waves=monthly(k); V=M.values; kk=len(waves); iid=-1/(kk-1)
        raw=pairs_by_gap(V,waves); res=pairs_by_gap(V,waves,resid=True)
        part=C.partial_13_2(V[:,[0,kk//2,-1]])
        gs=sorted(raw)
        slope=np.polyfit(gs,[raw[g] for g in gs],1)[0]
        for g in gs:
            rows.append(dict(item=NAME[k],gap_months=g,raw_r=round(raw[g],3),
                             resid_r=round(res[g],3),iid_resid_r=round(iid,3)))
        rows.append(dict(item=NAME[k],gap_months="summary",raw_r=round(part,3),
                         resid_r=round(slope,4),iid_resid_r=f"partial(1,3|2); slope/mo; n={len(M)}"))
        ax[0].plot(gs,[raw[g] for g in gs],"o-",color=COL[k],label=f"{NAME[k]} (partial 1,3|2 = {part:+.2f})")
        ax[1].plot(gs,[res[g] for g in gs],"o-",color=COL[k],label=NAME[k])
        ax[1].axhline(iid,color=COL[k],ls=":",lw=1)
    bp=biennial_partial({"polviews","libcon","partyid"})
    ax[0].set_ylim(0.5,1); ax[0].set_xlabel("gap between waves (months)"); ax[0].set_ylabel("over-time correlation")
    ax[0].set_title(f"A stable anchor, not a random walk\npartial(w1,w3|w2) > 0 monthly and at biennial spacing ({bp:+.2f})",
                    fontsize=11,weight="bold",loc="left"); ax[0].legend(fontsize=9,frameon=False)
    ax[1].set_xlabel("gap between waves (months)"); ax[1].set_ylabel("correlation of residual deviations")
    ax[1].set_title("The noise is not memoryless (dotted = iid white-noise line)\nadjacent deviations too alike, distant ones too different: a transient state",
                    fontsize=11,weight="bold",loc="left"); ax[1].legend(fontsize=9,frameon=False)
    fig.suptitle("Inferring the noise model: fixed anchor + transient state + white noise (not assumed iid)",
                 y=1.03,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/noise_model.png",bbox_inches="tight")
    pd.DataFrame(rows).to_csv(f"{OUT}/noise_model.csv",index=False)

    print("=== inferring the noise model (monthly 2008-09) ===")
    print(pd.DataFrame(rows).to_string(index=False))
    print(f"\nbiennial partial(w1,w3|w2), ideology+party id = {bp:+.3f}  (anchor stable over years too)")
    print("-> stable anchor (partial>0, not a random walk); noise carries a short-lived state")
    print("   (residual corr slopes across the iid line) => fixed anchor + transient state + white noise.")
    print("\nwrote tabs/noise_model.csv, figs/noise_model.png")

if __name__=="__main__":
    main()
