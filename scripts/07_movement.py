"""
07_movement.py — how much do people actually move? The elegant descriptive backbone.

Pools every harmonized item's wave-to-wave changes (x2-x1 and x3-x2) per source and tabulates
the distribution of change in scale points: the share who stay put, move ±1, move ≥2, etc.
Points are ordinal and a ±1 means more on a 3-point item than a 7-point one, so the summary is
also reported split by scale length.

Writes tabs/movement_hist.csv, tabs/movement_summary.csv, figs/movement_hist.png.
Run after 02_diagnostics.py:  python3 scripts/07_movement.py
"""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import common as C
from common import INK, RED, BLUE, GRAY, OUT, FIGS

SOURCES=[("gss","GSS 2006-14"),("anes5660","ANES 1956-60"),
         ("anes7276","ANES 1972-76"),("anes0809","ANES 2008-09")]

def changes_by_source(source):
    """All wave-to-wave changes pooled across the source's items, with each change's item
    scale length (points) alongside, so we can also split by scale length."""
    ch=[]; pts=[]
    for tag,df,specs in C.unit_panels(source):
        for sp in specs:
            Y=C.extract_waves(df,sp["cols"],sp["lo"],sp["hi"])
            if Y is None: continue
            d=np.concatenate([Y[:,1]-Y[:,0], Y[:,2]-Y[:,1]])
            ch.append(d); pts.append(np.full(len(d), sp["hi"]-sp["lo"]+1))
    return (np.concatenate(ch), np.concatenate(pts)) if ch else (np.array([]), np.array([]))

def summary(ch):
    a=np.abs(ch); n=len(ch)
    return dict(n_changes=n, pct_flat=round(float(np.mean(a==0)),4),
        pct_within1=round(float(np.mean(a<=1)),4), pct_move1=round(float(np.mean(a==1)),4),
        pct_ge2=round(float(np.mean(a>=2)),4), mean_abs_change=round(float(a.mean()),3))

def main():
    hist_rows=[]; summ_rows=[]; per_source={}
    for src,label in SOURCES:
        ch,pts=changes_by_source(src)
        if len(ch)==0: continue
        per_source[src]=ch
        s=summary(ch); summ_rows.append(dict(source=src,label=label,scale="all",**s))
        for p in sorted(set(int(x) for x in pts)):                       # also split by scale length
            summ_rows.append(dict(source=src,label=label,scale=f"{p}pt",**summary(ch[pts==p])))
        vals,counts=np.unique(np.rint(ch).astype(int),return_counts=True)
        for v,c in zip(vals,counts):
            hist_rows.append(dict(source=src,change=int(v),count=int(c),share=round(c/len(ch),5)))
    pd.DataFrame(hist_rows).to_csv(f"{OUT}/movement_hist.csv",index=False)
    summ=pd.DataFrame(summ_rows); summ.to_csv(f"{OUT}/movement_summary.csv",index=False)

    # ---- figure: per-source change histogram centered on 0 ----
    srcs=[s for s,_ in SOURCES if s in per_source]
    fig,axes=plt.subplots(1,len(srcs),figsize=(4.1*len(srcs),4.2),sharey=True,squeeze=False); axes=axes[0]
    lim=4
    for ax,src in zip(axes,srcs):
        ch=per_source[src]; label=dict(SOURCES)[src]
        x=np.arange(-lim,lim+1)
        share=[np.mean(np.clip(np.rint(ch),-lim,lim)==v)*100 for v in x]
        ax.bar(x,share,color=[GRAY if v==0 else (BLUE if abs(v)==1 else RED) for v in x])
        s=summary(ch)
        ax.set_title(f"{label}\n{s['pct_flat']:.0%} stay put · {s['pct_move1']:.0%} move ±1 · {s['pct_ge2']:.0%} move ≥2",
                     fontsize=10.5,weight="bold")
        ax.set_xlabel("change between adjacent waves (scale points)"); ax.set_xticks(x)
        ax.axvline(0,color=INK,lw=0.6)
    axes[0].set_ylabel("% of wave-to-wave changes")
    fig.suptitle("How much do people move between waves? Most stay put or shift one point",
                 y=1.02,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/movement_hist.png",bbox_inches="tight")

    print("=== movement summary (all items pooled, and split by scale length) ===")
    print(summ[["source","scale","n_changes","pct_flat","pct_move1","pct_ge2","mean_abs_change"]].to_string(index=False))
    print("\nwrote tabs/movement_hist.csv, tabs/movement_summary.csv, figs/movement_hist.png")

if __name__=="__main__":
    main()
