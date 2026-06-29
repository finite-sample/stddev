"""
trajectories.py — individual over-time paths in the ANES 2008-09 monthly panel.

The three-wave diagnostics in swing.py read panels spaced two years apart, where genuine
attitude change is plausible. The 2008-09 ANES panel re-interviewed the same people about
monthly, so movement over a single step is a much sharper test: you cannot truly become a
conservative one month and a liberal the next. This script measures how much individuals
move, and how often they cross to the other side of the scale — overall and within the
tightest (consecutive, ~1-month-apart) windows.

Uses the panel's pre-harmonized 7-point derived scales (DER09 = liberal-conservative,
DER08 = party identification) at the waves where each is measured. Wave cadence is ~monthly,
so the wave number doubles as an approximate month axis.

Writes (clean record files, no intermediates):
  tabs/anes0809_volatility.csv   per item: how many move, by how much, how many change sides
  tabs/anes0809_stepflips.csv    per consecutive wave pair: one-step jumps and side-flips
  figs/anes0809_trajectories.png individual paths, side-changers highlighted
  figs/anes0809_volatility.png   the headline numbers as a bar chart

Run:  python3 trajectories.py   (after the ANES 2008-09 file is in data/anes/)
"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import swing

plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.grid":True,"grid.alpha":0.25,"figure.dpi":140})
ROOT=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.join(ROOT,"tabs"); FIGS=os.path.join(ROOT,"figs")
os.makedirs(OUT,exist_ok=True); os.makedirs(FIGS,exist_ok=True)
INK="#1a1a1a"; RED="#c0392b"; GRAY="#9a9a9a"; BLUE="#2471a3"

# item -> (label, lo, hi, midpoint, [waves], "low side", "high side")
ITEMS={
 "libcon": ("Liberal-conservative", 1, 7, 4, [1,2,6,10,11],        "liberal",  "conservative", "DER09"),
 "partyid":("Party identification", 0, 6, 3, [1,9,10,11,17,19],    "Democrat", "Republican",   "DER08"),
}

def matrix(df, stem, waves, lo, hi):
    """Per-person values across the item's waves (one column per wave); plus the complete-
    case subset used for whole-panel statistics. Same NA policy as swing.extract_waves."""
    cols=[f"{stem}W{w}" for w in waves]
    M=df[cols].apply(pd.to_numeric, errors="coerce")
    for c in cols: M.loc[(M[c]<lo)|(M[c]>hi), c]=np.nan
    M.columns=waves
    return M

def summarize(M, mid):
    """Whole-panel movement stats on respondents observed at every wave of the item."""
    Y=M.dropna().values
    n=len(Y); rng=Y.max(1)-Y.min(1)
    return dict(n=n,
        mean_sd=round(float(Y.std(1,ddof=0).mean()),3),
        mean_range=round(float(rng.mean()),3),
        pct_flat=round(float(np.mean(rng==0)),4),
        pct_move2=round(float(np.mean(rng>=2)),4),
        pct_move3=round(float(np.mean(rng>=3)),4),
        pct_changed_sides=round(float(np.mean((Y<mid).any(1)&(Y>mid).any(1))),4))

def step_flips(M, mid, waves):
    """One-step movement between each consecutive wave pair (the tight, ~monthly windows)."""
    rows=[]
    for a,b in zip(waves[:-1], waves[1:]):
        p=M[[a,b]].dropna(); va,vb=p[a].values,p[b].values
        rows.append(dict(wave_from=a, wave_to=b, gap_waves=b-a, n=len(p),
            pct_move2=round(float(np.mean(np.abs(va-vb)>=2)),4),
            pct_flip_sides=round(float(np.mean(((va<mid)&(vb>mid))|((va>mid)&(vb<mid)))),4)))
    return rows

def fig_trajectories(mats):
    """Spaghetti of individual paths; people who land on both sides of the midpoint are
    drawn in red over a gray backdrop of same-side respondents, so the volume of unstable
    trajectories is visible at a glance."""
    rng=np.random.default_rng(11)
    fig,axes=plt.subplots(1,len(mats),figsize=(7.2*len(mats),5.4),squeeze=False); axes=axes[0]
    for ax,(key,M,mid) in zip(axes,mats):
        lab,lo,hi,_,waves,los,his,_=ITEMS[key]
        Y=M.dropna(); vals=Y.values; idx=np.arange(len(Y))
        changed=(vals<mid).any(1)&(vals>mid).any(1)
        x=np.array(waves,dtype=float)
        # gray backdrop: a sample of same-side respondents; red: a sample of side-changers
        for grp,col,a,lw,z,cap in [(~changed,GRAY,0.10,0.8,1,400),(changed,RED,0.45,1.2,3,400)]:
            who=idx[grp]; pick=rng.choice(who,size=min(cap,len(who)),replace=False) if len(who) else []
            for i in pick:
                jit=rng.normal(0,0.07,size=len(waves))
                ax.plot(x, vals[i]+jit, color=col, alpha=a, lw=lw, zorder=z)
        ax.axhline(mid,color=INK,lw=1.4,ls="--",zorder=4)
        ax.text(x[-1],mid+0.12,"  midpoint",fontsize=9,va="bottom",ha="right",color=INK)
        ax.text(0.02,0.97,his,transform=ax.transAxes,fontsize=9,va="top",color="#444")
        ax.text(0.02,0.03,los,transform=ax.transAxes,fontsize=9,va="bottom",color="#444")
        pct=np.mean(changed)
        ax.set_title(f"{lab}\n{pct:.0%} land on both sides across ~monthly waves",fontsize=11,weight="bold")
        ax.set_xlabel("wave  (2008-09 panel, interviewed about monthly)")
        ax.set_ylabel("self-placement"); ax.set_xticks(x); ax.set_ylim(lo-0.6,hi+0.6); ax.grid(alpha=0.2)
    fig.suptitle("Individual trajectories in a monthly panel: red = crossed to the other side",
                 y=1.02,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/anes0809_trajectories.png",bbox_inches="tight")

def fig_volatility(summ, steps):
    """Headline numbers as plain bars: how many move, how many switch sides, and the most
    alarming one — switching sides within a single ~monthly step."""
    fig,axes=plt.subplots(1,len(summ),figsize=(6.4*len(summ),4.6),squeeze=False); axes=axes[0]
    for ax,(key,s) in zip(axes,summ.items()):
        lab=ITEMS[key][0]
        tight=max((r["pct_flip_sides"] for r in steps[key] if r["gap_waves"]==1), default=0.0)
        names=["never\nmove","move\n≥2 pts","changed\nsides\n(panel)","flipped sides\nin 1 month"]
        vals=[s["pct_flat"],s["pct_move2"],s["pct_changed_sides"],tight]
        cols=[GRAY,BLUE,RED,"#7b241c"]
        ax.bar(names,[v*100 for v in vals],color=cols)
        for i,v in enumerate(vals): ax.text(i,v*100+0.6,f"{v:.0%}",ha="center",fontsize=10,weight="bold")
        ax.set_title(f"{lab}  (N={s['n']:,})",fontsize=11,weight="bold")
        ax.set_ylabel("% of respondents"); ax.set_ylim(0,max(45,max(vals)*100+8)); ax.grid(axis="x",visible=False)
    fig.suptitle("How much do people really move in a monthly panel?",y=1.02,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/anes0809_volatility.png",bbox_inches="tight")

def main():
    df=swing.load_anes("anes0809")
    if df is None:
        print("[skip] anes0809: drop anes2008_2009panelpor.zip in data/anes/"); return
    summ={}; steps={}; mats=[]; srows=[]; frows=[]
    for key,(lab,lo,hi,mid,waves,los,his,stem) in ITEMS.items():
        M=matrix(df, stem, waves, lo, hi)
        s=summarize(M,mid); summ[key]=s; steps[key]=step_flips(M,mid,waves)
        mats.append((key,M,mid))
        srows.append(dict(item=key,label=lab,**s))
        for r in steps[key]: frows.append(dict(item=key,**r))
        print(f"\n=== {lab} (N={s['n']:,}, waves {waves}) ===")
        print(f"  never move {s['pct_flat']:.0%} | move ≥2pt {s['pct_move2']:.0%} | "
              f"move ≥3pt {s['pct_move3']:.0%} | mean range {s['mean_range']:.2f}")
        print(f"  CHANGED SIDES across panel ({los}↔{his}): {s['pct_changed_sides']:.0%}")
        for r in steps[key]:
            tag=" <= ~1 month" if r["gap_waves"]==1 else ""
            print(f"   W{r['wave_from']}->W{r['wave_to']}: move≥2pt {r['pct_move2']:.0%}  "
                  f"flip sides {r['pct_flip_sides']:.0%}{tag}")
    pd.DataFrame(srows).to_csv(f"{OUT}/anes0809_volatility.csv",index=False)
    pd.DataFrame(frows).to_csv(f"{OUT}/anes0809_stepflips.csv",index=False)
    fig_trajectories(mats); fig_volatility(summ,steps)
    print("\nwrote tabs/anes0809_volatility.csv, tabs/anes0809_stepflips.csv, "
          "figs/anes0809_trajectories.png, figs/anes0809_volatility.png")

if __name__=="__main__":
    main()
