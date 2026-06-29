"""figures.py — all figures for 'Standard Deviants'. Run after swing.py.

One figure set per source unit (gss, anes5660, anes7276, anes0809), written as
figs/<unit>_fig*.png, plus a single data-free schematic figs/fig0_threepublics.png.
Reads the tidy record files swing.py writes (tabs/<unit>_results_by_item.csv and
tabs/<unit>_curves_by_item.csv); raw data for the explainer is loaded through swing's
own loaders so there is no second copy of the harmonization logic."""
import os
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import swing

plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.grid":True,"grid.alpha":0.25,"figure.dpi":140})
ROOT=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.join(ROOT,"tabs")
FIGS=os.path.join(ROOT,"figs"); os.makedirs(FIGS,exist_ok=True)
INK="#1a1a1a"; RED="#c0392b"; GRAY="#8a8a8a"; BLUE="#2471a3"; GREEN="#27ae60"

# Per-unit display: source label, explainer anchor item, and the (up to 4) items shown in
# the elbow panel. Anchors/shows fall back gracefully if an item is absent.
SOURCE={"gss":"GSS","anes5660":"ANES 1956-60","anes7276":"ANES 1972-76","anes0809":"ANES 2008-09"}
ANCHOR={"gss":"polviews","anes5660":"partyid","anes7276":"partyid","anes0809":"libcon"}
SHOW={"gss":["polviews","eqwlth","helppoor","natfare"],
      "anes5660":["partyid","aid_education","school_integ","isolationism"],
      "anes7276":["partyid","guar_jobs"],
      "anes0809":["partyid","libcon"]}

# --------------------------------------------------------------------------- data access
def load_unit_panels(unit):
    if unit=="gss": return swing.gss_unit()
    ptag,specs=swing.ANES_UNITS[unit]; df=swing.load_anes(unit)
    return [(ptag,df,specs)] if df is not None else []

def pooled_item(panels,key):
    mats=[]
    for _tag,df,specs in panels:
        sp=next((x for x in specs if x["key"]==key),None)
        if sp is None: continue
        Y=swing.extract_waves(df,sp["cols"],sp["lo"],sp["hi"])
        if Y is not None: mats.append(Y)
    return np.vstack(mats) if mats else None

def load_curves(unit):
    cc=pd.read_csv(f"{OUT}/{unit}_curves_by_item.csv")
    KS=np.sort(np.asarray(cc["k"].unique())); C={}
    for item,g in cc.groupby("item"):
        g=g.sort_values("k")
        C[item]=dict(real=g["real"].values,null=g["null"].values,disc=g["disc"].values,
                     pi=g["pi"].iloc[0],base=g["base"].iloc[0])
    return C,KS

# ------------------------------------------------------------------------- single schematic
def fig0():
    np.random.seed(7); N=40000
    fig,ax=plt.subplots(1,3,figsize=(15,4.3),sharey=True)
    sa=np.full(N,0.58); sb=np.where(np.random.rand(N)<0.39,0.02,0.95); sc=np.random.beta(2.9,2.1,N)
    for a,s,col,ttl in zip(ax,[sa,sb,sc],[GRAY,BLUE,RED],
        ['(a) Homogeneous\n"everyone the same" (Achen)',
         '(b) Two classes\n"attitudes + nonattitudes" (Converse)',
         '(c) Continuous tail\n"a gradient of volatility"']):
        a.hist(s,bins=np.linspace(0,1,41),color=col,alpha=0.88)
        a.axvline(0.58,color=INK,lw=1.6,ls="--"); a.set_xlim(0,1); a.set_title(ttl,fontsize=11)
        a.set_xlabel("individual stability  (own wave-to-wave correlation)")
        a.text(0.585,a.get_ylim()[1]*0.92,"  pop. corr = 0.58",fontsize=9,va="top")
    ax[0].set_ylabel("respondents")
    fig.suptitle("One number, three publics: the same 0.58 correlation, three different populations",
                 y=1.04,fontsize=13,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/fig0_threepublics.png",bbox_inches="tight")

# --------------------------------------------------------------------------- per-unit figures
def fig_explainer(unit,panels,res):
    key=ANCHOR.get(unit)
    Y=pooled_item(panels,key) if key else None
    if Y is None: return
    lab=res.groupby("item")["label"].first().get(key,key)
    np.random.seed(1); n=len(Y)
    def lor(M):
        ch=np.sort((np.diff(M,1)**2).sum(1))[::-1]; return np.cumsum(ch)/ch.sum()
    Z=np.stack([stats.norm.ppf(stats.rankdata(Y[:,j])/(n+1)) for j in range(3)],1)
    L=np.linalg.cholesky(np.corrcoef(Z,rowvar=False)+1e-9*np.eye(3))
    sim=np.random.randn(n,3)@L.T
    Nl=np.stack([np.quantile(Y[:,j],stats.norm.cdf(sim[:,j])) for j in range(3)],1)
    xr=np.arange(1,n+1)/n*100; lr=lor(Y)*100; ln=lor(Nl)*100; i=int(.10*n); r10,n10=lr[i],ln[i]
    fig,ax=plt.subplots(figsize=(8.5,6))
    ax.plot(xr,lr,color=RED,lw=2.5,label=f"real data (top 10% = {r10:.0f}%)")
    ax.plot(xr,ln,color=GRAY,lw=2.5,ls="--",label=f"homogeneous null (top 10% = {n10:.0f}%)")
    ax.plot([0,100],[0,100],color=INK,lw=1.2,ls=":",label="everyone churns equally (10%)")
    ax.axvline(10,color="gray",lw=1,alpha=0.5)
    ax.annotate("",xy=(10,10),xytext=(10,n10),arrowprops=dict(arrowstyle="<->",color="#555"))
    ax.annotate("",xy=(10,n10),xytext=(10,r10),arrowprops=dict(arrowstyle="<->",color=RED))
    ax.text(12,(10+n10)/2,f"concentration pure\nluck makes (10->{n10:.0f}%)",fontsize=9.5,color="#555",va="center")
    ax.text(12,(n10+r10)/2,f"genuine excess ({n10:.0f}->{r10:.0f}%)\nratio = {r10/n10:.2f}",fontsize=9.5,color=RED,va="center")
    ax.scatter([10,10,10],[10,n10,r10],color=[INK,GRAY,RED],s=45,zorder=5)
    ax.set_xlabel("% of respondents, most volatile first"); ax.set_ylabel("cumulative % of total churn")
    ax.set_title(f"How the excess ratio is built ({SOURCE[unit]}: {lab})",weight="bold",loc="left")
    ax.set_xlim(0,100); ax.set_ylim(0,100); ax.legend(loc="lower right",fontsize=10,frameon=False)
    fig.tight_layout(); fig.savefig(f"{FIGS}/{unit}_fig_explainer.png",bbox_inches="tight")

def fig1(unit,res):
    g=res.groupby("item").agg(lab=("label","first"),ex=("excess10","mean")).reset_index().sort_values("ex")
    npan=res["panel"].nunique()
    fig,ax=plt.subplots(figsize=(8.2,max(3.0,0.42*len(g)+1.5))); y=np.arange(len(g))
    if npan>1:
        for _,r in res.iterrows():
            yi=g.index.get_loc(g.index[g["item"]==r["item"]][0])
            ax.scatter(r["excess10"],yi,s=22,color=GRAY,alpha=0.55,zorder=2)
    ax.scatter(g["ex"],y,s=95,color=RED,zorder=3,label=f"mean across {npan} panel{'s' if npan>1 else ''}")
    ax.axvline(1.0,color=INK,lw=1.2,ls="--"); ax.text(1.005,len(g)-0.4,"no excess\n(noise alone)",fontsize=9,va="top")
    ax.set_yticks(y); ax.set_yticklabels(list(g["lab"]),fontsize=9.5)
    ax.set_xlabel("excess concentration  =  top-10% churn share (real) / (homogeneous noise)")
    ax.set_title(f"Over-concentration of instability beyond noise — {SOURCE[unit]}",fontsize=12,loc="left",weight="bold")
    ax.set_xlim(0.95,max(1.6,g["ex"].max()*1.05)); ax.legend(loc="lower right",fontsize=9,frameon=False); ax.grid(axis="y",visible=False)
    fig.tight_layout(); fig.savefig(f"{FIGS}/{unit}_fig1_excess.png",bbox_inches="tight")

def fig2(unit,res,C,KS):
    items=[k for k in SHOW.get(unit,[]) if k in C] or list(C.keys())[:4]
    lab=res.groupby("item").agg(label=("label","first"),pts=("pts","first"))
    fig,axes=plt.subplots(1,len(items),figsize=(4*len(items),4.1),sharey=True,squeeze=False)
    axes=axes[0]
    for ax,key in zip(axes,items):
        d=C[key]; x=KS*100
        ax.plot(x,d["disc"],"^:",color=BLUE,lw=2,ms=5,label=f"true {int(d['pi']*100)}% swinger class")
        ax.plot(x,d["null"],"s--",color=GRAY,lw=2,label="homogeneous noise")
        ax.plot(x,d["real"],"o-",color=RED,lw=2.6,ms=5,label=f"{SOURCE[unit]} data",zorder=3)
        ax.axhline(1.0,color=INK,lw=0.6,alpha=0.4)
        t=lab.loc[key]; ax.set_title(f"{t['label']} ({int(t['pts'])}pt)",fontsize=10.5)
        ax.set_xlabel("% most volatile removed"); ax.set_ylim(0.30,1.04)
    axes[0].set_ylabel("over-time correlation\nin the remainder")
    axes[0].legend(loc="lower right",fontsize=8.6,frameon=False)
    fig.suptitle("The elbow test: a real class pins the remainder at r = 1; the data climb smoothly instead",
                 y=1.02,fontsize=12.5,weight="bold")
    fig.tight_layout(); fig.savefig(f"{FIGS}/{unit}_fig2_elbow.png",bbox_inches="tight")

def fig3(unit,res):
    gg=res.groupby("item").agg(lab=("label","first"),pts=("pts","first"),
        rel=("reliability","mean"),stab=("true_stab_13","mean")).reset_index()
    gg=gg[(gg.rel.between(0,1))&(gg.stab.between(0,1.05))]
    if gg.empty: return
    cmap={2:"#b03a2e",3:"#7d6608",5:"#1e6091",7:"#196f3d"}
    fig,ax=plt.subplots(figsize=(7.6,6.6))
    for _,r in gg.iterrows():
        ax.scatter(r.rel,min(r.stab,1.0),s=70,color=cmap.get(int(r.pts),GRAY),zorder=3)
        ax.annotate(r.lab,(r.rel,min(r.stab,1.0)),fontsize=8,xytext=(5,3),textcoords="offset points")
    ax.axhspan(0.8,1.02,color=GREEN,alpha=0.06)
    ax.set_xlabel("reliability  (how cleanly one item measures the latent attitude)")
    ax.set_ylabel("true-score stability, wave 1 -> 3")
    ax.set_title(f"Where the instability lives: vague instruments, stable attitudes — {SOURCE[unit]}",fontsize=12,loc="left",weight="bold")
    ax.set_xlim(0.35,1.0); ax.set_ylim(0.5,1.03)
    pts_present=sorted(set(int(p) for p in gg.pts))
    leg=[Line2D([0],[0],marker="o",color="w",markerfacecolor=cmap.get(k,GRAY),markersize=8,label=f"{k}-point") for k in pts_present]
    ax.legend(handles=leg,title="scale",fontsize=9,loc="lower left",frameon=False)
    fig.tight_layout(); fig.savefig(f"{FIGS}/{unit}_fig3_decomposition.png",bbox_inches="tight")

def build_unit(unit):
    rpath=f"{OUT}/{unit}_results_by_item.csv"
    if not os.path.exists(rpath):
        print(f"[skip] {unit}: run swing.py first ({os.path.basename(rpath)} missing)"); return
    res=pd.read_csv(rpath); C,KS=load_curves(unit); panels=load_unit_panels(unit)
    fig1(unit,res); fig2(unit,res,C,KS); fig3(unit,res); fig_explainer(unit,panels,res)
    print(f"  {unit}: figures rebuilt")

if __name__=="__main__":
    fig0()
    for u in SOURCE: build_unit(u)
    print("all figures rebuilt")
