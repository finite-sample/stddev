"""
01_recode.py — acquire the raw survey files and VERIFY every recode, with crosstabs.

The recode (raw variable -> harmonized item + valid range) is applied silently downstream by
extract_waves; this script makes its correctness checkable and reproducible. It downloads /
extracts the raw files, then for every item and wave writes three committed, aggregate record
files (no respondent microdata):

  tabs/recode_dictionary.csv   the mapping: item -> its per-wave variables + valid range
  tabs/recode_value_dist.csv   the crosstab: per item x wave x raw code -> count, value label,
                               and whether the code is KEPT (in range) or dropped as missing
  tabs/recode_checks.csv       per item x panel: complete-case N, the wave correlations, and a
                               FLAG for reverse-coding (any negative correlation) or thin N

It prints a summary and loudly flags any anomaly. Run first:  python3 scripts/01_recode.py
"""
import os, glob
import numpy as np, pandas as pd
import recode as R
import common as C   # for C.OUT + the re-exported recode API

def read_meta(path):
    import pyreadstat
    df,meta = (pyreadstat.read_por(path) if path.endswith(".por") else pyreadstat.read_dta(path))
    return df, meta.variable_value_labels

def three_wave_panels():
    """[(source, unit, panel_tag, df, value_labels, specs)] for every three-wave analysis
    item — GSS (three panels, stem_1/2/3) and the three ANES units."""
    R.load_gss()                                   # ensure GSS downloaded + extracted
    for u in R.ANES_ZIPS: R.load_anes(u)           # ensure ANES extracted
    out=[]
    gss_specs=[R.spec(s,lab,[f"{s}_{w}" for w in (1,2,3)],lo,hi) for s,(lab,lo,hi) in R.GSS_ITEMS.items()]
    for tag,(zn,sub) in R.GSS_PANELS.items():
        fs=glob.glob(os.path.join(R.DATA,sub,"*.dta"))
        if fs: df,vl=read_meta(fs[0]); out.append(("gss","gss",tag,df,vl,gss_specs))
    for u in ("anes5660","anes7276","anes0809"):
        fs=glob.glob(os.path.join(R.DATA,"anes",u,R.ANES_ZIPS[u][1]))
        if fs:
            df,vl=read_meta(fs[0]); ptag,specs=R.ANES_UNITS[u]
            out.append(("anes",u,ptag,df,vl,specs))
    return out

def value_rows(source,unit,panel,item,wave,var,ser,lo,hi,vl):
    """One row per observed raw code: count, label, and whether it is kept (in [lo,hi])."""
    v=pd.to_numeric(ser,errors="coerce"); labs=vl.get(var,{})
    rows=[]
    for code,cnt in v.value_counts().sort_index().items():
        rows.append(dict(source=source,unit=unit,panel=panel,item=item,wave=wave,var=var,
            code=code, label=labs.get(code, labs.get(int(code),"") if float(code).is_integer() else ""),
            count=int(cnt), kept=bool(lo<=code<=hi)))
    return rows

def main():
    panels=three_wave_panels()

    # ---- dictionary (one row per item; GSS wave vars are stem_1/2/3, ANES the triple) ----
    drows=[]
    for s,(lab,lo,hi) in R.GSS_ITEMS.items():
        drows.append(dict(source="gss",unit="gss",item=s,label=lab,
            wave1_var=f"{s}_1",wave2_var=f"{s}_2",wave3_var=f"{s}_3",lo=lo,hi=hi,pts=hi-lo+1))
    for u in ("anes5660","anes7276","anes0809"):
        for sp in R.ANES_UNITS[u][1]:
            c=sp["cols"]; drows.append(dict(source="anes",unit=u,item=sp["key"],label=sp["label"],
                wave1_var=c[0],wave2_var=c[1],wave3_var=c[2],lo=sp["lo"],hi=sp["hi"],pts=sp["hi"]-sp["lo"]+1))
    for k,m in R.MONTHLY.items():
        vs=[f"{m['stem']}W{w}" for w in m["waves"]]
        drows.append(dict(source="anes",unit="anes0809_monthly",item=k,label=m["label"],
            wave1_var=vs[0],wave2_var="…",wave3_var=vs[-1],lo=m["lo"],hi=m["hi"],pts=m["hi"]-m["lo"]+1))
    pd.DataFrame(drows).to_csv(f"{C.OUT}/recode_dictionary.csv",index=False)

    # ---- value distributions + per-item checks (three-wave items) ----
    vdist=[]; checks=[]
    for source,unit,panel,df,vl,specs in panels:
        for sp in specs:
            cols=sp["cols"]; lo,hi=sp["lo"],sp["hi"]
            if not all(c in df.columns for c in cols):
                checks.append(dict(source=source,unit=unit,panel=panel,item=sp["key"],label=sp["label"],
                    lo=lo,hi=hi,pts=hi-lo+1,N=0,r12=np.nan,r23=np.nan,r13=np.nan,min_r=np.nan,
                    flag="MISSING VARS")); continue
            for w,var in enumerate(cols,1):
                vdist+=value_rows(source,unit,panel,sp["key"],w,var,df[var],lo,hi,vl)
            Y=C.extract_waves(df,cols,lo,hi,min_n=1)
            if Y is None or len(Y)<2:
                checks.append(dict(source=source,unit=unit,panel=panel,item=sp["key"],label=sp["label"],
                    lo=lo,hi=hi,pts=hi-lo+1,N=0 if Y is None else len(Y),r12=np.nan,r23=np.nan,r13=np.nan,
                    min_r=np.nan,flag="NO COMPLETE CASES")); continue
            r12,r23,r13=C.pairwise(Y); mn=min(r12,r23,r13)
            flags=[]
            if mn<0: flags.append("REVERSE-CODED?")
            if len(Y)<100: flags.append("LOW N")
            checks.append(dict(source=source,unit=unit,panel=panel,item=sp["key"],label=sp["label"],
                lo=lo,hi=hi,pts=hi-lo+1,N=len(Y),r12=round(r12,3),r23=round(r23,3),r13=round(r13,3),
                min_r=round(mn,3),flag=";".join(flags)))

    # ---- monthly items: value distributions + min pairwise correlation (reverse-code check) ----
    dfm=R.load_anes("anes0809")
    if dfm is not None:
        _,vlm=read_meta(glob.glob(os.path.join(R.DATA,"anes","anes0809",R.ANES_ZIPS["anes0809"][1]))[0])
        for k,m in R.MONTHLY.items():
            cols=[f"{m['stem']}W{w}" for w in m["waves"]]; lo,hi=m["lo"],m["hi"]
            for w,var in zip(m["waves"],cols):
                vdist+=value_rows("anes","anes0809_monthly",m["label"][:7],k,w,var,dfm[var],lo,hi,vlm)
            M=C.clean(dfm,cols,lo,hi); M.columns=m["waves"]; Mc=M.dropna()
            rr=np.corrcoef(Mc.values,rowvar=False); mn=rr[np.triu_indices(len(cols),1)].min()
            checks.append(dict(source="anes",unit="anes0809_monthly",panel="2008-09",item=k,label=m["label"],
                lo=lo,hi=hi,pts=hi-lo+1,N=len(Mc),r12=np.nan,r23=np.nan,r13=np.nan,min_r=round(float(mn),3),
                flag="REVERSE-CODED?" if mn<0 else ("LOW N" if len(Mc)<100 else "")))

    pd.DataFrame(vdist).to_csv(f"{C.OUT}/recode_value_dist.csv",index=False)
    chk=pd.DataFrame(checks); chk.to_csv(f"{C.OUT}/recode_checks.csv",index=False)

    # ---- report ----
    print("=== recode checks (per item x panel): complete-case N and wave correlations ===")
    print(chk[["source","unit","panel","item","N","r12","r23","r13","min_r","flag"]].to_string(index=False))
    bad=chk[chk["flag"].astype(bool) & (chk["flag"]!="")]
    print(f"\nitems x panels checked: {len(chk)}  |  value-distribution rows: {len(vdist)}")
    if len(bad):
        print(f"!!! {len(bad)} FLAGGED — inspect these recodes:")
        print(bad[["source","unit","panel","item","N","min_r","flag"]].to_string(index=False))
    else:
        print("no anomalies: every wave correlation positive (no reverse-coding), all N adequate.")
    print("\nwrote tabs/recode_dictionary.csv, tabs/recode_value_dist.csv, tabs/recode_checks.csv")

if __name__=="__main__":
    main()
