"""
recode.py — the data layer: how raw survey variables become harmonized analysis items.

This is the single source of truth for every recode decision in the project — which raw
variable maps to which item in each wave, and the valid substantive range that defines the
shared NA policy. Each mapping was verified by EDA (value distributions, kept-vs-dropped codes,
and wave-to-wave correlations to rule out reverse-coding); 01_recode.py re-runs that
verification and writes it out as committed check tables.

Holds: the harmonization dictionary (GSS_ITEMS, ANES_UNITS, MONTHLY), the loaders that fetch
and read the raw files, and the NA policy (extract_waves / clean). common.py re-exports these
so the driver scripts can keep calling them as C.<name>.
"""
import os, glob, urllib.request
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # parent of scripts/
DATA = os.path.join(ROOT, "data")

# ------------------------------------------------------------------- NA policy
def extract_waves(df, cols, lo, hi, min_n=100):
    """Shared NA policy for every source: take the three wave columns, coerce to numeric,
    map anything outside the item's valid substantive range [lo, hi] to NaN (this absorbs
    each survey's own missing/DK/refused/INAP codes — coded differently across GSS and the
    three ANES eras), keep complete cases across all three waves. Returns the N x 3 matrix
    if at least min_n complete cases survive, else None."""
    if not all(c in df.columns for c in cols): return None
    s = df[cols].apply(pd.to_numeric, errors="coerce")
    for c in cols: s.loc[(s[c] < lo) | (s[c] > hi), c] = np.nan
    s = s.dropna()
    return s.values.astype(float) if len(s) >= min_n else None

def clean(df, cols, lo, hi):
    """Same NA policy, returning the (uncomplete-cased) numeric DataFrame — used by the
    multi-wave monthly analyses that keep the columns and drop rows later."""
    s = df[cols].apply(pd.to_numeric, errors="coerce")
    for c in cols: s.loc[(s[c] < lo) | (s[c] > hi), c] = np.nan
    return s

def spec(key, label, cols, lo, hi): return dict(key=key, label=label, cols=cols, lo=lo, hi=hi)

# ================================================================================ GSS source
GSS_BASE = "https://gss.norc.org/content/dam/gss/get-the-data/documents/stata"
GSS_PANELS = {
    "2006-10": ("GSS_2006_Panel_Stata.zip", "gss06"),
    "2008-12": ("GSS_2008_Panel_stata.zip", "gss08"),
    "2010-14": ("GSS_2010_Panel_stata.zip", "gss10"),
}
# item stem -> (label, valid_lo, valid_hi). partyid drops code 7 (other party).
GSS_ITEMS = {
    "polviews":("Liberal-conservative",1,7), "partyid":("Party identification",0,6),
    "eqwlth":("Reduce income gap",1,7),       "helppoor":("Govt help the poor",1,5),
    "helpnot":("Govt do more/less",1,5),      "helpblk":("Govt help Blacks",1,5),
    "natfare":("Spend: welfare",1,3),         "natheal":("Spend: health",1,3),
    "nateduc":("Spend: education",1,3),       "natenvir":("Spend: environment",1,3),
    "natcrime":("Spend: crime",1,3),          "natrace":("Spend: Black aid",1,3),
    "abany":("Abortion, any reason",1,2),     "cappun":("Death penalty",1,2),
    "gunlaw":("Gun permits",1,2),
}
def load_gss():
    out = {}
    for tag,(zipname,sub) in GSS_PANELS.items():
        d = os.path.join(DATA, sub)
        dta = glob.glob(f"{d}/*.dta")
        if not dta:
            os.makedirs(d, exist_ok=True)
            z = os.path.join(DATA, zipname)
            if not os.path.exists(z):
                urllib.request.urlretrieve(f"{GSS_BASE}/{zipname}", z)
            os.system(f"unzip -o '{z}' -d '{d}' >/dev/null 2>&1")   # fixed filenames, no injection surface
            dta = glob.glob(f"{d}/*.dta")
        import pyreadstat
        df,_ = pyreadstat.read_dta(dta[0])
        out[tag] = df
    return out

def gss_unit():
    """GSS: one unit, three panels, the same item map (stem -> three wave columns)."""
    specs = [spec(s, lab, [f"{s}_{w}" for w in (1,2,3)], lo, hi)
             for s,(lab,lo,hi) in GSS_ITEMS.items()]
    return [(tag, df, specs) for tag, df in load_gss().items()]

# =============================================================================== ANES source
# ANES renames the same item every wave, so each item supplies explicit per-wave variable
# triples and a valid range. Triples and ranges were verified by EDA against each file's
# value labels and wave-to-wave correlations (all positive: no reverse-coded waves). Items
# are restricted to the consistently-coded ordinal scales, so the shared [lo, hi] NA policy
# applies unchanged. 1956-60 no-opinion is coded 7 (vs 0 in other waves) and is dropped by
# the 1..5 range; the 2008-09 derived scales code all missingness as negatives.
ANES_ZIPS = {  # unit -> (zip in data/anes/, glob for the data file inside)
    "anes5660": ("anes_panel_1956to1960dta.zip", "*.dta"),
    "anes7276": ("anes_mergedfile_1972to1976_dta.zip", "*.dta"),
    "anes0809": ("anes2008_2009panelpor.zip", "*.por"),
}
ANES_UNITS = {
    "anes5660": ("1956-60", [
        spec("guar_employ",  "Govt guarantee employment",         ["V560032","V580321","V600620"], 1, 5),
        spec("isolationism", "Isolationism best for US",          ["V560035","V580323","V600622"], 1, 5),
        spec("aid_education","Federal aid to education",          ["V560053","V580325","V600624"], 1, 5),
        spec("foreign_aid",  "Foreign economic aid",              ["V560041","V580327","V600626"], 1, 5),
        spec("govt_housing", "Govt role in housing/utilities",    ["V560059","V580319","V600618"], 1, 5),
        spec("fepc_jobs",    "Fair employment for Black Americans",["V560044","V580329","V600628"],1, 5),
        spec("school_integ", "Federal school integration",        ["V560074","V580333","V600636"], 1, 5),
        spec("mil_communism","Military action vs communism",      ["V560056","V580331","V600630"], 1, 5),
        spec("partyid",      "Party identification",              ["V560088","V580360","V600657"], 0, 6),
    ]),
    "anes7276": ("1972-76", [
        spec("partyid",   "Party identification",  ["V720140","V742204","V763174"], 0, 6),
        spec("guar_jobs", "Govt guarantee jobs",   ["V720172","V742265","V763241"], 1, 7),
    ]),
    "anes0809": ("2008-09", [
        spec("partyid", "Party identification",  ["DER08W1","DER08W10","DER08W19"], 0, 6),
        spec("libcon",  "Liberal-conservative",  ["DER09W1","DER09W6","DER09W11"],  1, 7),
    ]),
}
# The full ~monthly 2008-09 sequences (many waves) used by the trajectory and person-level
# analyses; the three-wave anes0809 entry in ANES_UNITS is a spaced subset of these.
MONTHLY = {
    "libcon":  dict(label="Liberal-conservative", stem="DER09", waves=[1,2,6,10,11],
                    lo=1, hi=7, mid=4, low="liberal",  high="conservative"),
    "partyid": dict(label="Party identification", stem="DER08", waves=[1,9,10,11,17,19],
                    lo=0, hi=6, mid=3, low="Democrat", high="Republican"),
}
def load_anes(unit):
    """Read one ANES panel from data/anes/, extracting its zip on first run. Returns the
    DataFrame, or None if the zip is absent (the unit is then skipped, not fatal)."""
    zipname, pat = ANES_ZIPS[unit]
    z = os.path.join(DATA, "anes", zipname)
    if not os.path.exists(z): return None
    d = os.path.join(DATA, "anes", unit)
    files = glob.glob(os.path.join(d, pat))
    if not files:
        os.makedirs(d, exist_ok=True)
        os.system(f"unzip -o '{z}' -d '{d}' >/dev/null 2>&1")   # fixed filenames, no injection surface
        files = glob.glob(os.path.join(d, pat))
    if not files: return None
    import pyreadstat
    read = pyreadstat.read_por if pat.endswith("por") else pyreadstat.read_dta
    df,_ = read(files[0])
    return df

def anes_units():
    """Each ANES panel is its own unit (one panel each)."""
    out = []
    for unit,(ptag,specs) in ANES_UNITS.items():
        df = load_anes(unit)
        if df is None:
            print(f"[skip] {unit}: drop {ANES_ZIPS[unit][0]} in data/anes/ to include it")
            continue
        out.append((unit, [(ptag, df, specs)]))
    return out

def unit_panels(unit):
    """[(panel_tag, df, specs)] for one unit — GSS (3 panels) or an ANES unit (1 panel);
    empty if the ANES file is absent."""
    if unit == "gss": return gss_unit()
    ptag, specs = ANES_UNITS[unit]; df = load_anes(unit)
    return [(ptag, df, specs)] if df is not None else []
