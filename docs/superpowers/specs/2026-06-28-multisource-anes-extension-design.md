# Design: Multi-source extension (GSS + ANES) with clean record files

Date: 2026-06-28

## Context

`stddev` reanalyzes attitude (in)stability in panel survey data with three model-free
diagnostics — benchmarked concentration, trim-and-recompute curves, and the elbow test —
plus the Wiley–Wiley three-wave decomposition. Today the pipeline is **GSS-only** and was
written for a `/home/claude` sandbox.

Two things are changing:

1. **Reproducibility (in progress).** Paths were made repo-relative, data routed under
   `data/`, `requirements.txt` and `.gitignore` added, README links/structure corrected.
   The GSS pipeline now runs end-to-end from a clean checkout and reproduces the committed
   numbers (verified: `polviews` excess10 = 1.460, `partyid` = 1.479).
2. **This design.** Extend the same diagnostics to **ANES panel data**, generalize the
   engine so any panel source plugs in, enforce **consistent NA handling** across sources,
   produce **clean per-panel record files** with consistent naming, and **stop writing
   intermediate files** (drop the `curves.npy` pickle).

The ANES files are already on disk under `data/anes/` (git-ignored; not redistributed):

| File | Panel | Format | Notes |
|---|---|---|---|
| `anes_panel_1956to1960dta.zip` | 1956–58–60 (Converse's original) | `.dta` | per-year var names (`V56xxxx`/`V58xxxx`/`V60xxxx`) |
| `anes_mergedfile_1972to1976_dta.zip` | 1972–74–76 | `.dta` | 7-point scales (`V72xxxx`/`V74xxxx`/`V76xxxx`) |
| `anes2008_2009panelpor.zip` | 2008–09 online (~21 waves) | `.por` | ships DERIVED harmonized scales `DER08*`=party id, `DER09*`=lib-con |

Key structural fact: unlike GSS (`polviews_1/_2/_3`), **ANES renames the same item every
wave**, so harmonization needs explicit per-wave variable triples, not a stem+suffix rule.

## Goals / non-goals

**Goals**
- Same three diagnostics + Wiley decomposition run on ANES panels, unchanged in substance.
- One shared NA/cleaning policy applied identically to every source.
- Per-panel clean record CSVs (`<unit>_results_by_item.csv`, `<unit>_curves_by_item.csv`).
- No intermediate/binary artifacts (`curves.npy` removed; pickle eliminated).
- GSS numbers stay byte-for-byte identical (regression guard).

**Non-goals**
- Cross-source statistical merging — each item is analyzed within its own panel; sources are
  not pooled into one model. (Items differ across surveys; comparison is visual/tabular.)
- Auto-downloading ANES (gated behind registration; files are dropped in manually).
- The 1992–94–96 ANES panel (file not provided).

## Architecture

### Units and naming

A **unit** is one record-file group, named with a consistent `<unit>_` prefix:

| Unit | Panels in it | Data location |
|---|---|---|
| `gss` | 2006-10, 2008-12, 2010-14 (one file, `panel` column) | `data/gss06|08|10/` (auto-downloaded) |
| `anes5660` | 1956-58-60 | `data/anes/anes_panel_1956to1960dta_x/` |
| `anes7276` | 1972-74-76 | `data/anes/anes_mergedfile_1972to1976_dta_x/` |
| `anes0809` | 2008-09 (3 selected waves) | `data/anes/anes2008_2009panelpor_x/` |

GSS keeps its three panels in one file (matching today); ANES is split per panel per the
chosen granularity. Every unit emits the same two record files and its own figure set.

### Engine (`swing.py` refactor)

The diagnostics are already source-agnostic (they take an N×3 float matrix). The refactor is
confined to data acquisition + harmonization:

- **`extract_waves(df, wave_vars, lo, hi)`** — the single shared cleaning function (the NA
  policy). Selects the three wave columns, `pd.to_numeric(errors="coerce")`, sets anything
  `< lo` or `> hi` to `NaN` (this absorbs every source's own missing/DK/refused/INAP codes),
  drops rows without complete data across all three waves, returns the N×3 float matrix if
  `N >= 100` else `None`. This generalizes today's `panel_matrix`; GSS and ANES both call it.
- **Source registry** — a small data structure mapping each unit to: a list of panels, each
  with a `load()` (download+unzip for GSS; read local `.dta`/`.por` for ANES via
  `pyreadstat.read_dta`/`read_por`) and an **item map**: `canonical_item -> (label, [w1var,
  w2var, w3var], lo, hi)`. For GSS the triple is generated from the stem (`f"{stem}_{w}"`);
  for ANES it is explicit.
- `analyze()` loops units → panels → items, calling `extract_waves` then the existing
  `pairwise/meanr/wiley/partial_13_2/concentration/copula_null/...` unchanged.

### Item harmonization (the bulk of the work)

Per-wave variable triples and valid ranges are **verified item-by-item against each file's
actual value labels** during implementation. Candidate maps from initial inspection:

- **`anes5660`** (agree/disagree & for/against classics; party id): party identification,
  aid to education (`V560054`→…→`V600624`), government guarantee jobs/standard-of-living,
  foreign-aid, plus other items present in all three waves. Codes typically `1..5` agree
  scales or for/against; missing `0/8/9` fall outside `lo..hi` automatically.
- **`anes7276`** (7-point issue scales + party id): liberal-conservative (`V720652`→…),
  guaranteed jobs, aid to minorities, rights of accused, busing, marijuana, women's equal
  role; party id. Valid `1..7` (party id `0..6`); `0/8/9` dropped by range.
- **`anes0809`**: use the DERIVED scales — `DER09*` (lib-con) and `DER08*` (party id), and
  any other `DER*` items present in ≥3 waves. Pick **3 waves** that maximize respondent
  overlap and are spaced across the panel (e.g. lib-con present at W1/W2/W6; party id at
  W1/W9/W10). Exact wave choice fixed during implementation from the flag/derived coverage.

When fewer than three clean waves exist for an item, it is skipped (logged), consistent with
GSS behavior.

### Output: record files (no intermediates)

Two tidy CSVs per unit, uniform schema, all under `tabs/`:

- **`tabs/<unit>_results_by_item.csv`** — one row per panel × item. Columns:
  `source, panel, item, label, pts, N, r12, r23, r13, base, partial_13_2, reliability,
  true_stab_13, pct_flat, pct_bigswing, conc10, null10, excess10, conc20, null20, excess20`.
  (Today's schema + leading `source` column.)
- **`tabs/<unit>_curves_by_item.csv`** — the trim/elbow curves in long form. Columns:
  `source, item, k, real, null, disc, pi, base`. One row per (item, k). **Replaces
  `curves.npy`** — human-readable, diff-able, no pickle.

`gss_results_by_item.csv` replaces the current `results_by_panel_item.csv` (rename for
consistency). The `.npy` write/read and its `.gitignore` line are removed.

### Figures (`figures.py`)

`figures.py` reads the per-unit CSVs (never the raw `.dta`, except the schematic anchor) and
writes a per-unit figure set with consistent names:
`figs/<unit>_fig1_excess.png`, `figs/<unit>_fig2_elbow.png`,
`figs/<unit>_fig3_decomposition.png`, `figs/<unit>_fig_explainer.png`. The data-free
schematic `figs/fig0_threepublics.png` stays a single canonical image. fig2's displayed item
subset and fig_explainer's anchor item become per-unit (chosen from each unit's items, e.g.
GSS `polviews`; ANES the lib-con scale where present). `fig_explainer` reads its anchor item
via the unit's own loader rather than a hardcoded path.

## Data flow

```
data/ (gss auto-downloaded; anes dropped in)
   │  per-unit loaders + item maps
   ▼
extract_waves  ── shared NA policy ──►  N×3 matrices
   ▼
diagnostics (unchanged)  ──►  tabs/<unit>_results_by_item.csv
trim/elbow curves        ──►  tabs/<unit>_curves_by_item.csv
   ▼
figures.py  ──►  figs/<unit>_fig*.png   (+ figs/fig0_threepublics.png)
```

## Error handling

- Missing ANES files: the ANES units are **skipped with a logged message** (not a crash), so
  GSS-only runs still work. README documents the manual drop-in.
- Item with <3 usable waves or N<100: skipped and logged (existing behavior).
- `.por` read via `pyreadstat.read_por`; `.dta` via `read_dta`. Loader globs the extracted
  directory so exact filenames inside the zips don't need hardcoding.

## Testing / verification

1. **GSS regression** — `gss_results_by_item.csv` must match the previously reproduced GSS
   numbers exactly (seeds fixed): spot-check `polviews` excess10 = 1.460, `partyid` = 1.479.
2. **No intermediates** — confirm no `*.npy` is written and `figures.py` imports no pickle.
3. **ANES sanity** — each ANES unit produces non-empty record files; correlations in plausible
   ranges, N reasonable per panel, `pct_flat`/`pct_bigswing` in [0,1]. Lib-con and party id
   present in all three ANES panels as a cross-check on harmonization.
4. **End-to-end** — `python3 swing.py && python3 figures.py` from a clean state writes all
   `tabs/<unit>_*.csv` and `figs/<unit>_fig*.png`; `git status` shows `data/` ignored,
   record CSVs + PNGs tracked.
5. **Compile/static** — `python3 -m py_compile swing.py figures.py`; no `/home/claude` paths.

## Files touched

- `swing.py` — source registry, `extract_waves`, ANES loaders + item maps, per-unit record
  CSV writers; remove `curves.npy`.
- `figures.py` — read per-unit CSVs, per-unit figure sets, anchor via loader; remove `.npy`.
- `.gitignore` — drop the `tabs/curves.npy` line (no longer produced).
- `README.md` — document the two sources, ANES manual drop-in, record-file schema, updated
  structure/reproduce.
- `tabs/` — `results_by_panel_item.csv` → `gss_results_by_item.csv` (+ new ANES CSVs).
