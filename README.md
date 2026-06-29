# Standard Deviants

Ask an American the same policy question two years apart and the answers correlate around
0.4 to 0.5 — low enough that we have been arguing about what it means since Converse (1964).
Converse's reading was bracing: most people hold no real attitude on most issues, and their
answers are close to coin flips. Achen (1975) offered the gentler one — people do have
attitudes, reasonably stable ones, and the noise lives in our blunt instruments rather than
in the citizen. A third, perennial temptation is to blame a small class of swingers, a
volatile few who drag everyone's correlation down.

The difficulty is that a correlation is an average, and an average discards the one thing
these stories disagree about: how stability is distributed across people. The same 0.5 is
equally consistent with a uniform public, with two tribes, and with a stable majority plus a
noisy tail. To choose among them you have to look at the spread of stability rather than its
mean — and, less obviously, you have to measure each person's noisiness well enough to tell a
genuinely volatile respondent from one who merely had an off day. That second requirement is
where most of the confusion in this literature has come from.

This repository reanalyzes attitude instability across four panels and sixty years: the ANES
panels of 1956-60, 1972-76, and 2008-09, and the GSS panels of 2006-14. The bottom line is a
synthesis, not a win for one camp. Achen is right about most people. But not about everyone:
there really are two kinds of respondent — a stable, attentive majority and a genuinely noisy
minority — and once you measure carefully you can tell them apart.

## The argument

Begin with the aggregate, which is steady and a little deflating. Split each person's
three-wave path into a lasting part — where they ended up relative to where they began — and a
reversible part, the excursion out and back that nets to nothing. About 72% of all the
movement is the reversible kind, and that share barely moves across items, surveys, or
decades; it runs 67 to 73% everywhere from Eisenhower to Obama. Most of what looks like the
public changing its mind is the public giving a slightly different answer to a settled view.
The old reliability-and-stability decomposition says the same thing from another angle:
reliability around 0.6 resting on true-score stability around 0.84. Vague instruments, stable
attitudes. So far, Achen.

But "most movement is noise" is not the same as "the noise is spread evenly," and here the
average misleads. The 2008-09 ANES panel reinterviewed the same people about once a month,
which helps twice over: a month is too short for genuine conversion, so the movement is almost
pure noise; and many waves let you estimate each person's noisiness reliably instead of
guessing it from a single reading. Rank people by how much they bounce in one set of months,
then look at how stable they are in a different, held-out set, and the public separates into
two groups. The calmest three-quarters are rock stable — on the seven-point ideology scale
they give the identical answer 76% of the time and drift about a third of a point. The
noisiest quarter is another creature:

| over ~one month, on the 1-7 ideology scale | gives same answer | typical move | moves ≥2 pts | crosses the midpoint |
|---|--:|--:|--:|--:|
| calmest quarter (over-time r ≈ 0.94)  | 76% | 0.3 pts | 7%  | 1%  |
| noisiest quarter (over-time r ≈ 0.52) | 39% | 1.0 pt  | 29% | 11% |

A correlation of 0.94 is a person who calls herself slightly liberal and, a month later,
slightly liberal again. A correlation of 0.52 is a person who moves a full point on average
and, about one time in nine, crosses from one side of the liberal-conservative divide to the
other inside of a month — not a change of mind so much as the absence of one. These are not
the same citizen with more or less error; they are two kinds of citizen.

Fitting a two-class mixture to the same panel — estimating the split rather than cutting at a
quartile by hand — puts the noisy class at about 28% of respondents on ideology and 18% on
party identification, with the stable class correlating around 0.90 over time and the noisy
class around 0.5 (ideology) to 0.7 (party id). The proportions are estimated, not imposed, and
they land essentially where the quartile cut did.

The trim curves corroborate it across all four surveys. Remove the most volatile respondents a
slice at a time and recompute the correlation: the curve climbs faster than a uniform public
would, toward the shape a genuine two-class mixture produces — it sits about twice as close to
the two-class curve as to the uniform one. It does not quite snap to a perfect 1.0 the way
Converse's purest model predicts, because the noisy class is not literally random; it sits
near 0.5. A soft mixture, then, not a black-and-white one.

Who are the noisy? About who you would guess. Volatility falls steadily with education and
political information — the least-educated quarter is a quarter to half a standard deviation
noisier than the most-educated, and the gap survives the obvious controls. These are
Converse's issue publics and Zaller's inattentive respondents: a recognizable kind of person,
not a random draw.

Two cautions, and a methodological moral that is half the point of the exercise. First,
"kind" should not be read as "tribe": the two groups shade into each other, this is a steep
gradient rather than a wall, and how steep depends on the item — the pattern is real for
ideology but largely a measurement artifact for party identification, where moderates simply
have more room to wobble. Second, and more consequential, the structure is nearly invisible to
blunt tools, and the literature has paid for it. Concentration ratios barely register it,
because squared change is mechanically lumpy and a fair benchmark eats most of the apparent
excess. Label someone "noisy" from a single wave and you are mostly labeling luck, so removing
those people changes nothing. The familiar move of dropping the volatile and recomputing looks
impressive — it lifts the correlation by about 0.10 — but that is an artifact of selecting
people on the very quantity you then re-measure; done honestly, on independent waves, the gain
nearly vanishes. Three biennial waves cannot classify a person at all, which is why the
two-kinds result is legible only in the monthly panel and only against the right benchmark.
Failure to detect is not absence — a lesson this corner of public-opinion research keeps
relearning.

The figures and per-source numbers live in `figs/` and `tabs/`; the cleanest single pictures
are `figs/people_groups.png` (the two groups) and `figs/consolidated.png` (the sixty-year
pattern).

## Data

Two public sources, both public and free; neither is redistributed here.

### GSS — auto-downloaded

The **General Social Survey rolling three-wave panels**, produced by **NORC at the
University of Chicago**. Landing page: <https://gss.norc.org/us/en/gss/get-the-data/stata.html>.
`swing.py` downloads the three zips automatically on first run:

| Panel    | Waves            | Stata file (inside the zip)        | Respondents |
|----------|------------------|------------------------------------|-------------|
| 2006-10  | 2006, 2008, 2010 | `GSS_panel06w123_R6a - Stata.dta`  | ~2,000      |
| 2008-12  | 2008, 2010, 2012 | `GSS_panel08w123_R6 - stata.dta`   | ~2,023      |
| 2010-14  | 2010, 2012, 2014 | `GSS_panel2010w123_R6 - stata.dta` | ~2,044      |

```
https://gss.norc.org/content/dam/gss/get-the-data/documents/stata/GSS_2006_Panel_Stata.zip
https://gss.norc.org/content/dam/gss/get-the-data/documents/stata/GSS_2008_Panel_stata.zip
https://gss.norc.org/content/dam/gss/get-the-data/documents/stata/GSS_2010_Panel_stata.zip
```

Fifteen items present across all three panels and all three waves: `polviews`, `partyid`,
`eqwlth`, `helppoor`, `helpnot`, `helpblk`, `natfare`, `natheal`, `nateduc`, `natenvir`,
`natcrime`, `natrace`, `abany`, `cappun`, `gunlaw`.

### ANES — dropped in by hand

The **American National Election Studies** panels, from <https://electionstudies.org>. ANES
requires a free registration and per-download data agreement, so there is no scriptable URL.
Download the three zips and place them in `data/anes/` (git-ignored); `swing.py` then
extracts and reads them locally:

| File in `data/anes/`                 | Panel    | Waves            | Items analyzed |
|--------------------------------------|----------|------------------|----------------|
| `anes_panel_1956to1960dta.zip`       | 1956-60  | 1956, 1958, 1960 | 8 Converse policy items + party id |
| `anes_mergedfile_1972to1976_dta.zip` | 1972-76  | 1972, 1974, 1976 | party id, govt-guarantee-jobs (7pt) |
| `anes2008_2009panelpor.zip`          | 2008-09  | ~21 monthly      | liberal-conservative, party id (7pt) |

Because ANES renames the same item every wave, each item carries an explicit per-wave
variable triple and valid range (see `swing.py`, `ANES_UNITS`). These were verified by EDA
against each file's value labels and wave-to-wave correlations — all positive, so no wave is
reverse-coded — and items are restricted to consistently-coded ordinal scales so the shared
NA policy applies unchanged. The 2008-09 panel ships pre-harmonized derived 7-point scales
(`DER08` party id, `DER09` ideology); the three-wave diagnostics use three spaced waves of
each, and `trajectories.py` uses the full monthly sequence.

**NA handling is identical across all sources** (`extract_waves` in `swing.py`): take the
three wave columns, coerce to numeric, map anything outside the item's valid substantive
range to `NaN` (this absorbs each survey's own missing/DK/refused/INAP codes, which differ
across the GSS and the three ANES eras), keep complete cases across all three waves.

## Reproduce

Python 3.9 or later.

```
pip install -r requirements.txt
python3 swing.py         # GSS auto-downloads; writes tabs/<unit>_results_by_item.csv + _curves_by_item.csv
python3 figures.py       # per-unit figure sets into figs/  (+ the fig0 schematic)
python3 trajectories.py  # ANES 2008-09 monthly: movement/side-changing record files + figures
python3 consolidate.py   # pools everything into tabs/consolidated_summary.csv + figs/consolidated.png
python3 people.py        # person level: is "noisy" a real type, who is it, does removing them help
```

`swing.py` prints a per-unit summary table to stdout. Random seeds are fixed, so the
simulation-based numbers reproduce exactly (the GSS numbers are byte-for-byte stable). ANES
units are skipped with a message if their zips are not in `data/anes/`, so a GSS-only run
still works.

## Repository structure

```
.
├── README.md                       this file
├── swing.py                        multi-source engine: the three diagnostics, all units
├── figures.py                      per-unit figure sets from swing.py's record files
├── trajectories.py                 ANES 2008-09 monthly trajectories and volatility
├── consolidate.py                  one consolidated table + the headline figure + thesis
├── people.py                       person-level: noisy-type test, removal benefit, who is noisy
├── requirements.txt                Python dependencies
├── .gitignore                      ignores raw data (data/)
├── docs/superpowers/specs/         design spec for the multi-source extension
├── tabs/
│   ├── <unit>_results_by_item.csv  one row per panel x item, all statistics (gss, anes5660, anes7276, anes0809)
│   ├── <unit>_curves_by_item.csv   trim/elbow curves, tidy long form
│   ├── anes0809_volatility.csv     monthly panel: how much people move, % changing sides
│   ├── anes0809_stepflips.csv      monthly panel: one-step (≈monthly) jumps and side-flips
│   ├── consolidated_summary.csv    per-source + pooled headline numbers
│   ├── people_oos_noise.csv        monthly: real vs null noisiness persistence + honest removal benefit
│   ├── people_groups.csv           monthly: held-out over-time correlation by noisiness quartile
│   ├── people_mixture.csv          monthly: fitted 2-class mixture — fraction noisy + per-class reliability
│   ├── people_noise_concentration.csv  top-decile share of stochastic vs systematic churn, real vs null
│   ├── people_removal.csv          removing the noisy 10%: honest (wave-2 bounce) vs standard trim
│   └── people_covariates.csv       noisiness by education/interest/age, raw and net of scale position
└── figs/
    ├── fig0_threepublics.png       schematic: one correlation, three populations
    ├── <unit>_fig1_excess.png      excess concentration, per source
    ├── <unit>_fig2_elbow.png       the elbow test, per source
    ├── <unit>_fig3_decomposition.png  reliability vs true-score stability, per source
    ├── <unit>_fig_explainer.png    how the excess-concentration ratio is built, per source
    ├── anes0809_trajectories.png   individual monthly paths, side-changers highlighted
    ├── anes0809_volatility.png     the headline movement numbers as bars
    ├── people_groups.png           the two kinds of people: held-out stability by noisiness quartile
    ├── people_mixture.png          the fitted 2-class mixture over the noisiness distribution
    ├── people_oos_noise.png        is "noisy" a real type (vs the null), and the honest removal benefit
    ├── people_covariates.png       who is noisy: volatility by education / interest / info
    └── consolidated.png            the sixty-year aggregate: reversible noise, modest concentration
```

The data directories under `data/` (`gss06/`, `gss08/`, `gss10/`, `anes/`) are created and
populated by the scripts and git-ignored — the survey files are not redistributed.

## Methods

None of these requires fitting a latent-variable model.

1. **Concentration, benchmarked.** Each respondent's "churn" is the summed squared change in
   their answer across waves. We measure the share of total churn from the most volatile
   tenth, then divide by the same share under a homogeneous-noise null. The null is a
   Gaussian copula: it preserves each wave's exact marginal distribution and the observed
   over-time correlation, but draws every respondent from one common joint distribution. The
   excess ratio (real / null) is the over-concentration beyond what the scale's shape and a
   single shared correlation force mechanically.

2. **Trim-and-recompute.** Remove the top-k% most volatile respondents and recompute the
   over-time correlation, overlaying the identical procedure run on the null. The gap between
   the two is the only non-mechanical part; the rest is regression to the mean from
   conditioning on a noisy change score. `consolidate.py` reports this as a genuine-recovery
   diff-in-difference.

3. **The elbow test.** Compare the trim curve to a calibrated Converse black-and-white
   process (a fraction responding at random, the rest perfectly stable) and to the
   homogeneous null. The real curve sits between them but closer to the two-class model; it
   would pin at r = 1 only if the noisy class were perfectly random, and it does not, because
   the noisy class sits near r = 0.5. The test rejects the perfect-random caricature, not a
   soft two-type structure — a curve that fails to snap to a sharp elbow is not evidence
   against types.

4. **Systematic vs stochastic decomposition.** `churn = D²/2 + 2B²`, where `D = x3 - x1` is
   systematic drift and `B = x2 - (x1+x3)/2` is reversible bounce. The stochastic share says
   how much movement is mean-reverting noise rather than genuine change.

5. **Monthly trajectories** (`trajectories.py`). In the ~monthly 2008-09 panel, where
   genuine evolution over a single step is implausible, we measure how many people move and
   by how much, how many cross to the other side of the scale, and how many do so within a
   single ~monthly step — separating one-step jumps from whole-panel drift.

6. **Person-level: is "noisy" a real kind of person?** (`people.py`)
   - *Out-of-sample persistence.* Split the monthly panel's waves into disjoint halves; does
     half-A noisiness predict half-B noisiness? Benchmarked against the homogeneous null,
     because a bounded scale induces persistence on its own (mid-scale people have room to
     wobble every wave). Real-above-null is the genuine noisy-type signal.
   - *Honest removal.* Remove the noisy 10% picked by a signal that cannot touch the outcome
     correlation (the wave-2 bounce), and compare to the standard trim that selects on the
     outcome itself. The gap is the regression-to-the-mean artifact.
   - *Who is noisy.* Per-person noisiness against baseline education / political interest /
     information / age — and whether the gradient survives controlling for scale position.
   - *Two-class mixture.* A two-component mixture (EM) fit to per-person noisiness estimates
     the fraction in each class and each class's reliability endogenously, instead of cutting
     at a quartile. Validated by the held-out over-time correlation within each fitted class.

Supporting statistics: the partial correlation r13.2 (a stable-trait signature) and the
Wiley-Wiley three-wave quasi-simplex decomposition into reliability and true-score
stability (Heise 1969).

## Record-file columns

`<unit>_results_by_item.csv`: `source`, `panel`, `item`, `label`, `pts` (scale points),
`N` (complete cases); `r12`, `r23`, `r13`, `base` (mean pairwise correlation); `partial_13_2`;
`reliability`, `true_stab_13` (Wiley-Wiley); `pct_flat` (identical all three waves),
`pct_bigswing` (range ≥ half the scale); `conc10`/`conc20`, `null10`/`null20`,
`excess10`/`excess20` (top-decile/quintile churn share, real / null / ratio).

`<unit>_curves_by_item.csv`: `source`, `item`, `k` (trim fraction), `real`, `null`, `disc`
(trim curves for the data, the homogeneous null, and the calibrated discrete class), `pi`
(calibrated swinger fraction), `base` (untrimmed correlation).

`anes0809_volatility.csv` / `anes0809_stepflips.csv`: per item, the share who never move /
move ≥2 points / change sides; and per consecutive wave pair, the one-step jump and
side-flip rates.

`consolidated_summary.csv`: per source and pooled — concentration, stochastic share, genuine
recovery, reliability, true-score stability, and the volatility-trait reliability.

## Caveats

Three-wave identification is fragile (Ansolabehere, Rodden, and Snyder 2008), and the
reliability estimates are unstable for the binary items. Ordinal scales are treated as
interval, though raw, rank, and normal-score correlations agree to within about 0.01 here.
The GSS panels run off the presidential cycle, which dampens genuine attitude change; the
2008-09 ANES panel is an online panel with more response noise, which inflates its raw
concentration. The two-type structure is soft, not sharp: the elbow test rejects only a
perfect stable-or-random split (the noisy class sits near r = 0.5, not 0), and the groups
shade into each other on a continuum. The ANES item sets differ by survey (the 1958 wave
limits the 1956-60 battery to eight items, and the content-reduced 1974 study limits 1972-76
to two), so cross-source comparisons are of the *pattern*, not matched items.

Three benchmarking caveats worth stating plainly. First, the copula null fixes the *level* of
change (it matches the observed marginals and correlation) and only tests its *shape* — so
it answers "is the change more concentrated than chance?", not "is there more change than
attentive respondents would produce?". Its one free knob, the cross-wave correlation, barely
moves the result (the mechanical top-decile share is ~0.38 whether the correlation is 0.3 or
0.8 — it is driven by the discrete scale's marginal shape). Second, individual "noisiness"
is partly mechanical: on a bounded scale, mid-scale respondents have room to move on every
wave while the extremes are pinned, so noisiness persists and correlates with being moderate
even with no genuine volatility type. Every person-level claim here is therefore benchmarked
against that null or shown to survive a scale-position control. Third, the person-level result
rests on the one many-wave panel we have: three biennial waves cannot reliably classify an
individual's noisiness, so the GSS and yearly ANES panels under-detect the structure and the
two-kinds conclusion leans on the 2008-09 monthly panel, corroborated by the aggregate
sixty-year pattern.

## Related work in this account's repos

Several sibling projects share the measurement-error-in-survey-responses lens and are worth
reading alongside this one: `unclear_gap` (vague response options inflate apparent change in
ANES retrospection items), `partisan_gap` (item-level ANES analysis of respondent
heterogeneity), and `swaps` (diagnosing proxy/measurement error with a validation-swap
decomposition).

## References

Achen, C. H. (1975). Mass political attitudes and the survey response. *APSR* 69(4).
Ansolabehere, S., Rodden, J., and Snyder, J. M. (2008). The strength of issues. *APSR* 102(2).
Brody, R. A. (1986). Things are rarely black and white: admitting gray into the Converse model. *AJS* 92(3).
Converse, P. E. (1964). The nature of belief systems in mass publics.
Erikson, R. S. (1978, 1979). Analyses of panel data and measurement error.
Feldman, S. (1989). Measuring issue preferences. *Political Analysis*.
Heise, D. R. (1969). Separating reliability and stability in test-retest correlation. *ASR* 34(1).
Hill, J. L., and Kriesi, H. (2001). An extension and test of Converse's black-and-white model. *APSR* 95(2).
Kiley, K., and Vaisey, S. (2020). Measuring stability and change in personal culture using panel data. *ASR* 85(3).
Zaller, J. (1992). *The Nature and Origins of Mass Opinion.*
Zaller, J., and Feldman, S. (1992). A simple theory of the survey response. *AJPS* 36(3).

## License

Code is released under the MIT License. The GSS and ANES data are not included and are
governed by NORC's and ANES's terms; please cite the original studies when using them.
