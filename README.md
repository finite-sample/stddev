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
synthesis, not a win for one camp. On ideology the noisiest quarter gives less stable answers,
but even their answers are positively correlated across waves. The twist that
keeps it from being a global "two tribes" story: that noisy minority is largely *different
people from issue to issue* — Converse's issue publics — not a fixed class of swingers.

The heterogeneity itself is shared ground — Freeder, Lenz, and Turney (2019), Kalmoe (2020),
and Lauderdale, Hanretty, and Vivyan (2018) all find that stability tracks political knowledge.
But its *interpretation* is contested, and here we part company. Freeder–Lenz–Turney read the
instability as **genuine** — real opinion change concentrated among those who don't know "what
goes with what," "not primarily measurement error." Even the noisiest quarter has a held-out
correlation around 0.5 on ideology. We lean toward Achen on interpretation, but these
comparisons alone cannot separate genuine changes of mind from measurement error.

What we add is the **held-out comparison**. Where
Freeder–Lenz–Turney lean on a knowledge covariate measured on two waves, and Hill and Kriesi
(2001) on a parametric mixture over four, we classify people by volatility estimated on one set
of monthly waves and validated on disjoint ones — no covariate, no functional form, the design
does the work — and we show *why the older designs could not see the structure*: in our simulation, three
waves recover a person's noise at only r = 0.554, and concentration ratios and single-wave trims
miss it. Two further observations appear new: the reversible-vs-lasting split holds near 70%
across sixty years, and the noisy minority sits at r ≈ 0.5 rather than Converse's zero. And the
structure is *issue-specific*: a person's noisiness on one issue barely predicts it on an
unrelated one (cross-item r = 0.028, 0.065 disattenuated, 95% CI 0.022–0.115), Converse's issue
publics at the person level, not one global noisy type.

## The question and the models

The question is narrow and old: for a single issue, is a person's opinion stable over the study
window? The instrument is over-time stability — the correlation between the same person's answers
at different waves. Write person *i*'s answer at wave *t* as a latent attitude plus a deviation,
**Yᵢₜ = θᵢₜ + εᵢₜ**. Every account of the low correlation is a claim about two things: how θ moves
over time, and how the size of ε varies across people.

- **M0 — a stable attitude read through a blunt instrument (Achen).** θᵢₜ = θᵢ, fixed; ε iid with
  a common variance. Every over-time correlation equals the reliability ρ < 1 and is *flat in the
  gap* between waves. Instability is entirely measurement; no one changes their mind.
- **M1 — genuine change (updating, drift).** θᵢₜ wanders — a random walk — so the correlation
  *decays with the gap* (r₁₃ < r₁₂). The three-wave quasi-simplex (Wiley–Wiley, Heise) separates
  reliability ρ from true-score stability *s*; M0 is the case *s* = 1.
- **M2 — nonattitudes, black-and-white (Converse; Hill–Kriesi).** A fraction *p* hold a perfectly
  stable attitude; the rest (1−p) have none and answer at random. The population correlation is
  about *p*, and the nonattitude class sits at r = 0.
- **M3 — graded inattention (Erikson, Feldman; Freeder–Lenz–Turney and Kalmoe document the
  heterogeneity too, though they read it as genuine instability).** θᵢₜ = θᵢ as in M0, but the
  noise is *person-specific*: Var(εᵢₜ) = vᵢ, drawn from a distribution G across people. M0 is G a
  single spike; M2 is G a two-point mass at {perfect, none}. The open object is the *shape of G*.
- **M3′ — noise is person-*by*-issue (this repo).** M3 still treats "noisy" as a kind of person.
  The data say that's too person-centric: the honest object is Var(εᵢⱼₜ) = vᵢⱼ, with
  log vᵢⱼ = person + item + person×item (a generalizability-theory decomposition, Cronbach et al.
  1972). M3 is the special case where the person facet dominates; empirically it does not —
  person×item does. A covariate such as education can also matter more on one issue
  than another.

One assumption runs through all four: that ε is iid across waves — "random measurement error."
That is a modeling choice, not a fact, and with enough closely-spaced waves it can be *inferred*
rather than assumed (see "inferring the noise model," below).

**Why the debate lasted sixty years is an identification problem.** With **two waves** you see one
correlation, and M0, M1, M2, M3 are observationally equivalent — change, unreliability, and
nonattitudes are indistinguishable. **Three waves** separate reliability from true-score stability
(M0 vs M1), but only *if* you assume iid ε, and they still cannot classify an individual. A
**high-frequency (monthly) panel** lets you estimate a person's volatility on one set of
waves and validate it on a disjoint set. The wave structure also lets you test the iid assumption.

## The argument

Begin with the aggregate, which is steady and a little deflating. Split each person's
three-wave path into a lasting part — where they ended up relative to where they began — and a
reversible part, the excursion out and back that nets to nothing. Weight the four source shares by their numbers of item-panel
estimates (58 in all) and the reversible share is 72%. The four source summaries run from 69% to 73%. A temporary change in
opinion and a reporting error can both produce a reversal.
The old reliability-and-stability decomposition says the same thing from another angle:
reliability around 0.6 resting on true-score stability around 0.84. Vague instruments, stable
attitudes. That interpretation depends on the assumptions of the model.

The 2008-09 ANES panel reinterviewed the same people about once a month. Rank people by
how much they bounce on the seven-point ideology scale in waves 1, 6 and 11, then look at
how stable they are in waves 2 and 10, about eight months apart. Among the 1,096 people with
answers in all five waves, the calmest three-quarters give the identical answer 64% of the time.
The calmest quarter and the noisiest quarter each include 274 people. Ties in the ranking
are split in file order.

| waves 2 and 10, on the 1–7 ideology scale | gives same answer | mean absolute move | moves ≥2 pts | crosses the midpoint |
|---|--:|--:|--:|--:|
| calmest quarter (over-time r ≈ 0.94)  | 76% | 0.3 pts | 7%  | 1%  |
| noisiest quarter (over-time r ≈ 0.52) | 39% | 1.0 pt  | 29% | 11% |

For the noisiest quarter, about one in nine crosses from one side of the liberal-conservative
divide to the other. What about a single month? Classify people afresh on the three waves
outside each pair. In waves 1 and 2 the calmest and noisiest quarters give identical answers
66% and 45% of the time. In waves 10 and 11 the figures are 77% and 49%
([all quartiles](tabs/ideology_steps.csv)). The gap is there in both comparisons.

Fitting a two-class mixture to the same panel — estimating the split rather than cutting at a
quartile by hand — puts the noisy class at about 28% of respondents on ideology and 18% on
party identification, with the stable class correlating around 0.90 over time and the noisy
class around 0.5 (ideology) to 0.7 (party id). The proportions are estimated, not imposed, and
they land essentially where the quartile cut did.

The trim curves corroborate it across all four surveys. Remove the most volatile respondents a
slice at a time and recompute the correlation: the curve climbs faster than a uniform public
would, toward the shape a genuine two-class mixture produces — it sits about twice as close to
the two-class curve as to the uniform one. It does not quite snap to a perfect 1.0 the way
Converse's purest model predicts. The noisiest quarter sits
near 0.5. A soft mixture, then, not a black-and-white one — M3, not M2.

Now the assumption every one of these models leans on: that the deviation ε is iid white noise.
The monthly panel lets us stop assuming it and look. Two things turn up. First, the partial correlation between a person's first and last wave holding
the middle fixed is strongly positive (+0.31 on ideology, +0.41 on party id, and still +0.33 at
biennial spacing), where a random walk observed without error would drive it to zero. Error in the
middle observation can itself produce a positive partial correlation. Second, the noise is *not*
memoryless. Strip out each person's own mean and correlate what's left across waves: under iid
error every pair should sit at the same small negative value, flat in the gap. Instead adjacent-
wave deviations are too alike and distant ones too different — the residual correlation slides
across the iid line as the gap grows. One interpretation is a short-lived state (a mood, a
recent headline, the framing of the day) riding on top of white noise. A temporary shift
in opinion could also produce this pattern. This is not a new object — it is exactly **latent state–trait theory** (Steyer,
Schmitt, and Eid 1999; Kenny and Zautra's trait–state–error model), imported from psychometrics;
what the monthly panel adds is the chance to *infer* it here rather than assume it away.

The last question is M3's open object — the shape of
G, the distribution of stability across people. Each person's within-wave variance is a noisy
reading of their true noise level, so we deconvolve the sampling error — empirical-Bayes
deconvolution, a Kiefer–Wolfowitz mixing estimate plus a point mass for the perfectly stable —
an illustrative model. About 29% (317 of 1,096) give identical answers in all five
waves. Treating these people as perfectly stable is an assumption. Under that assumption
we get mean reliability around 0.85, roughly a quarter below 0.7. The
same exercise explains why the field could argue about this for decades: recover a person's noise
level from only three waves and you get it right to a correlation of just 0.554 — enough to tell
the calm extreme from the noisy extreme, nowhere near enough to place someone on the continuum or
to see the shape of G. In the simulation recovery is 0.783 with ten waves and 0.805 with twelve.
The structure was always there; three biennial waves simply blur it away.

Who are the noisy? About who you would guess. Volatility falls steadily with education and
with interviewer-rated political information — the least-educated quarter is a quarter to half
a standard deviation noisier than the most-educated, and the gap survives the obvious
controls. The result rests on education, which is objective and pre-determined; the
interviewer's information rating (softer, and mildly circular with how coherent a respondent
seemed) only corroborates. Zaller's inattentive respondents — recognizable by who they are,
not a random draw.

But "a kind of person" overstates it, and this is the sharpest test in the project. If
noisiness were a stable trait of the citizen, someone volatile on ideology would be volatile on
Iraq, the environment, health care. The raw correlation between a person's noisiness scores averages **0.060**
over all 15 pairs, **0.028** over the 12 unrelated pairs. The three excluded pairs are ideology with party id,
environment with health care, and one Iraq question with the other. Each noisiness score is only modestly
reliable (0.23–0.55). Correct each of the 12 correlations for the two items' split-half
reliabilities and the mean is **0.065 (95% CI 0.022–0.115)**. We resample respondents 2,000
times, re-estimating the reliabilities each time. The one place noisiness
does travel is the environment/health-care pair, asked in the same "better or worse since 2001"
format, for reasons of wording and topic, not disposition. So the noisy are not a fixed tribe;
they are *different people on different issues* — Converse's issue publics, sharpened. What is
stable is noisiness *within* an issue (that is what the held-out test classifies); what does
not travel is noisiness *across* issues. And even the per-issue noisy are not coin-flippers: on
ideology their held-out correlation is ~0.5, so a model in which everyone in that quarter answers
independently at random misses the pattern.

Put a number on it (this is M3′). With five items, leaving out the question on future troop
levels, the mean corrected correlation across the eight unrelated pairs is 0.105. Treating
that as the person share of reliable variation and multiplying by mean reliability (0.386)
puts the general person component at about **4%** of variation in an item's noisiness.
That calculation depends on which items we include and how much they share.

Education and political interest together explain 4.0% of the variation in the average
of the available standardized scores (N = 249). The similarity of the two percentages
is coincidental. The first describes a single item, the second an average. For individual
items the R² ranges from 0.001 to 0.047 (N = 228–241). A predictor can be more useful
for one item than another. The regressions use respondents with wave 1 education (W1Y5)
and interest (W1K1), a subset of the panel.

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
nearly vanishes. In the simulation three waves recover a person's noisiness at r = 0.554 —
enough to separate the extremes, not to place a person on the continuum or resolve the
distribution — which is why the two-kinds result is legible only in the monthly panel and only
against the right benchmark. Failure to detect is not absence — a lesson this corner of
public-opinion research keeps relearning.

The figures and per-source numbers live in `figs/` and `tabs/`; the cleanest single pictures
are `figs/people_groups.png` (the two groups) and `figs/consolidated.png` (the sixty-year
pattern).

## How much do people move

Two descriptive footings for the over-time story. Start with how much people move: pool every
item's wave-to-wave changes and the picture is calm — most respondents give the identical answer
or shift a single point between waves (GSS 62% stay put, 26% move ±1; the older ANES batteries
move a bit more), and big jumps are the minority. That is what a public of stable attitudes read
through coarse instruments looks like (`figs/movement_hist.png`).

And can you just delete the switchers as inattention? Dichotomizing to sides, 7–28% of people
cross the midpoint across waves and 0–13% make a full pole-to-pole swing — more than a
negligible fringe. On a fine seven-point scale the genuine pole-to-pole reversals are rare
(~0–1%) and plausibly pure inattention; on coarse two-to-five-point items they run to 10–13%.
Same lesson as the rest of the repo: the noise is graded and concentrated in the inattentive,
not a clean deletable class.

A separate, cross-sectional question — **constraint**, whether a person's positions across issues
cohere (Converse's low inter-issue correlation versus Jessee and Tausanovitch's organized single
dimension) — is treated as a companion in [`docs/constraint.md`](docs/constraint.md). The short
version: the same measurement noise that depresses over-time stability also depresses observed
constraint (raw 0.41 → 0.55 disattenuated on the 2008-09 battery); the cross-sectionally
unconstrained are only modestly the over-time-noisy (r ≈ 0.15, not an identity); and a person's
consistency is itself a stable trait over time (r ≈ 0.46 across ten months).

## What's settled, what's open, what we correct

**Settled.** The two-wave correlations of 0.4–0.5 are real and old (Converse). Under the assumptions of the
three-wave decomposition, estimated reliability is about 0.6 and true-score stability
about 0.84. And stability is heterogeneous and tracks
political knowledge (Freeder–Lenz–Turney; Kalmoe; Lauderdale–Hanretty–Vivyan). None of that is
ours. What is *not* settled is the interpretation: Freeder–Lenz–Turney read the heterogeneity as
genuine instability ("not primarily measurement error"), where we read it as mostly measurement
around a stable anchor — the disagreement this repo is about.

**Open — and where we shed light.** *Is the noise iid, or is the "measurement error" model
assumed rather than inferred?* One interpretation is a fixed anchor plus a short-lived transient state plus
white noise (`10_noisemodel.py`). *Is instability a discrete class (M2) or a continuum (M3), and is
the noisy class really at r = 0?* A soft M3: the elbow rejects the perfect-random caricature, the
noisy quarter sits at r ≈ 0.5 not 0, and the model assumes a ~29% perfectly stable atom plus a
right-skewed tail (`11_gdist.py`). *What is the shape of G, and could earlier designs have found it?*
In our simulation three waves recover a person's noise at r = 0.554 (`11_gdist.py`). *Is
"noisy" a trait or issue-specific?* Mostly issue-specific — Converse's issue publics at the person
level, unrelated cross-item r ≈ 0.03 (`09_crossitem.py`).

**Corrected.** Failure to reject a homogeneous public is not evidence *for* one — a stat error the
elbow literature made and we flag. Dropping the single-wave-volatile and recomputing looks like it
recovers 0.10, but it selects on the outcome; done honestly on independent waves the gain nearly
vanishes. Concentration ratios barely register the structure. And Converse's black-and-white
r = 0 is too low for the noisiest quarter as a whole, though some people in that quarter
may still be answering at random. **Our contributions are modest — and mostly borrowed machinery pointed at this debate.**
The over-time model is latent state–trait theory, the facet decomposition is generalizability
theory, the G-estimate is empirical-Bayes deconvolution; we did not invent these. What is ours is
the *design* — checking out-of-sample volatility on a high-frequency panel, a **design-based
alternative** to Freeder–Lenz–Turney's knowledge covariate and Hill–Kriesi's four-wave mixture —
plus three findings that fall out of it: the reversible-vs-lasting split holding near 70% across
sixty years, the noisy-are-not-coin-flippers correction (r ≈ 0.5, not 0), and the demonstration of
*why* the standard tools were structurally unable to see any of it. (Freeder–Lenz–Turney's
mechanism — knowing "what goes with what" — is *constraint*, treated as a separate companion.)

## Data

Two public sources, both public and free; neither is redistributed here.

### GSS — auto-downloaded

The **General Social Survey rolling three-wave panels**, produced by **NORC at the
University of Chicago**. Landing page: <https://gss.norc.org/us/en/gss/get-the-data/stata.html>.
`scripts/01_recode.py` downloads the three zips automatically on first run:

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
Download the three zips and place them in `data/anes/` (git-ignored); `scripts/01_recode.py`
then extracts and reads them locally:

| File in `data/anes/`                 | Panel    | Waves            | Items analyzed |
|--------------------------------------|----------|------------------|----------------|
| `anes_panel_1956to1960dta.zip`       | 1956-60  | 1956, 1958, 1960 | 8 Converse policy items + party id |
| `anes_mergedfile_1972to1976_dta.zip` | 1972-76  | 1972, 1974, 1976 | party id, govt-guarantee-jobs (7pt) |
| `anes2008_2009panelpor.zip`          | 2008-09  | ~21 monthly      | liberal-conservative, party id (7pt) |

Because ANES renames the same item every wave, each item carries an explicit per-wave
variable triple and valid range (see `ANES_UNITS` in `scripts/common.py`). These were verified by EDA
against each file's value labels and wave-to-wave correlations — all positive, so no wave is
reverse-coded — and items are restricted to consistently-coded ordinal scales so the shared
NA policy applies unchanged. The 2008-09 panel ships pre-harmonized derived 7-point scales
(`DER08` party id, `DER09` ideology); the three-wave diagnostics use three spaced waves of
each, and the monthly scripts use the full monthly sequence (`MONTHLY` in `scripts/common.py`).

**NA handling is identical across all sources** (`extract_waves` in `scripts/common.py`): take the
three wave columns, coerce to numeric, map anything outside the item's valid substantive
range to `NaN` (this absorbs each survey's own missing/DK/refused/INAP codes, which differ
across the GSS and the three ANES eras), keep complete cases across all three waves.

## Reproduce

Python 3.9 or later.

```
pip install -r requirements.txt
python3 scripts/01_recode.py        # download/extract the raw files; VERIFY every recode (crosstabs, checks)
python3 scripts/02_diagnostics.py   # the three diagnostics; writes tabs/<unit>_results_by_item.csv + _curves_by_item.csv
python3 scripts/03_figures.py       # per-unit figure sets into figs/  (+ the fig0 schematic)
python3 scripts/04_trajectories.py  # ANES 2008-09 monthly: movement/side-changing record files + figures
python3 scripts/05_consolidate.py   # pools everything into tabs/consolidated_summary.csv + figs/consolidated.png
python3 scripts/ideology_steps.py   # movement on held-out wave pairs by volatility quartile
python3 scripts/06_people.py        # person level: is "noisy" a real type, who is it, does removing them help
python3 scripts/07_movement.py      # movement histograms: % who stay put / move ±1 / move ≥2
python3 scripts/08_crossissue.py    # ANES cross-issue: 1-D vs 2-D classification + over-time side-switching
python3 scripts/09_crossitem.py     # is volatility a general trait or issue-specific? (cross-item noisiness)
python3 scripts/10_noisemodel.py    # infer the noise model: stable anchor + transient state (not assumed iid)
python3 scripts/11_gdist.py         # estimate the stability distribution G + the design power curve
python3 scripts/12_facets.py        # variance-components (M3′): person/item/person×item shares + covariate associations
python3 scripts/13_constraint.py    # constraint companion: disattenuate, same-people link, constraint over time
```

Run the numbered scripts in order, from the repo root (they import the shared libraries
`scripts/recode.py` — the data layer — and `scripts/common.py` — the analysis engine).
`01_recode.py` writes the recode dictionary + verification tables and flags any anomaly (e.g.
a reverse-coded wave); `02_diagnostics.py` prints a per-unit summary. Random seeds are fixed,
so the simulation-based numbers reproduce exactly (the GSS numbers are byte-for-byte stable).
ANES units are skipped with a message if their zips are not in `data/anes/`, so a GSS-only run
still works.

## Repository structure

```
.
├── README.md                       this file
├── scripts/
│   ├── recode.py                   data layer: harmonization dictionary (raw var -> item), loaders, NA policy
│   ├── common.py                   analysis engine: paths, palette, helpers, the diagnostics
│   ├── 01_recode.py                download/extract raw; verify every recode (dictionary + crosstabs + checks)
│   ├── 02_diagnostics.py           run the three diagnostics, write the results/curves record files
│   ├── 03_figures.py               per-unit figure sets from the record files
│   ├── 04_trajectories.py          ANES 2008-09 monthly trajectories and volatility
│   ├── 05_consolidate.py           one consolidated table + the headline figure
│   ├── 06_people.py                person-level: two-class mixture, noisy-type test, removal, who is noisy
│   ├── ideology_steps.py           movements by quartile and held-out pair
│   ├── 07_movement.py              movement histograms (% stay put / move ±1 / move ≥2), per source
│   ├── 08_crossissue.py            ANES cross-issue: 1-D vs 2-D classification + over-time side-switching
│   ├── 09_crossitem.py             is volatility a general trait or issue-specific? (cross-item noisiness)
│   ├── 10_noisemodel.py            infer the noise model: stable anchor + transient state (not assumed iid)
│   ├── 11_gdist.py                 estimate the stability distribution G + the design power curve
│   ├── 12_facets.py                variance-components (M3′): person/item/person×item shares + covariate associations
│   └── 13_constraint.py            constraint companion (docs/constraint.md): disattenuate, link, over time
├── requirements.txt                Python dependencies
├── .gitignore                      ignores raw data (data/)
├── tabs/
│   ├── recode_dictionary.csv       the recode map: each item's per-wave variables + valid range
│   ├── recode_value_dist.csv       per item x wave x raw code: count, value label, kept vs dropped
│   ├── recode_checks.csv           per item x panel: complete-case N, wave correlations, reverse-code flag
│   ├── <unit>_results_by_item.csv  one row per panel x item, all statistics (gss, anes5660, anes7276, anes0809)
│   ├── <unit>_curves_by_item.csv   trim/elbow curves, tidy long form
│   ├── anes0809_volatility.csv     monthly panel: how much people move, % changing sides
│   ├── anes0809_stepflips.csv      monthly panel: one-step (≈monthly) jumps and side-flips
│   ├── consolidated_summary.csv    per-source + pooled headline numbers
│   ├── people_oos_noise.csv        monthly: real vs null noisiness persistence + honest removal benefit
│   ├── people_groups.csv           monthly: held-out over-time correlation by noisiness quartile
│   ├── people_mixture.csv          monthly: fitted 2-class mixture — fraction noisy + per-class reliability
│   ├── people_noise_concentration.csv  top-decile share of stochastic vs systematic churn, real vs null
│   ├── ideology_steps.csv          held-out ideology movement and repeat rates
│   ├── people_removal.csv          removing the noisy 10%: wave-2 bounce vs standard trim
│   ├── people_covariates.csv       noisiness by education/interest/age, raw and net of scale position
│   ├── movement_hist.csv / movement_summary.csv  distribution of wave-to-wave change in scale points
│   ├── anes_crossissue.csv         [constraint companion] per era: mean cross-issue corr, 1-D vs 2-D classification
│   ├── sideswitch.csv              over time: % who cross the midpoint vs a full pole-to-pole swing
│   ├── cross_item_trait.csv        noisiness correlation across ideology / Iraq / environment / health / party id
│   ├── cross_item_summary.csv      raw + disattenuated general noisiness component, bootstrap CI (issue-specific vs general)
│   ├── noise_model.csv             gap-decay + residual autocorrelation (stable anchor + transient state)
│   ├── g_distribution.csv          deconvolved vs naive distribution of person reliability (G)
│   ├── design_power.csv            recover-a-person's-noise correlation and classify accuracy by number of waves
│   ├── facets.csv                  person / item / person×item / sampling shares of noisiness (M3′)
│   ├── facets_covariates.csv       education + interest R² on the item average and each item
│   ├── constraint_disattenuated.csv   [constraint companion] raw vs reliability-corrected cross-issue correlations
│   ├── constraint_link.csv         [constraint companion] over-time noisiness vs cross-issue inconsistency + covariates
│   └── constraint_overtime.csv     [constraint companion] population constraint and person consistency, wave 1 vs 11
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
    ├── movement_hist.png           per-source histogram of wave-to-wave change in scale points
    ├── cross_item_trait.png        heatmap: noisiness barely transfers across issues (issue-specific)
    ├── noise_model.png             inferring the noise: stable anchor + transient state, not iid
    ├── g_distribution.png          the distribution of stability G, and why three waves can't see it
    ├── facets.png                  M3′: estimated variance shares and covariate associations
    ├── crossissue.png              [constraint companion] fickle vs organized: 1-D classification + side-switching
    ├── constraint.png              [constraint companion] disattenuation, same-people link, constraint over time
    └── consolidated.png            the sixty-year aggregate: reversible noise, modest concentration
└── docs/
    └── constraint.md               the constraint companion (cross-issue coherence), a separate sub-project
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
   conditioning on a noisy change score. `05_consolidate.py` reports this as a genuine-recovery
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

5. **Monthly trajectories** (`04_trajectories.py`). In the ~monthly 2008-09 panel, where
   genuine evolution over a single step is implausible, we measure how many people move and
   by how much, how many cross to the other side of the scale, and how many do so within a
   single ~monthly step — separating one-step jumps from whole-panel drift.

6. **Person-level: is "noisy" a real kind of person?** (`06_people.py`)
   - *Out-of-sample persistence.* Split the monthly panel's waves into disjoint halves; does
     half-A noisiness predict half-B noisiness? Benchmarked against the homogeneous null,
     because a bounded scale induces persistence on its own (mid-scale people have room to
     wobble every wave). Real-above-null is the genuine noisy-type signal.
   - *Removal.* The monthly test ranks people on one set of waves and evaluates them on
     another. In the three-wave test the wave-2 bounce also uses the two endpoints,
     so this comparison is descriptive.
   - *Who is noisy.* Per-person noisiness against baseline education / political interest /
     interviewer-rated information / age — and whether the gradient survives controlling for
     scale position. Education (objective) carries it; the interviewer rating corroborates.
   - *Two-class mixture.* A two-component mixture (EM) fit to per-person noisiness estimates
     the fraction in each class and each class's reliability endogenously, instead of cutting
     at a quartile. Validated by the held-out over-time correlation within each fitted class.
   - *General trait vs issue-specific* (`09_crossitem.py`). Per-person noisiness on ideology,
     party id, Iraq, environment, and health care, using at least three valid responses
     per item. For troop levels we order the [ANES response codes](https://electionstudies.org/data-center/2008-2009-panel-study/)
     as more (1), about the same (3), less (2) before measuring spread and extremity.

7. **Inferring the noise model** (`10_noisemodel.py`). Rather than assume ε is iid, test it on the
   monthly panel using the partial correlation and the correlation of within-person
   residuals against the time gap. Under iid errors around a fixed position, the
   residual correlations should be flat at −1/(k−1).

8. **The distribution of stability G, and design power** (`11_gdist.py`). Deconvolve the sampling
   error in each person's within-wave variance (a Kiefer–Wolfowitz mixing estimate plus a point
   mass for the perfectly stable) to recover G on the reliability scale. Then, by simulation from
   the fitted G, the correlation between a person's true and estimated noise as a function of the
   number of waves — the design power curve that shows three waves cannot resolve G.

9. **Variance-components / M3′** (`12_facets.py`). Decompose noisiness into person / item /
   person×item / sampling facets (generalizability theory): each item's noisiness reliability
   (split-half over its own waves) splits true from sampling, and the disattenuated cross-item
   correlation splits person-general from person×item. We report education and political-interest
   R² for the average standardized score and for each item separately.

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

`noise_model.csv`: per item × wave-gap — `raw_r` and `resid_r` (with the iid reference), plus a
`summary` row carrying `partial(w1,w3|w2)` and the raw-correlation slope per month.
`g_distribution.csv`: per reliability bin — the `deconvolved` G and the `naive` (over-dispersed)
per-person distribution. `design_power.csv`: per number of waves — `recover_corr` (true vs
estimated person noise) and `classify_extremes_acc`.

`facets.csv`: the `share_person` / `share_person_x_item` / `share_sampling` of noisiness variance,
with `rho_general` (person-general share of the reliable part). `facets_covariates.csv`: per target
(item average, each item) — the education + political-interest `r2` and sample size `N`.

`constraint_disattenuated.csv` / `constraint_link.csv` / `constraint_overtime.csv` belong to the
constraint companion; their columns are documented in [`docs/constraint.md`](docs/constraint.md).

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
even with no genuine volatility type. The split-half comparison uses the copula benchmark. The raw quartile comparisons
remain subject to this effect. Third, the person-level result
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
Cronbach, L. J., Gleser, G. C., Nanda, H., and Rajaratnam, N. (1972). *The Dependability of Behavioral Measurements* (generalizability theory).
Erikson, R. S. (1978, 1979). Analyses of panel data and measurement error.
Feldman, S. (1989). Measuring issue preferences. *Political Analysis*.
Freeder, S., Lenz, G. S., and Turney, S. (2019). The importance of knowing "what goes with what." *JOP* 81(1).
Heise, D. R. (1969). Separating reliability and stability in test-retest correlation. *ASR* 34(1).
Hill, J. L., and Kriesi, H. (2001). An extension and test of Converse's black-and-white model. *APSR* 95(2).
Kalmoe, N. P. (2020). Uses and abuses of ideology in political psychology. *Political Psychology* 41(4).
Kenny, D. A., and Zautra, A. (2001). Trait–state models for longitudinal data (the STARTS model).
Kiley, K., and Vaisey, S. (2020). Measuring stability and change in personal culture using panel data. *ASR* 85(3).
Lauderdale, B. E., Hanretty, C., and Vivyan, N. (2018). Decomposing public opinion variation. *JOP* 80(2).
Steyer, R., Schmitt, M., and Eid, M. (1999). Latent state–trait theory and research in personality and individual differences. *European Journal of Personality* 13(5).
Zaller, J. (1992). *The Nature and Origins of Mass Opinion.*
Zaller, J., and Feldman, S. (1992). A simple theory of the survey response. *AJPS* 36(3).

## License

Code is released under the MIT License. The GSS and ANES data are not included and are
governed by NORC's and ANES's terms; please cite the original studies when using them.
