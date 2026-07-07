# Constraint: a cross-sectional companion

*This is a companion to the main analysis of over-time attitude stability (see the
[README](../README.md)). Constraint — whether a person's positions across issues cohere — is a
different construct, tied to the stability question only through the measurement error the two
share. It is the thinner of the two strands, and it rests on a single 2008-09 online monthly panel
plus two historical ANES cross-sections. Treat it as suggestive, not settled.*

## The question

Converse's second charge against the mass public was not only that opinions wander over time but
that they do not hang together across issues: knowing where someone stands on one policy tells you
little about where they stand on another. He called the missing glue *constraint*. The modern
scaling literature (Jessee 2009; Tausanovitch and Warshaw) reaches an almost opposite verdict — a
single latent dimension classifies about 80% of individual issue positions, so the public looks
tightly organized. Both are counting the same responses. The question is how to hold the two
readings together.

## Fickle and organized, from the same data

On the classic ANES batteries the raw numbers are Converse's. The mean absolute correlation
between issue positions is **0.11 in 1956 and 0.15 in 1972** — issues barely predict one another.
Yet dichotomize the same items and **one dimension classifies 77% (1956) to 85% (1972)** of the
binary responses, near Jessee's 79% for 2004 (`08_crossissue.py`). The public is fickle and
organized at once.

Two caveats keep it honest. The classification rides on high majority-guessing baselines (69–76%),
so the genuine one-dimensional lift is only about eight points. And clean *uni*-dimensionality is a
modern feature: a second dimension still adds another 7–8 points in 1956 and 1972 (the first two
singular values sit at a ratio of only 1.1–1.4), where by 2004 it adds almost nothing. The durable
fact is the low raw correlation; the tight one-dimensionality is recent.

The reconciliation is the same measurement error that runs the main paper. A stable, low-dimensional
latent — a rough left–right position — measured with noise produces *both* symptoms: each item is a
noisy reading of the latent, so pairwise correlations are attenuated (looks unconstrained), while
the shared latent still organizes the responses (classifies well). Constraint and over-time
stability are two projections of one object: a fixed low-dimensional attitude read through a blunt
instrument.

## Three findings on the 2008-09 five-issue battery

The 2008-09 monthly panel measures five issues repeatedly — ideology, party identification, Iraq,
the environment, health care — which lets us push past the single cross-section (`13_constraint.py`).
Note these five sit in a post-sorting era and include the correlated ideology/party-id pair, so
their raw constraint (0.41) is much higher than the 1956/1972 batteries; the interest is in what
happens *to* that number, not its level.

**Measurement noise hides constraint.** Correct each cross-issue correlation for the items'
over-time reliability (test–retest 0.58–0.93) and the mean absolute constraint rises from **0.41 to
0.55**. About a third of the gap to perfect coherence is measurement noise, not genuine
incoherence — the cross-sectional echo of the reliability correction on the stability side, and a
gloss on Baldassarri and Gelman's "partisans without constraint": the mass public is somewhat more
constrained than its raw correlations show.

**The unconstrained are *somewhat* the over-time-noisy.** Is cross-issue incoherence the same trait
as over-time fickleness? Relating each person's over-time noisiness on ideology to their cross-issue
inconsistency (their residual from the one-dimensional fit to the *other four* issues, so ideology
is not on both sides of the ledger), the correlation is **+0.15** — real but modest; a naïve version
that leaves ideology in both measures nearly doubles it to +0.28, a mechanical artifact to avoid.
So stability-heterogeneity and constraint-heterogeneity share a partial common axis — plausibly
attentiveness — but are far from the same thing. Education and political interest predict both in
the expected direction (the less educated are a little noisier and a little less consistent), though
on small subsamples (N ≈ 250), so read that as suggestive.

**Constraint is stable over time.** Waves 1 and 11 bracket about ten months. Population constraint
barely moves (mean |r| 0.41 → 0.43), as a short window should. And a person's consistency is a
**moderately stable trait**: their deviation from the common dimension at wave 1 correlates **+0.46**
with the same at wave 11. Coherence is not itself fickle — the constrained tend to stay constrained.

## Where this sits

*Settled:* the raw fickle-and-organized pattern (Converse; Jessee/Tausanovitch). *What this adds,
tentatively:* that measurement noise materially depresses observed constraint (0.41 → 0.55); that
cross-sectional constraint is only modestly the same trait as over-time stability (+0.15); and that
constraint is a stable individual property over the monthly window (+0.46). *Open:* whether any of
this survives outside one online panel and richer issue batteries; a disattenuated re-read of the
1956/1972 low-constraint numbers; and the party-vs-issue structure Baldassarri and Gelman document.

One bridge back to the main paper: Freeder, Lenz, and Turney's mechanism for *stability* — knowing
"what goes with what" — is exactly **constraint knowledge**. Their account makes the constrained the
stable, which is the person-level link measured here as a modest +0.15 rather than an identity.

*References for this companion: Converse (1964); Jessee (2009); Tausanovitch and Warshaw (2013);
Baldassarri and Gelman (2008); Freeder, Lenz, and Turney (2019). See the main
[README](../README.md#references) for the shared bibliography.*
