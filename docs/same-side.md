# How many voters place both parties correctly and vote on their side?

In the 2024 ANES, **65.4%** of reported Harris or Trump voters pass both tests
when moderates get credit for either vote. The seven-point scale runs from
extremely liberal (1) to extremely conservative (7).

| Test | Respondents | Weighted share of all two-party voters |
| --- | ---: | ---: |
| Reported Harris or Trump vote with a positive post-election weight | 3,933 | 100.0% |
| Place Democrats at 1–3 and Republicans at 5–7 | 2,963 | 72.8% |
| Of those, place themselves at 1–3 and vote Harris or at 5–7 and vote Trump | 2,176 | 52.8% |
| Of those placing both parties correctly, place themselves at 4 | 521 | 12.6% |
| Pass both tests (sum of the previous two rows) | 2,697 | 65.4% |

Among voters who placed both parties correctly, **89.9%** get vote credit.
Missing or inapplicable placements stay in the overall denominator and
cannot earn credit. Some respondents lacked an opportunity to place both
parties, so the remainder cannot be read as the share who got them wrong.
The measure describes ideological agreement and cannot tell us why people voted.

## Reproduce

Put the [ANES cumulative file](https://electionstudies.org/data-center/anes-time-series-cumulative-data-file/)
Stata archive at `data/anes/anes_timeseries_cdf_stata_20260205.zip`.
Run `python3 scripts/21_same_side.py` with pandas installed.
The script uses presidential vote VCF0704, party placements VCF0503 and
VCF0504, self-placement VCF0803 and post-election weight VCF9999.
Fifteen of 3,948 two-party voters lack that weight. Counts are unweighted.
