"""Compare the same respondents across disjoint training and test waves."""

import common as C
import pandas as pd


def comparisons(panel):
    """Use the quartiles from 06_people, reranking for each test pair."""
    waves = C.MONTHLY["libcon"]["waves"]
    responses = C.clean(panel, [f"DER09W{w}" for w in waves], 1, 7).dropna()
    responses.columns = waves
    rows = []
    for first, last in [(2, 10), (1, 2), (10, 11)]:
        training = responses.drop(columns=[first, last])
        noise = training.std(axis=1, ddof=0)
        group = pd.qcut(noise.rank(method="first"), 4, labels=False) + 1
        for q, people in responses.groupby(group):
            x, y = people[first], people[last]
            diff = (x - y).abs()
            rows.append(
                dict(
                    wave_from=first,
                    wave_to=last,
                    quartile=q,
                    N=len(people),
                    r=x.corr(y),
                    same=diff.eq(0).mean(),
                    mean_abs_change=diff.mean(),
                    move_ge2=diff.ge(2).mean(),
                    cross_midpoint=((x - 4) * (y - 4) < 0).mean(),
                )
            )
    return pd.DataFrame(rows).round(4)


if __name__ == "__main__":
    comparisons(C.load_anes("anes0809")).to_csv(
        f"{C.OUT}/ideology_steps.csv", index=False
    )
