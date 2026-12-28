"""Compare a five-item decomposition of response volatility with
regressions of each item and their average on education and interest.

The facet shares assume equivalent standardized items. An item-specific
relationship with a covariate need not respect the common share.
"""

import common as C
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import BLUE, FIGS, GRAY, GREEN, OUT
from scipy import stats

ITEMS = {
    "ideology": (
        ["DER09W1", "DER09W2", "DER09W6", "DER09W10", "DER09W11"],
        1,
        7,
    ),
    "party id": (
        ["DER08W1", "DER08W9", "DER08W10", "DER08W11", "DER08W17", "DER08W19"],
        0,
        6,
    ),
    "environment": (["W1T6", "W6T6", "W9R6", "W11U6", "W17U6"], 1, 5),
    "health care": (["W1T9", "W6T9", "W9R9", "W11U9", "W17U9"], 1, 5),
    "Iraq sent": (
        ["W1Q1", "W6Q1", "W9QA1", "W11QA1", "W13QA1", "W17QA1"],
        1,
        2,
    ),
}


def fit(y, covariates):
    data = pd.concat([y.rename("y"), covariates], axis=1).dropna()
    n = len(data)
    if n < 50:
        return np.nan, n
    target = data.pop("y").to_numpy()
    X = np.column_stack([np.ones(n), data.to_numpy()])
    beta = np.linalg.lstsq(X, target, rcond=None)[0]
    r2 = (
        1
        - ((target - X @ beta) ** 2).sum()
        / ((target - target.mean()) ** 2).sum()
    )
    return r2, n


def main():
    df = C.load_anes("anes0809")
    noise = {}
    rel = {}
    for k, (cols, lo, hi) in ITEMS.items():
        M = df[cols].apply(pd.to_numeric, errors="coerce")
        for c in cols:
            M.loc[(M[c] < lo) | (M[c] > hi), c] = np.nan
        noise[k] = M.std(1, ddof=0).where(M.notna().sum(1) >= 3)
        h1, h2 = cols[0::2], cols[1::2]  # within-item reliability
        n1 = M[h1].std(1, ddof=0).where(M[h1].notna().sum(1) >= 2)
        n2 = M[h2].std(1, ddof=0).where(M[h2].notna().sum(1) >= 2)
        d = pd.concat([n1, n2], axis=1).dropna()
        r = float(stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1]).correlation)
        rel[k] = 2 * r / (1 + r)
    N = pd.DataFrame(noise)
    its = list(ITEMS)
    relv = np.array([rel[k] for k in its])

    # Under a common factor with equal loadings on unrelated items.
    related = {
        frozenset(["environment", "health care"]),
        frozenset(["ideology", "party id"]),
    }
    R = N.corr(method="spearman").values
    D = np.clip(R / np.sqrt(np.outer(relv, relv)), -1, 1)
    rho_gen = float(
        np.mean(
            [
                D[i, j]
                for i in range(len(its))
                for j in range(i + 1, len(its))
                if frozenset([its[i], its[j]]) not in related
            ]
        )
    )
    mean_rel = float(relv.mean())
    share_person = mean_rel * rho_gen
    share_pi = mean_rel * (1 - rho_gen)
    share_samp = 1 - mean_rel
    pd.DataFrame(
        [
            dict(
                mean_item_reliability=round(mean_rel, 3),
                rho_general=round(rho_gen, 3),
                share_person=round(share_person, 3),
                share_person_x_item=round(share_pi, 3),
                share_sampling=round(share_samp, 3),
                person_share_of_reliable=round(rho_gen, 3),
            )
        ]
    ).to_csv(f"{OUT}/facets.csv", index=False)

    Z = (N - N.mean()) / N.std()
    covariates = pd.DataFrame(
        {
            "education": df.W1Y5.where(df.W1Y5.between(1, 14)),
            "interest": 6 - df.W1K1.where(df.W1K1.between(1, 5)),
        }
    )
    targets = {"item average": Z.mean(axis=1)}
    targets.update({k: Z[k] for k in its})
    rows = []
    for label, target in targets.items():
        r2, n = fit(target, covariates)
        rows.append(dict(target=label, r2=round(r2, 3), N=n))
    estimates = pd.DataFrame(rows)
    estimates.to_csv(f"{OUT}/facets_covariates.csv", index=False)

    # ---- figure ----
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.8))
    ax[0].bar(
        [0],
        [share_person],
        color=BLUE,
        label=f"person (general): {share_person:.0%}",
    )
    ax[0].bar(
        [0],
        [share_pi],
        bottom=[share_person],
        color=GREEN,
        label=f"person×item (issue-specific): {share_pi:.0%}",
    )
    ax[0].bar(
        [0],
        [share_samp],
        bottom=[share_person + share_pi],
        color=GRAY,
        label=f"sampling: {share_samp:.0%}",
    )
    ax[0].set_xticks([])
    ax[0].set_ylabel("share of noisiness variance")
    ax[0].set_xlim(-0.8, 2.4)
    ax[0].set_title("Share of variance in item volatility", loc="left")
    ax[0].legend(fontsize=9, frameon=False, loc="upper right")
    labels = ["item average"] + its
    ax[1].barh(labels, estimates.r2, color=[BLUE] + [GREEN] * len(its))
    ax[1].invert_yaxis()
    ax[1].set_xlabel("R² of education and political interest")
    ax[1].set_title("Variation explained in each regression", loc="left")
    ax[1].set_xlim(0, max(estimates.r2) * 1.4)
    for i, row in estimates.iterrows():
        ax[1].text(
            row.r2 + 0.001,
            i,
            f"{row.r2:.3f} (n={row.N})",
            va="center",
            fontsize=9,
        )
    fig.tight_layout()
    fig.savefig(f"{FIGS}/facets.png", bbox_inches="tight")

    print(estimates.to_string(index=False))


if __name__ == "__main__":
    main()
