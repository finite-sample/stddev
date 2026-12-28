"""Cross-item volatility in the 2008–09 ANES.

Compare respondents' standard deviations across waves on six issues.
Report the full matrix and the mean over the twelve unrelated pairs.
"""

import common as C
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import FIGS, OUT
from scipy import stats

# Columns and valid response bounds for each item.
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
    "Iraq troops": (["W2M1", "W6M1", "W9Q1", "W10Q1", "W11Q1"], 1, 3),
    "Iraq sent": (
        ["W1Q1", "W6Q1", "W9QA1", "W11QA1", "W13QA1", "W17QA1"],
        1,
        2,
    ),
}

RELATED = [
    ("environment", "health care"),
    ("ideology", "party id"),
    ("Iraq troops", "Iraq sent"),
]


def responses(df, item):
    cols, lo, hi = ITEMS[item]
    values = C.clean(df, cols, lo, hi)
    if item == "Iraq troops":
        # ANES codes more, less, about the same as 1, 2, 3 respectively.
        values = values.replace({2: 3, 3: 2})
    return values


def paired_mean(scores, halves):
    # Pairwise complete cases can differ across correlations.
    correlations = scores.corr(method="spearman")
    rel = []
    for left, right in halves:
        r = left.corr(right, method="spearman")
        if not r > 0:
            raise ValueError("Need positive split-half reliability")
        rel.append(2 * r / (1 + r))
    pairs = [
        (i, j)
        for i, a in enumerate(scores.columns)
        for j, b in enumerate(scores.columns)
        if i < j and (a, b) not in RELATED and (b, a) not in RELATED
    ]
    raw = np.mean([correlations.iloc[i, j] for i, j in pairs])
    adjusted = np.mean(
        [
            np.clip(correlations.iloc[i, j] / np.sqrt(rel[i] * rel[j]), -1, 1)
            for i, j in pairs
        ]
    )
    return raw, adjusted, rel


def interval(scores, halves, draws=2000):
    # Resample each person's entire record, including both reliability halves.
    rng = np.random.default_rng(1000)
    draws_g = []
    for _ in range(draws):
        ix = rng.integers(len(scores), size=len(scores))
        subset = [(left.iloc[ix], right.iloc[ix]) for left, right in halves]
        draws_g.append(paired_mean(scores.iloc[ix], subset)[1])
    return np.percentile(draws_g, [2.5, 97.5])


def main():
    df = C.load_anes("anes0809")
    if df is None:
        print("[skip] anes0809 not in data/anes/")
        return
    noise = {}
    posn = {}
    halves = []
    for k, (cols, lo, hi) in ITEMS.items():
        M = responses(df, k)
        nv = M.notna().sum(1)
        mid = (lo + hi) / 2
        noise[k] = M.std(1, ddof=0).where(nv >= 3)
        posn[k] = (M.mean(1) - mid).abs().div((hi - lo) / 2).where(nv >= 3)
        halves.append(
            [
                M[h].std(1, ddof=0).where(M[h].notna().sum(1) >= 2)
                for h in (cols[0::2], cols[1::2])
            ]
        )
    N = pd.DataFrame(noise)
    P = pd.DataFrame(posn)
    Z = (N - N.mean()) / N.std()

    cm = N.corr(method="spearman")
    off = cm.values[np.triu_indices(len(cm), 1)]
    # Use the same split for every run.
    its = list(ITEMS)
    h1 = its[0::2]
    h2 = its[1::2]
    d = pd.concat([Z[h1].mean(1), Z[h2].mean(1)], axis=1).dropna()
    r = float(stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1]).correlation)
    sb = 2 * r / (1 + r)
    # position-controlled cross-item correlation
    Rr = {}
    for k in ITEMS:
        dd = pd.concat([Z[k], P[k]], axis=1).dropna()
        b = (
            np.polyfit(dd.iloc[:, 1], dd.iloc[:, 0], 1)
            if len(dd) >= 50
            else (0, 0)
        )
        Rr[k] = Z[k] - (b[0] * P[k] + b[1])
    offr = (
        pd.DataFrame(Rr)
        .corr(method="spearman")
        .values[np.triu_indices(len(ITEMS), 1)]
    )

    raw, g, relv = paired_mean(N, halves)
    glo, ghi = interval(N, halves)

    cm.round(3).to_csv(f"{OUT}/cross_item_trait.csv")
    pd.DataFrame(
        [
            dict(
                n_items=len(ITEMS),
                mean_offdiag_r=round(float(np.nanmean(off)), 3),
                mean_offdiag_r_ctrl_position=round(float(np.nanmean(offr)), 3),
                noisiness_reliability_mean=round(float(np.mean(relv)), 3),
                mean_unrelated_raw=round(raw, 3),
                general_share_unrelated_disatt=round(g, 3),
                ci_lo=round(float(glo), 3),
                ci_hi=round(float(ghi), 3),
                splithalf_r=round(r, 3),
                splithalf_spearman_brown=round(sb, 3),
            )
        ]
    ).to_csv(f"{OUT}/cross_item_summary.csv", index=False)

    # ---- figure: heatmap of the noisiness correlation matrix ----
    fig, ax = plt.subplots(figsize=(6.6, 5.6))
    M = cm.to_numpy(copy=True)
    np.fill_diagonal(M, np.nan)
    ax.grid(False)
    im = ax.imshow(M, vmin=-0.4, vmax=0.4, cmap="RdBu_r")
    ax.set_xticks(range(len(cm)))
    ax.set_xticklabels(cm.columns, rotation=35, ha="right", fontsize=9)
    ax.set_yticks(range(len(cm)))
    ax.set_yticklabels(cm.index, fontsize=9)
    for i in range(len(cm)):
        for j in range(len(cm)):
            if i == j:
                continue
            ax.text(
                j,
                i,
                f"{M[i, j]:.2f}",
                ha="center",
                va="center",
                fontsize=8,
                color="white" if abs(M[i, j]) > 0.25 else "#222",
            )
    fig.colorbar(
        im, ax=ax, shrink=0.8, label="correlation of individual noisiness"
    )
    ax.set_title(
        "Volatility across unrelated issues\n"
        f"Raw mean {raw:.3f}, corrected for reliability {g:.3f} "
        f"(95% CI {glo:.3f}–{ghi:.3f})",
        fontsize=10,
        weight="bold",
        loc="left",
    )
    fig.tight_layout()
    fig.savefig(f"{FIGS}/cross_item_trait.png", bbox_inches="tight")

    print("=== cross-item correlation of individual noisiness (Spearman) ===")
    print(cm.round(2).to_string())
    print(
        f"Unrelated pairs, raw {raw:.3f}, adjusted {g:.3f} "
        f"(95% CI {glo:.3f}–{ghi:.3f})"
    )


if __name__ == "__main__":
    main()
