"""2024 ANES ideological agreement among reported two-party voters."""

from pathlib import Path
from zipfile import ZipFile

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/anes/anes_timeseries_cdf_stata_20260205.zip"
FIELDS = {
    "VCF0004": "year",
    "VCF0704": "vote",
    "VCF0503": "dem",
    "VCF0504": "rep",
    "VCF0803": "self",
    "VCF9999": "weight",
}


def main():
    with ZipFile(DATA) as archive:
        (stata,) = [n for n in archive.namelist() if n.endswith(".dta")]
        with archive.open(stata) as source:
            data = pd.read_stata(
                source, columns=list(FIELDS), convert_categoricals=False
            ).rename(columns=FIELDS)

    voters = data.loc[data.year.eq(2024) & data.vote.isin([1, 2])]
    sample = voters.loc[voters.weight.gt(0)]
    weight = sample.weight
    placed = sample.dem.between(1, 3) & sample.rep.between(5, 7)
    ideology = sample["self"]
    same_side = (ideology.between(1, 3) & sample.vote.eq(1)) | (
        ideology.between(5, 7) & sample.vote.eq(2)
    )
    # A midpoint earns vote credit only after both parties are placed.
    passed = placed & (same_side | ideology.eq(4))

    print(f"Reported Harris or Trump vote: {len(voters):,}")
    print(f"Positive post-election weight: {len(sample):,}")
    for label, mask in [
        ("Correct party placements", placed),
        ("  Same-side vote", placed & same_side),
        ("  Midpoint", placed & ideology.eq(4)),
        ("Both tests", passed),
    ]:
        share = weight[mask].sum() / weight.sum()
        print(f"{label}: {mask.sum():,} ({share:.1%})")
    conditional = weight[passed].sum() / weight[placed].sum()
    print(f"Vote credit given correct placements: {conditional:.1%}")


if __name__ == "__main__":
    main()
