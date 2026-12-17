"""Create the adult population denominator from the 2020–2024 ACS B01001 file."""
import argparse
from pathlib import Path

import pandas as pd

UNDER_18 = [f"B01001_E{i:03d}" for i in (3, 4, 5, 6, 27, 28, 29, 30)]


def adult_populations(source):
    """Return one adult count for each Iowa county."""
    fields = ["GEO_ID", "B01001_E001", *UNDER_18]
    parts = []
    for chunk in pd.read_csv(source, sep="|", usecols=fields, dtype=str,
                             encoding="utf-8-sig", chunksize=50000):
        fips = chunk["GEO_ID"].str.extract(r"^0500000US(19\d{3})$")[0]
        ia = chunk.loc[fips.notna()].copy()
        if ia.empty:
            continue
        total = pd.to_numeric(ia["B01001_E001"], errors="raise")
        adults = total - ia[UNDER_18].apply(pd.to_numeric, errors="raise").sum(axis=1)
        if not (adults.gt(0) & adults.lt(total)).all():
            raise ValueError("Expected positive adult populations smaller than county totals.")
        parts.append(pd.DataFrame({"geoid": fips.loc[ia.index], "adult_population": adults}))

    result = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    expected = {str(code) for code in range(19001, 19199, 2)}
    if len(result) != 99 or set(result["geoid"]) != expected:
        raise ValueError("Expected one adult population estimate for each of Iowa's 99 counties.")
    return result.sort_values("geoid").reset_index(drop=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Full Census B01001 pipe-delimited file")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    adult_populations(args.input).to_csv(args.output, index=False)
