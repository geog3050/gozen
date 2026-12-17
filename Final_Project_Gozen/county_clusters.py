"""Compute and map local clusters from the recorded-county estimates."""
import argparse
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

from spatial_models import clusters, eb


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rates", type=Path)
    parser.add_argument("polygons", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    rates = pd.read_csv(args.rates, dtype={"geoid": str})
    counties = gpd.read_file(args.polygons)[["FIPS", "geometry"]].rename(
        columns={"FIPS": "geoid"}
    )
    counties["geoid"] = counties["geoid"].astype(str).str.strip()
    counties = counties.merge(rates, on="geoid", validate="one_to_one")
    if len(counties) != 99:
        raise ValueError("Expected all 99 Iowa counties after the FIPS join.")

    counties["ssc_eb"] = 100_000 * eb(counties["ssc_cases"], counties["population"])
    for outcome in ("ild", "ph"):
        counties[f"{outcome}_eb"] = 100 * eb(
            counties[f"{outcome}_cases"], counties["ssc_cases"], binomial=True
        )

    titles = {
        "ssc_eb": "Observed SSc cohort rate per 100,000 adult residents",
        "ild_eb": "Percentage of SSc patients with documented ILD",
        "ph_eb": "Percentage of SSc patients with documented PH",
    }
    if counties["ph_eb"].dropna().nunique() < 2:
        titles["ph_pct"] = "Documented PH percentage (unsmoothed sensitivity analysis)"
    global_results, local_results = clusters(
        counties, list(titles), permutations=999, seed=2024
    )
    args.output.mkdir(parents=True, exist_ok=True)
    global_results.to_csv(args.output / "global_clusters_restricted.csv", index=False)
    local_results.to_csv(args.output / "local_clusters_restricted.csv", index=False)

    styles = [
        ("lisa_class", "Local Moran’s I",
         {"HH": "#b2182b", "LL": "#2166ac", "HL": "#ef8a62", "LH": "#67a9cf", "NS": "#e3e3e3"}),
        ("gi_class", "Getis–Ord Gi*",
         {"Hot": "#b2182b", "Cold": "#2166ac", "NS": "#e3e3e3"}),
    ]
    for measure, title in titles.items():
        local = local_results.loc[local_results["measure"].eq(measure)]
        if local.empty:
            continue
        mapped = counties.merge(local, on="geoid", how="left", validate="one_to_one")
        fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
        for ax, (field, heading, palette) in zip(axes, styles):
            values = mapped[field].fillna("Outside test")
            palette = {**palette, "Outside test": "#ffffff"}
            mapped.plot(ax=ax, color=values.map(palette), edgecolor="#555555", linewidth=0.35)
            ax.legend(handles=[
                Patch(facecolor=color, edgecolor="#555555", label=label)
                for label, color in palette.items() if values.eq(label).any()
            ], loc="lower left", fontsize=8)
            ax.set_title(heading)
            ax.set_axis_off()
        fig.suptitle(f"{title} · Local BH-adjusted q < .05")
        fig.savefig(args.output / f"{measure}_clusters_restricted.png", dpi=225)
        plt.close(fig)


if __name__ == "__main__":
    main()
