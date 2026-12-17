"""Generate public-data figures used in the report."""
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def public_population_map(project):
    data = project / "public_data"
    out = project / "public_outputs"
    counties = gpd.read_file(data / "county.shp")
    counties["geoid"] = counties["FIPS"].astype(str).str.strip()
    adults = pd.read_csv(data / "Iowa_county_adult_population_2020_2024.csv", dtype={"geoid": str})
    context = pd.read_csv(out / "public_county_data.csv", dtype={"geoid": str})
    counties = counties.merge(adults, on="geoid", validate="one_to_one").merge(
        context[["geoid", "median_age", "poverty_pct"]], on="geoid", validate="one_to_one"
    )
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.4), layout="constrained")
    for ax, (field, title) in zip(axes, [
        ("adult_population", "Adult residents (18+)"),
        ("median_age", "Median age (years)"),
        ("poverty_pct", "Residents below poverty (%)"),
    ]):
        counties.plot(column=field, ax=ax, cmap="viridis", legend=True,
                      edgecolor="#555555", linewidth=0.3)
        ax.set_title(title)
        ax.set_axis_off()
    fig.savefig(out / "report_acs_county.png", dpi=260)
    plt.close(fig)


if __name__ == "__main__":
    public_population_map(Path(__file__).resolve().parent)
