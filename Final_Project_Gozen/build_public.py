"""Build county context and TRI layers from public inputs."""
from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin

from public_inputs import CRS, PATHWAYS, cancer_prevalence, demographics, exposure, facilities, incidence


def assign(points, units, name):
    joined = gpd.sjoin(points[["geometry"]], units[["geoid", "geometry"]], how="left", predicate="within")
    if joined.index.duplicated().any():
        raise ValueError("A point falls inside overlapping geographic units.")
    return joined.geoid.rename(name).reindex(points.index)


def map_panels(layers, title, path):
    fig, axes = plt.subplots(1, len(layers), figsize=(5 * len(layers), 5), squeeze=False)
    for ax, (shape, variable, heading, base, cmap) in zip(axes.ravel(), layers):
        if base is not None:
            base.plot(ax=ax, color="#e8edf0", edgecolor="#9aabb3", linewidth=.3)
        if len(shape) and shape[variable].notna().any():
            kwargs = {"markersize": 5} if shape.geom_type.eq("Point").all() else {
                "edgecolor": "white", "linewidth": .2}
            shape.plot(ax=ax, column=variable, legend=True, cmap=cmap,
                       missing_kwds={"color": "#e2e2e2", "label": "Missing or suppressed"}, **kwargs)
        ax.set(title=heading)
        ax.set_axis_off()
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def public_products(counties, tri, output, cfg):
    counties[["geoid", "name", "population", "population_moe", "median_income", "median_age",
              "poverty_pct", "female_pct", "bachelors_or_higher_pct", "incidence_rate", "incidence_period",
              "cancer_prev_crude_pct", "cancer_prev_adj_pct", "cancer_prev_crude_ci", "cancer_prev_adj_ci",
              "cancer_prev_brfss_year", "cancer_prev_places_release"]].to_csv(output / "public_county_data.csv", index=False)
    counties.to_file(output / "public_geography.gpkg", layer="county_context")
    ia = tri.loc[tri.state.eq("IA")].copy()
    ia.to_file(output / "public_geography.gpkg", layer="tri_iowa_facilities")
    for path in PATHWAYS:
        ia[f"log_{path}"] = np.log10(1 + ia[path])
    map_panels([(ia, f"log_{p}", p.title(), counties, "magma") for p in PATHWAYS],
               "Iowa TRI facilities, reporting year 2024 • log10(1 + pounds)", output / "public_TRI.png")
    map_panels([(counties, v, label, None, "viridis") for v, label in
                [("population", "Population"), ("median_age", "Median age"),
                 ("median_income", "Median household income ($)"), ("poverty_pct", "Poverty (%)")]],
               "Iowa counties • 2020–2024 American Community Survey", output / "public_ACS.png")
    map_panels([(counties, "female_pct", "Female population (%)", None, "viridis"),
                (counties, "bachelors_or_higher_pct", "Bachelor’s degree or higher, age 25+ (%)", None, "viridis")],
               "Iowa counties • 2020–2024 American Community Survey", output / "public_ACS_sex_education.png")
    map_panels([(counties, "incidence_rate", "Cases per 100,000, age-adjusted", None, "magma")],
               str(counties.incidence_period.dropna().iloc[0]), output / "public_cancer.png")
    map_panels([(counties, "cancer_prev_crude_pct", "Crude prevalence (%)", None, "magma"),
                (counties, "cancer_prev_adj_pct", "Age-adjusted prevalence (%)", None, "magma")],
               "Iowa adults with a history of non-skin cancer or melanoma • CDC PLACES 2025",
               output / "public_cancer_prevalence.png")
    step = cfg["grid_m"]
    xmin, ymin, xmax, ymax = counties.total_bounds
    transform = from_origin(xmin, ymax, step, step)
    xs, ys = np.meshgrid(np.arange(xmin + step/2, xmax + step/2, step),
                         np.arange(ymax - step/2, ymin - step/2, -step))
    grid = gpd.GeoDataFrame(geometry=gpd.points_from_xy(xs.ravel(), ys.ravel()), crs=CRS)
    grid["geoid"] = assign(grid, counties, "geoid")
    inside = grid.loc[grid.geoid.notna()].copy()
    inside = inside.join(exposure(inside, tri, [], cfg["bandwidths_km"]))
    metrics = [c for c in inside if "_decay_" in c]
    raster = np.full((len(metrics), xs.size), -9999, dtype="float32")
    raster[:, inside.index] = inside[metrics].to_numpy().T
    with rasterio.open(output / "tri_decay_surfaces.tif", "w", driver="GTiff",
                       height=xs.shape[0], width=xs.shape[1], count=len(metrics),
                       dtype="float32", transform=transform, crs=f"EPSG:{CRS}",
                       nodata=-9999, compress="deflate") as dst:
        dst.write(raster.reshape(len(metrics), *xs.shape))
        for i, metric in enumerate(metrics, start=1):
            dst.set_band_description(i, metric)
    return inside.groupby("geoid")[metrics].mean().add_prefix("mean_").reset_index()


def main():
    output = Path(__file__).resolve().parent / "public_outputs"
    output.mkdir(exist_ok=True)
    county_file = Path(__file__).resolve().parent / "public_data" / "county.shp"
    counties = gpd.read_file(county_file)[["FIPS", "COUNTY", "geometry"]].rename(
        columns={"FIPS": "geoid", "COUNTY": "name"}
    ).to_crs(CRS).sort_values("geoid").reset_index(drop=True)
    counties["geoid"] = counties["geoid"].astype(str).str.strip()
    counties = counties.merge(demographics(), on="geoid", validate="one_to_one")
    counties = counties.merge(incidence(), on="geoid", how="left", validate="one_to_one")
    counties = counties.merge(cancer_prevalence(), on="geoid", how="left", validate="one_to_one")
    if len(counties) != 99 or counties[["population", "cancer_prev_adj_pct"]].isna().any().any():
        raise ValueError("Expected complete population and CDC prevalence coverage for Iowa counties.")
    tri, _ = facilities()
    surface = public_products(counties, tri, output, {"grid_m": 2000, "bandwidths_km": [5, 10, 20]})
    counties = counties.merge(surface, on="geoid", how="left", validate="one_to_one")
    counties.to_file(output / "public_geography.gpkg", layer="county_exposure", index=False)
    print(f"Public county and TRI inputs saved to {output}")


if __name__ == "__main__":
    main()
