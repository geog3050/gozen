from pathlib import Path
import csv
import re

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

DATA = Path(__file__).resolve().parent / "public_data"
CRS = 26915
PATHWAYS = {
    "air": [51, 52],
    "water": [53],
    "underground": [55, 56],
    "land": [58, 59, 60, 62, 63, 64],
}

def boundaries():
    county_file = DATA / "iowa_counties.gpkg"
    if county_file.exists():
        county = gpd.read_file(county_file)
    else:
        county = gpd.read_file(DATA / "counties.zip", where="STATEFP = '19'")
    tract = gpd.read_file(DATA / "tracts.zip")
    return [g[["GEOID", "NAME", "geometry"]].rename(
        columns={"GEOID": "geoid", "NAME": "name"}
    ).to_crs(CRS).sort_values("geoid").reset_index(drop=True) for g in (county, tract)]

ACS_FIELDS = {"B01003": {"B01003_E001": "population", "B01003_M001": "population_moe"},
              "B19013": {"B19013_E001": "median_income"},
              "B17001": {"B17001_E001": "poverty_universe", "B17001_E002": "below_poverty"},
              "B01002": {"B01002_E001": "median_age"},
              "B01001": {"B01001_E001": "sex_universe", "B01001_E026": "female_population"},
              "B15003": {"B15003_E001": "education_universe", "B15003_E022": "bachelors",
                         "B15003_E023": "masters", "B15003_E024": "professional_degree",
                         "B15003_E025": "doctorate"}}

def demographics():
    result = None
    for table, columns in ACS_FIELDS.items():
        raw = pd.read_csv(DATA / f"{table}.dat", sep="|", dtype=str, encoding="utf-8-sig", usecols=["GEO_ID", *columns])
        raw.columns = raw.columns.str.strip()
        fips = raw["GEO_ID"].str.extract(r"^(?:050|140)0000US(19\d+)$")[0]
        subset = raw.loc[fips.notna(), list(columns)].rename(columns=columns)
        subset = subset.apply(pd.to_numeric, errors="coerce").mask(lambda d: d < 0)
        subset.insert(0, "geoid", fips.dropna())
        result = subset if result is None else result.merge(subset, on="geoid", validate="1:1")
    result["poverty_pct"] = 100 * result.below_poverty / result.poverty_universe
    result["female_pct"] = 100 * result.female_population / result.sex_universe
    higher = result[["bachelors", "masters", "professional_degree", "doctorate"]].sum(axis=1, min_count=4)
    result["bachelors_or_higher_pct"] = 100 * higher / result.education_universe
    return result

def incidence():
    with (DATA / "incidence.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.reader(stream))
    period = next(row[0] for row in rows if row and "All Cancer Sites" in row[0])
    header = next(i for i, row in enumerate(rows) if row[:2] == ["County", "FIPS"])
    values = [(row[1], row[3], row[4], row[5]) for row in rows[header + 1:]
              if len(row) >= 6 and re.fullmatch(r"19\d{3}", row[1]) and row[1] != "19000"]
    result = pd.DataFrame(values, columns=["geoid", "incidence_rate", "incidence_lower", "incidence_upper"])
    for column in result.columns[1:]:
        result[column] = pd.to_numeric(result[column], errors="coerce")
    result["incidence_period"] = period
    return result

def cancer_prevalence():
    raw = pd.read_csv(DATA / "cancer_prevalence_cdc.csv", dtype={"countyfips": str})
    result = raw.rename(columns={
        "countyfips": "geoid",
        "totalpop18plus": "cdc_adult_population",
        "cancer_crudeprev": "cancer_prev_crude_pct",
        "cancer_crude95ci": "cancer_prev_crude_ci",
        "cancer_adjprev": "cancer_prev_adj_pct",
        "cancer_adj95ci": "cancer_prev_adj_ci",
    }).drop(columns="countyname")
    if len(result) != 99 or not result.geoid.is_unique or not result.geoid.str.fullmatch(r"19\d{3}").all():
        raise ValueError("Expected one CDC cancer prevalence record for each of Iowa's 99 counties.")
    for field in ("cancer_prev_crude_pct", "cancer_prev_adj_pct"):
        if not result[field].between(0, 100).all():
            raise ValueError(f"Missing or invalid CDC cancer prevalence in {field}.")
    result["cancer_prev_brfss_year"] = 2023
    result["cancer_prev_places_release"] = 2025
    return result

def facilities():
    states = ("IA", "MN", "WI", "IL", "MO", "NE", "SD")
    raw = pd.concat([pd.read_csv(DATA / f"tri_{s}.csv", encoding="latin-1", low_memory=False)
                     for s in states], ignore_index=True)
    col = {int(h.split(".", 1)[0]): h for h in raw}
    if set(raw[col[1]]) != {2024}:
        raise ValueError("Expected 2024 TRI records.")
    units = raw[col[50]].str.strip().str.upper()
    multiplier = units.map({"POUNDS": 1, "GRAMS": 1 / 453.59237})
    result = raw[[col[k] for k in (2, 4, 8, 12, 13, 14)]].copy()
    result.columns = ["facility_id", "facility_name", "state", "latitude", "longitude", "datum"]
    for pathway, numbers in PATHWAYS.items():
        reported = raw[[col[k] for k in numbers]].apply(pd.to_numeric, errors="raise")
        total = reported.fillna(0).sum(axis=1)
        if (total.ne(0) & multiplier.isna()).any() or (reported < 0).any().any():
            raise ValueError(f"Invalid TRI units or negative releases for {pathway}.")
        result[pathway] = total * multiplier.fillna(1)
    totals = result.groupby("facility_id", as_index=False)[list(PATHWAYS)].sum()
    coords = (result.loc[result.latitude.between(35, 51) & result.longitude.between(-105, -83)]
              .groupby("facility_id", sort=False))
    # Use the most frequently reported coordinate/datum combination for each facility.
    location = (coords.value_counts(subset=["latitude", "longitude", "datum"], dropna=False)
                .rename("reports").reset_index().sort_values("reports", ascending=False)
                .drop_duplicates("facility_id"))
    names = result[["facility_id", "facility_name", "state"]].drop_duplicates("facility_id")
    points = totals.merge(location, on="facility_id").merge(names, on="facility_id")
    pieces = []
    for datum, group in points.groupby(points.datum.fillna(""), sort=False):
        code = {"NAD27": 4267, "NAD83": 4269, "WGS84": 4326}.get(re.sub(r"[^A-Z0-9]", "", datum.upper()), 4326)
        pieces.append(gpd.GeoDataFrame(group, geometry=gpd.points_from_xy(group.longitude, group.latitude),
                                       crs=code).to_crs(CRS))
    if not pieces:
        raise ValueError("No TRI facilities had plausible coordinates.")
    return (gpd.GeoDataFrame(pd.concat(pieces, ignore_index=True), crs=CRS),
            {"tri_records": len(raw), "tri_facilities": len(totals),
             "tri_facilities_without_usable_coordinates": len(totals) - len(points),
             "tri_coordinate_datum_counts": points.datum.fillna("unspecified").value_counts().to_dict()})

def exposure(points, facilities, radii, bandwidths):
    output = []
    xy = np.column_stack([points.geometry.x, points.geometry.y])
    sites = np.column_stack([facilities.geometry.x, facilities.geometry.y])
    quantities = facilities[list(PATHWAYS)].to_numpy()
    for batch in np.array_split(xy, max(1, (len(xy) + 499) // 500)):
        distances = cdist(batch, sites) / 1000
        frame = {"nearest_km": distances.min(axis=1)}
        for radius in radii:
            inside = distances <= radius
            frame[f"facilities_{radius}km"] = inside.sum(axis=1)
            for path, values in zip(PATHWAYS, (inside.astype(float) @ quantities).T):
                frame[f"{path}_lb_{radius}km"] = values
        for km in bandwidths:
            weight = np.exp(-0.5 * (distances / km) ** 2)
            weight[distances > 3 * km] = 0
            for path, values in zip(PATHWAYS, (weight @ quantities).T):
                frame[f"{path}_decay_{km}km"] = values
        output.append(pd.DataFrame(frame))
    return pd.concat(output, ignore_index=True).set_axis(points.index)
