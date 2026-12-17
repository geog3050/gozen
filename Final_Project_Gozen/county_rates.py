"""Aggregate the supplied roster and clinical indicators by recorded county."""
import pandas as pd


def county_rates(workbook, clinical_workbook, population_file, adult_file,
                 worksheet="for SEES3050", county_column="county", patient_id_column="patkey"):
    """Return the county rates and aggregate linkage checks."""
    def county_key(names):
        return (
            names.astype("string").str.strip().str.upper()
            .str.replace(r"\s+COUNTY[.\s]*$", "", regex=True)
            .str.replace(r"[^A-Z0-9]", "", regex=True)
            .replace("", pd.NA)
        )

    # Read one row per SSc patient with their recorded county.
    patients = pd.read_excel(
        workbook,
        sheet_name=worksheet,
        usecols=[patient_id_column, county_column],
        dtype={patient_id_column: "string", county_column: "string"},
    )
    ids = patients[patient_id_column].str.strip().replace("", pd.NA)

    if patients.empty or ids.isna().any() or ids.duplicated().any():
        raise ValueError("Expected one row per SSc patient with a unique, nonblank ID.")

    # Read ILD and PH status from the clinical workbook.
    clinical = pd.read_excel(
        clinical_workbook,
        sheet_name="clinical",
        usecols=[patient_id_column, "ilddx", "pahdx"],
        dtype={patient_id_column: "string"},
    )
    clinical[patient_id_column] = (
        clinical[patient_id_column].str.strip().replace("", pd.NA)
    )
    if clinical[patient_id_column].isna().any() or clinical[patient_id_column].duplicated().any():
        raise ValueError("Expected one row per patient with a unique, nonblank clinical ID.")

    clinical = clinical.set_index(patient_id_column)

    # Match the ACS adult population estimates to the county list by FIPS.
    counties = pd.read_csv(
        population_file, usecols=["geoid", "name"], dtype={"geoid": str},
    )
    adults = pd.read_csv(
        adult_file,
        usecols=["geoid", "adult_population"],
        dtype={"geoid": str},
    )
    counties = counties.merge(adults, on="geoid", how="left", validate="one_to_one")
    counties["county_key"] = county_key(counties["name"])
    adult_population = pd.to_numeric(counties["adult_population"], errors="raise")

    if (
        len(counties) != 99
        or not counties["geoid"].str.fullmatch(r"19\d{3}", na=False).all()
        or counties["county_key"].isna().any()
        or not counties["county_key"].is_unique
        or not (adult_population.gt(0) & adult_population.lt(float("inf"))).all()
    ):
        raise ValueError("Expected 99 unique Iowa counties with positive adult populations.")

    # Keep the population field name used by the later map and model cells.
    counties["population"] = adult_population

    recorded_county = county_key(patients[county_column])
    matched = recorded_county.isin(counties["county_key"])
    if not matched.any():
        raise ValueError("No recorded counties matched the Iowa county names.")

    counts = recorded_county[matched].value_counts()
    counties["ssc_cases"] = counties["county_key"].map(counts).fillna(0).astype(int)
    counties["ssc_per_100k"] = 100_000 * counties["ssc_cases"] / counties["population"]

    # Use all county SSc cases as the denominator for documented complications.
    ssc_denominator = counties["ssc_cases"].where(counties["ssc_cases"] > 0)
    for field, label in [("ilddx", "ild"), ("pahdx", "ph")]:
        status = pd.to_numeric(clinical[field], errors="raise")
        if not status.dropna().isin([0, 1]).all():
            raise ValueError(f"{field} must be coded 0, 1, or blank.")

        patient_status = ids.map(status)
        summary = patient_status[matched].groupby(recorded_county[matched]).agg(
            ["count", "sum"]
        )

        counties[f"{label}_known"] = (
            counties["county_key"].map(summary["count"]).fillna(0).astype(int)
        )
        counties[f"{label}_cases"] = (
            counties["county_key"].map(summary["sum"]).fillna(0).astype(int)
        )
        counties[f"{label}_missing"] = counties["ssc_cases"] - counties[f"{label}_known"]
        counties[f"{label}_pct"] = 100 * counties[f"{label}_cases"] / ssc_denominator

    rates = counties[[
        "geoid", "name", "population", "ssc_cases", "ssc_per_100k",
        "ild_cases", "ild_known", "ild_missing", "ild_pct",
        "ph_cases", "ph_known", "ph_missing", "ph_pct",
    ]].sort_values("name").reset_index(drop=True)

    qa = {
        "roster_rows": len(patients),
        "assigned": int(matched.sum()),
        "missing_county": int(recorded_county.isna().sum()),
        "unrecognized_county": int((recorded_county.notna() & ~matched).sum()),
        "linked_assigned": int(ids[matched].isin(clinical.index).sum()),
    }
    return rates, qa
