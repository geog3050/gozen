# Iowa county systemic sclerosis analysis

SEES 3050, Fall 2026. The notebook uses recorded Iowa county to map systemic sclerosis (SSc), documented interstitial lung disease (ILD), and documented pulmonary hypertension (PH), and fits county models for cancer and industrial releases.

## Data access

This repository includes the code, Iowa county polygons and sidecars, 2020–2024 ACS adult county denominators, and derived public county context and TRI inputs. The restricted SSc workbooks and results stay in the institutional workspace. The notebook can run with the fictional demo workbooks below. Reproducing the study figures and estimates requires authorized access to the original workbooks.

| Input | Location or source | Use |
|---|---|---|
| Recorded-county roster | Restricted `SSc_IA.xlsx`, worksheet `for SEES3050` | `patkey` and `county` |
| Clinical status workbook | Restricted `SSc_IA_clinical.xlsx`, worksheet `clinical` | `patkey`, `ilddx`, and `pahdx` |
| Iowa county shapefile | Bundled `public_data/county.shp` and sidecars | 99 county polygons, FIPS, NAD83 / UTM Zone 15N (EPSG:26915) |
| Adult population | Bundled `public_data/Iowa_county_adult_population_2020_2024.csv` | 2020–2024 ACS B01001 population age 18+ |
| Public context | Bundled `public_outputs/public_county_data.csv` | ACS median age and poverty, State Cancer Profiles 2019–2023 all-sites incidence, CDC PLACES adult cancer prevalence |
| TRI products | Bundled `public_outputs/public_geography.gpkg` and `tri_decay_surfaces.tif` | 2024 TRI county indicators and 2 km raster surfaces, EPSG:26915 |

Use an adult-only and adjudicated SSc roster when deriving adult rates. The workbook copies available for the analysis contain no patient age or birthdate. Case and age eligibility must be established in the approved source.

## Demo patient data

The demo workbooks contain 947 fictional records generated from scratch using public Iowa county names. They let you test the workflow without access to the study workbooks. The demo outputs will differ from the results in the study report.

| Demo workbook | Worksheet | Fields |
|---|---|---|
| `SSc_IA_demo.xlsx` | `for SEES3050` | Fictional patient ID (`patkey`) and recorded county (`county`) |
| `SSc_IA_clinical_demo.xlsx` | `clinical` | Matching `patkey` and two diagnosis indicators, `ilddx` and `pahdx` |

For the diagnosis indicators, 1 means a documented diagnosis, 0 means a recorded negative, and a blank means unknown status.

1. Put both demo workbooks in the same folder, such as `Demo_Patient_Data`.
2. In the notebook's setup cell, immediately after `import os`, add this line and replace the example path with your demo folder's absolute path.

   ```python
   os.environ["IOWA_SSC_DATA"] = r"C:\path\to\Demo_Patient_Data"
   ```

3. In that same setup cell, replace the two workbook assignments with these lines.

   ```python
   workbook = data_folder / "SSc_IA_demo.xlsx"
   clinical_workbook = data_folder / "SSc_IA_clinical_demo.xlsx"
   ```

4. Follow the run instructions below. The default output folder is created inside the demo folder.

## Run

1. Extract the repository contents into one folder. Open `Iowa_SSc_County_Analysis.ipynb` in ArcGIS Pro.
2. The setup cell uses the current folder when it contains the scripts, with a fallback to the original project folder on Z:. If needed, set `IOWA_SSC_PROJECT` to the repository folder and `IOWA_SSC_DATA` to the demo folder or the authorized study workbook folder. For a study run, use the original workbook names listed under Data access. Set `IOWA_SSC_OUTPUT` to override the default output folder. Use an authorized restricted location for study outputs.
3. The spatial model cells use the `iowa-ssc` Conda environment. Create it with `conda env create -f environment.yml` if needed. The setup cell checks the user's standard Conda environment location. Set `IOWA_SSC_PYTHON` to the environment's `python.exe` if it is installed elsewhere.
4. Run the notebook in order. The editable ArcGIS map cell is optional and uses random case-count dots. Other cells save maps and tables. The default output folder is `county_rates_adult_all_ssc_restricted` inside the workbook directory.

Python libraries are listed in `environment.yml`. The live map and notebook raster rendering use ArcPy from ArcGIS Pro. The regression code uses GeoPandas, NumPy, pandas, SciPy, libpysal, esda, spreg, mgwr, and Matplotlib. Excel I/O uses openpyxl.

## Methods and checks

- `county_rates.county_rates` validates unique IDs and a complete Iowa FIPS join. It calculates observed SSc cohort cases per 100,000 adults and documented ILD and PH cases per 100 SSc patients. Missing diagnosis status is counted separately. A county with no SSc cases has a blank complication percentage.
- `county_clusters.py` uses empirical Bayes smoothing, Queen contiguity, and 999 permutations. It writes global Moran, Geary and General G summaries and local Moran and Gi* maps.
- Aim 2 fits separate county incidence and prevalence models, with OLS diagnostics, spatial lag, spatial error, and exploratory GWR. The upper-quartile overlap map is descriptive.
- Aim 3 fits pathway and combined models at 5, 10, and 20 km. It sums pathway values before log transformation. All regression models adjust for county median age and poverty.
- The test summarized in the report checks the exported estimates against the numerator and denominator arithmetic. Review missing status and county linkage before interpreting results.

## Reproduce the public inputs

The derived public files are already included. If they need to be rebuilt, activate `iowa-ssc` and run:

```bat
python download_public.py
python adult_population.py public_data/B01001.dat public_data/Iowa_county_adult_population_2020_2024.csv
python build_public.py
```

The adult denominator is total B01001 population minus the eight male/female under-18 categories. The TRI workflow builds distance-weighted reported release quantities from EPA facility data in Iowa and neighboring states. Those quantities are geographic proxies.

Public sources: [ACS B01001](https://data.census.gov/table/ACSDT5Y2024.B01001), [State Cancer Profiles](https://statecancerprofiles.cancer.gov/), [CDC PLACES definitions](https://www.cdc.gov/places/measure-definitions/health-outcomes.html), and [EPA TRI basic data](https://www.epa.gov/toxics-release-inventory-tri-program/tri-basic-data-files-calendar-years-1987-present).

`report_figures.py` recreates the public ACS report figure from the supplied public files. If you have authorized access to the private model outputs, run `python report_combined_coefficients.py <restricted_results_folder> <output_figure.png>` to recreate the aggregate coefficient figure. The editable workflow diagram is `workflow.dot`.
