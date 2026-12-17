"""Download public inputs only. Run from any working directory."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen
from urllib.parse import urlencode
import shutil

ROOT = Path(__file__).resolve().parent / "public_data"
TIGER = "https://www2.census.gov/geo/tiger/TIGER2024"
ACS = "https://www2.census.gov/programs-surveys/acs/summary_file/2024/table-based-SF/data/5YRData"
CDC_QUERY = urlencode({
    "$select": "countyfips,countyname,totalpop18plus,cancer_crudeprev,cancer_crude95ci,cancer_adjprev,cancer_adj95ci",
    "$where": "stateabbr='IA'",
    "$order": "countyfips",
    "$limit": 100,
})
SOURCES = {
    "cancer_prevalence_cdc.csv": f"https://data.cdc.gov/resource/i46a-9kgh.csv?{CDC_QUERY}",
    "counties.zip": f"{TIGER}/COUNTY/tl_2024_us_county.zip",
    "tracts.zip": f"{TIGER}/TRACT/tl_2024_19_tract.zip",
    "incidence.csv": "https://statecancerprofiles.cancer.gov/incidencerates/index.php?age=001&areatype=county&cancer=001&race=00&sex=0&statefips=19&type=incd&output=1",
    **{f"tri_{state}.csv": f"https://data.epa.gov/efservice/downloads/tri/mv_tri_basic_download/2024_{state}/csv"
       for state in ("IA", "MN", "WI", "IL", "MO", "NE", "SD")},
    **{f"{table}.dat": f"{ACS}/acsdt5y2024-{table.lower()}.dat"
       for table in ("B01003", "B19013", "B17001", "B01002", "B01001", "B15003")},
}

def fetch(item):
    name, url = item
    target = ROOT / name
    if target.is_file() or (name == "counties.zip" and (ROOT / "iowa_counties.gpkg").is_file()):
        return
    tmp = target.with_suffix(".part")
    try:
        with urlopen(url, timeout=90) as response, tmp.open("wb") as stream:
            prefix = response.read(256)
            if prefix.lstrip().startswith(b"<") or not prefix:
                raise ValueError(f"Unexpected response for {name}")
            stream.write(prefix)
            shutil.copyfileobj(response, stream)
        tmp.replace(target)
        print(f"Downloaded {name} ({target.stat().st_size:,} bytes)")
    finally:
        tmp.unlink(missing_ok=True)

if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(fetch, SOURCES.items()))
