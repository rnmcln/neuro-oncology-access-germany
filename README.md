# Geographical accessibility and provider dependency in certified neuro-oncology care in Germany

Code and derived data for the manuscript *Geographical accessibility and provider dependency in certified neuro-oncology care in Germany: a nationwide spatial analysis* (A. Lawson McLean, C. Senft; Department of Neurosurgery, Jena University Hospital).

## What the analysis does

- **Origins:** 210,556 populated cells of the Zensus 2022 1-km grid (82,706,456 residents), with age in 10-year groups.
- **Destinations:** 80 sites: the 67 DKG/OnkoZert-certified neuro-oncology centre sites in Germany (66 certificates; OncoMap database state 15 December 2026), located at the neurosurgical department; one site in preparation and seven cross-border sites (sensitivity analyses); five university neurosurgery departments without certification (Heidelberg, Hamburg-Eppendorf, Oldenburg, Bielefeld, Cottbus; scenarios).
- **Travel time:** one-way free-flow car driving times from OSRM (OpenStreetMap; public server, queried 20 December 2026) for the complete origin–destination matrix (16,844,480 pairs). No pruning is applied, so every threshold, second-nearest time and rescaled sensitivity analysis is derived from routed values.
- **Expected incident cases:** malignant CNS tumours (ICD-10 C70–C72) allocated to cells with national age-specific rates from ZfKD case numbers for 2022–2024. The primary measure covers ages ≥20; ages 20–49, 50–69, ≥70 and all ages are also reported.
- **Providers:** certificates (the two Charité campuses form one provider). Physical-site dependency is reported as a sensitivity analysis.
- **Outcomes:**
  - residents and expected cases with no, one, and two or more certified providers within 30, 40, 45, 60 and 90 minutes;
  - each provider's sole-provider population (residents who would additionally fall beyond 60 minutes if it were removed), the mean additional time of that population and the person-minutes added after removal;
  - additional driving time to the second-nearest provider.
- **Scenarios:**
  - networks restricted to university sites;
  - 2,000 random 36-site subsets (seed 2026) and the exact maximal-coverage 36-site selection (mixed-integer linear programme, HiGHS);
  - each uncertified university department added alone and all five jointly, separating residents who gain a first provider from those who gain a second.

## Repository layout

```
scripts/
  common.py                paths and constants (seed, thresholds, university classification)
  01_fetch_inputs.py       download Zensus 2022 grid files and BKG VG250
  02_prepare.py            demand grid, age imputation, expected cases, districts, site inventory
  03_route_osrm_full.py    complete OSRM origin-destination matrix (resumable; responses cached in data/cache_full/)
  04_analyse.py            all measures, scenarios and tables
  05_figures.py            Figures 1-3
data/raw/                  OncoMap extract (neuro-oncology), ZfKD case table (database query of 20 December 2026),
                           uncertified university departments, site-location overrides (Ulm -> Günzburg; Charité -> Virchow)
data/derived/              grid.csv.gz, destinations.csv, travel_times_full.npz (routed matrix used in the paper),
                           grid_cell_results.csv.gz, age_specific_rates.csv, VG250 state/district layers (EPSG:3035)
outputs/tables/            scenario, age-group, state, district, provider, addition and benchmark tables; key_numbers.json
outputs/figures/           Figures 1-3 (PNG, 600 dpi)
requirements-lock.txt      exact package versions used for the published results
legacy/                    earlier, unpublished multi-service analysis (superseded; archived as Zenodo version 1.0.0)
```

## Reproduce

```
pip install -r requirements-lock.txt   # exact versions; requirements.txt gives minimum versions
python scripts/04_analyse.py      # all tables from the archived routed matrix (a few minutes)
python scripts/05_figures.py
```

Full rebuild from public sources: `python scripts/01_fetch_inputs.py && python scripts/02_prepare.py && python scripts/03_route_osrm_full.py`, then the two commands above. The public OSRM service uses current OpenStreetMap data, so a new routing run can give slightly different times from the archived matrix.

`travel_times_full.npz` contains `TF` (one-way driving time in minutes, cells × sites), `SNAP` (snapping distance of each centroid, m), `DSNAP` (snapping distance of each site, m), `site_id` (column order of `destinations.csv`) and `grid_id` (row order of `grid.csv.gz`, Zensus `GITTER_ID_1km`). `04_analyse.py` checks dimensions, row and column identity, uniqueness of grid identifiers, finiteness and non-negativity of all times, and optimal termination (zero gap) of the maximal-coverage programme before writing any output. Districts follow VG250 status 1 January 2026 (401 districts; Hanau became an independent city on 1 January 2026).

## Data sources and licences

- Zensus 2022 grid data: Statistisches Bundesamt (Destatis), Datenlizenz Deutschland – Namensnennung – Version 2.0.
- VG250: © GeoBasis-DE / BKG (2026), dl-de/by-2-0.
- Road network: © OpenStreetMap contributors, ODbL; routing with OSRM.
- Cancer incidence: Zentrum für Krebsregisterdaten im Robert Koch-Institut, krebsdaten.de.
- Certified centres: Deutsche Krebsgesellschaft / OnkoZert, OncoMap.

Code: MIT licence. Derived data: CC BY 4.0, with the source attributions above.

## Earlier version

`legacy/2026-06_multiservice_access/` contains an earlier, unpublished analysis of road access to four neuro-oncology services (certified centres, personalised-oncology hubs, radiosurgery and proton therapy) on a 50,000-cell population sample. It was archived as version 1.0.0 (https://doi.org/10.5281/zenodo.25264055). The present analysis replaces it and is self-contained.
