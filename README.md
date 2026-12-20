# Road access to certified neuro-oncology centres in Germany: single-site dependency

Code and derived data for the manuscript *Single-site dependency of road access to certified neuro-oncology centres in Germany: a nationwide 1-km grid analysis* (A. Lawson McLean, C. Senft; Department of Neurosurgery, Jena University Hospital).

## What the analysis does

- **Origins:** 210,556 populated cells of the Zensus 2022 1-km grid (82,706,456 residents), with age in 10-year groups.
- **Destinations:** the 67 DKG/OnkoZert-certified neuro-oncology centre sites in Germany (66 certificates; OncoMap database state 15 December 2026), located at the neurosurgical department. Sensitivity analyses add one site in preparation and seven cross-border sites. Scenarios add five university neurosurgery departments without certification (Heidelberg, Hamburg-Eppendorf, Oldenburg, Bielefeld, Cottbus).
- **Travel time:** one-way free-flow car driving times from OSRM (OpenStreetMap; public server, 20 December 2026). Each cell is routed to its 20 nearest sites. Cells for which an unrouted site could be within 60 minutes are routed to all sites, and restricted networks get extra routing, so 60-minute classifications are exact with respect to the routing engine.
- **Expected cases:** malignant CNS tumours (ICD-10 C70–C72), estimated by indirect age standardisation using ZfKD case numbers for 2022–2024. The primary measure covers ages ≥20.
- **Outcomes:**
  - nearest-site driving time;
  - share of residents and expected cases beyond 30, 40, 45, 60 and 90 minutes;
  - number of certificates within 60 minutes;
  - single-site dependency and each centre's sole-provider population, which equals a leave-one-centre-out loss at 60 minutes.
- **Scenarios:**
  - networks restricted to university sites;
  - a network with the uncertified university departments added;
  - 2,000 random 36-site subsets (seed 2026);
  - a 36-site subset with maximal 60-minute coverage.

## Repository layout

```
scripts/
  common.py              paths and constants (seed, thresholds, university classification)
  01_fetch_inputs.py     download Zensus 2022 grid files and BKG VG250
  02_prepare.py          demand grid, age imputation, expected cases, districts, site inventory
  03_route_osrm.py       OSRM routing (resumable; cached responses in data/cache/)
  04_analyse.py          all scenario metrics and tables
  05_figures.py          Figures 1-3
data/raw/                OncoMap extract (neuro-oncology), ZfKD case table, uncertified university
                         departments, site-location overrides (Ulm -> Günzburg; Charité -> Virchow campus)
data/derived/            grid.csv.gz, destinations.csv, travel_times.npz (routed matrix used in the paper),
                         grid_cell_results.csv.gz, age_specific_rates.csv, VG250 state/district layers (EPSG:3035)
outputs/tables/          scenario, state, district, sole-provider and benchmark tables; key_numbers.json
outputs/figures/         Figures 1-3 (PNG)
```

## Reproduce

```
pip install -r requirements.txt
cd scripts
python 04_analyse.py      # all tables from the archived routed matrix (about 2 minutes)
python 05_figures.py
```

Full rebuild from public sources: `python 01_fetch_inputs.py && python 02_prepare.py && python 03_route_osrm.py`, then the two commands above. The public OSRM service uses the current OpenStreetMap data, so a new routing run can give slightly different times from the archived matrix. In the archived matrix, the columns for the two relocated sites (Ulm/Günzburg, Charité Virchow) were routed for all cells within 160 km straight-line distance. Every cell farther away is more than 60 minutes from these sites, by the 150 km/h bound.

`travel_times.npz` contains `TF` (minutes; 1e6 = not routed and provably beyond 60 min of every scenario's nearest site), `SNAP` (snapping distance of each centroid, m), `LBc` (lower bound used for unrouted sites) and `site_id` (column order of `destinations.csv`).

## Data sources and licences

- Zensus 2022 grid data: Statistisches Bundesamt (Destatis), Datenlizenz Deutschland – Namensnennung – Version 2.0.
- VG250: © GeoBasis-DE / BKG (2026), dl-de/by-2-0.
- Road network: © OpenStreetMap contributors, ODbL; routing with OSRM.
- Cancer incidence: Zentrum für Krebsregisterdaten im Robert Koch-Institut, krebsdaten.de.
- Certified centres: Deutsche Krebsgesellschaft / OnkoZert, OncoMap.

Code: MIT licence. Derived data: CC BY 4.0, with the source attributions above.

## Earlier analysis in this repository

`legacy/2026-06_multiservice_access/` contains an earlier, unpublished analysis of road access to four neuro-oncology services (certified centres, personalised-oncology hubs, radiosurgery and proton therapy) on a 50,000-cell population sample. It was archived as version 1.0.0 (https://doi.org/10.5281/zenodo.25264055). The present analysis replaces it and is self-contained.
