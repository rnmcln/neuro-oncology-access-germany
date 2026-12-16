# Spatial accessibility of specialised neuro-oncology infrastructure in Germany: reproducibility repository

**Reproducibility archive, version 1.0.0:** [10.5281/zenodo.25264055](https://doi.org/10.5281/zenodo.25264055).

> **Revision of archived estimates, December 2026.** The June 2026 matrices describe the original list of modelled locations. See the [facility inventory audit](docs/facility-inventory-audit.md) for known coverage gaps. The national paired results and threshold-specific site-loss scenarios can be regenerated directly from the archive:
>
> `python code/reanalyse_archive.py --output /tmp/paired_coverage.json`
>
> The [archived reanalysis results](data/derived/paired_coverage.json) report counts out of 50,000 population-proportional draws (29,144 distinct cells). Joint cells are ordered both within reach, certified reference only, advanced destination only, neither. D3 removal groups equal coordinates and follows first occurrence in the domestic site list. D4 follows the domestic proton site list. The [coverage figure](figures/coverage_archived.svg) shows the three retained scenarios. Fresh routing and a geographic mismatch map require the original grid and a dated, reconciled inventory. The following sections describe the original release and its input-dependent workflow.

This repository contains the data, code and figures needed to reproduce the analysis. The manuscript is not included here; `SUMMARY.md` gives a short description of the study and its findings.

## Contents

```
code/
  study2_route_big.py     Route the 50,000-cell population-proportional sample (OSRM nearest-site drive time, resumable)
  study2_route_aux.py     Route full Domain-3/Domain-4 and neighbouring-country matrices for the secondary analyses
  study2_analyse_big.py   Primary, incremental, leave-one-out, cross-border, stratified analyses; bootstrap intervals
  study2_fig_final.py     Figure 1 (cumulative population within drive time)
  build_fig2_map.py       Figure 2 (site locations by capability over state boundaries)
data/
  sites/                  Component site lists per capability (latitude, longitude, name; device/source where relevant)
  derived/                Routed duration matrices (.npz) and computed results (.json)
figures/                  Figure 1 in PNG (600 dpi), PDF and SVG
```

## Method (brief)

Population access is measured on the official 1 km georeferenced population grid for Germany (population reference date 31 December 2021). For each of four capabilities (specialist neuro-oncology, personalised-oncology / molecular tumour-board infrastructure, non-linac dedicated stereotactic radiosurgery platforms, and proton therapy) the drive time from each demand point to the nearest site is computed by road routing (OSRM over OpenStreetMap, car profile). Drive time uses a population-proportional sample of 50,000 cells; straight-line distance uses all populated cells. Intervals are 1,000-replicate bootstrap sampling intervals.

## Reproduce

Requirements: Python 3 with `numpy`, `scipy`, `matplotlib`, `requests`. A reachable OSRM routing endpoint (the public service `router.project-osrm.org` was used in June 2026).

```
# 1. Drive-time routing (resumable; re-run until complete)
python code/study2_route_big.py 600
python code/study2_route_aux.py 600

# 2. Analyses and intervals
python code/study2_analyse_big.py        # writes data/derived/results_big.json, results_stability.json

# 3. Figure
python code/study2_fig_final.py
```

The routed duration matrices used for the reported analyses are provided in `data/derived/` so the results can be reproduced without re-routing. Because the public routing service may change over time, re-routing from scratch can give marginally different drive times.

## Data sources

- Population: official 1 km georeferenced population grid, Statistical Offices of the Federation and the Federal States (Statistische Aemter des Bundes und der Laender), reference date 31 December 2021.
- Road network: OpenStreetMap contributors, Open Database Licence.
- Certified neuro-oncology centres and personalised-oncology / DNPM sites: German Cancer Society (Deutsche Krebsgesellschaft) / OnkoZert directory and DNPM member list.
- Radiosurgery and proton sites: manufacturer, society and centre sources current to June 2026 (not an official device registry; see `data/sites/`).

## Licence

Code released under the MIT Licence (`LICENSE`). Site lists and derived data are provided for reproducibility; original population and road data remain under their respective licences.
