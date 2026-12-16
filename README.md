# Weather and climate model boundary layers: PBL height and shallow cumulus in HRRR and CESM2 at ARM SGP

Code and derived data for the ATMS 742 (Boundary Layer Dynamics, University of Nevada, Reno, Fall 2026) term project by Peter Kwasi Forson.
The project compares summer planetary boundary layer (PBL) height and low-cloud fraction at the ARM Southern Great Plains Central Facility (C1)
in the HRRR weather model (22 days, JJA 2023, matched day by day) and the CESM2 climate model (CMIP6 historical, JJA 2001–2014, as a climatology),
using one bulk Richardson diagnostic (critical value 0.25) for radiosondes and both models. The report is in `report/final_report.pdf`.

## Contents

| Folder | What it holds |
|---|---|
| `code/` | Analysis and figure scripts, run in order by `run_all.ipynb` |
| `code/scripts/` | Download and extraction scripts used on NCAR Derecho (ARM, HRRR, CESM2) |
| `data/derived/` | All result tables (CSV) behind the figures and Table 1 |
| `data/hrrr/` | HRRRv4 point profiles at the grid point nearest C1, 22 event days (text files) |
| `data/cesm2_sgp/` | CESM2 r11i1p1f1 single-column extracts at SGP (netCDF) |
| `data/events/` | Event-day lists (clear and shallow-cumulus days, screening lists) |
| `figures/` | Figures as used in the report and slides (PDF and PNG) |
| `report/` | LaTeX source, bibliography, figures and compiled PDF of the report |

Not included (download from the original archives, see below): raw ARM radiosonde, ceilometer and Doppler lidar files (about 1.8 GB),
and the map outlines in `data/gis/`, which `code/make_domain_map.py` downloads automatically on first run.

## Reproducing the results

1. Create the Python environment: `conda env create -f environment.yml` and `conda activate blpbl`.
2. Download the raw ARM data into `data/arm/<datastream>/` (an ARM account is needed; `code/scripts/arm_get.sh` shows the API calls and reads
   credentials from `~/.arm_credentials`, which is not part of this archive).
3. Open `code/run_all.ipynb` and run the cells in order. Cell 1 finds the project root automatically (the folder that contains `code/pblh.py`).
   Scripts run in this order: `pblh.py`, `validate_15jul.py`, `compute_all.py`, `extra_stats.py`, `cesm2_native_pblh.py`, `cloud_fraction.py`,
   `tke_turbulence.py`, `pbl_timing.py`, `bulk_budget.py`, `make_figures.py`, `make_domain_map.py`.

Most figure panels and all of Table 1 can be regenerated from `data/derived/` alone; the profile figure (Fig. 3 of the report) and the
recomputation of PBL height from soundings need the raw ARM radiosondes. The scripts in `code/scripts/` contain paths for NCAR's Derecho/GLADE
system and need editing to run elsewhere.

## Data sources

| Dataset | Source |
|---|---|
| ARM radiosondes `sgpsondewnpnC1.b1` (JJA 2001–2014, 2023) | ARM Data Center, doi:10.5439/1021460 |
| ARM PBL height from radiosondes `sgppblhtsonde1mcfarlC1.c1` | doi:10.5439/1150253 |
| ARM ceilometer `sgpceilC1.b1` (JJA 2001–2014, 2023) | doi:10.5439/1181954 |
| ARM Doppler lidar vertical-velocity statistics `sgpdlprofwstats4newsC1.c1` | ARM Data Center (Newsom et al. 2019, DOE/SC-ARM-TR-149) |
| NOAA HRRR version 4, 12 UTC runs, f00–f12 | NOAA Open Data Dissemination, Google Cloud bucket `high-resolution-rapid-refresh` |
| CESM2 CMIP6 historical r11i1p1f1 (ta, hus, ua, va, ps; table 6hrLev) | ESGF, doi:10.22033/ESGF/CMIP6.7627 |
| CESM2 daily PBLH and monthly CLDLOW (case `b.e21.BHIST.f09_g17.CMIP6-historical.011`) | NCAR GLADE campaign storage |

All data were accessed in October–November 2026. Please cite the original datasets when reusing the extracts in `data/`.

## Licenses

- Code (`code/`): MIT License, see `LICENSE`.
- Derived data, extracts and figures (`data/`, `figures/`, `report/`): Creative Commons Attribution 4.0 International, see `DATA_LICENSE.md`.
  The source datasets keep their own terms of use (ARM data policy; CMIP6 terms of use; NOAA HRRR data are public).

## How to cite

Forson, P. K. (2026). Weather and climate model boundary layers: PBL height and shallow cumulus in HRRR and CESM2 at ARM SGP
(code and data, version 1.0.0). Zenodo. DOI: see the badge or record page once archived.
