# Event-attribution

Repository containing Jupyter notebooks with the code used to conduct the climate attribution event analysis on the 2024 extreme heatwaves in Greece, Hungary, Romania and Serbia using the WWA methodology.
The repository contains the detailed step-by-step implementation of the attribution methodology for a single dataset (ERA5-Land and E-OBS were used for the analysis) and the functions used for the synthesis of observational and climate model results. This code was used for each of the countries in the study.
The repository also contains the reports on the analysis of a 2025 heatwave in Serbia, which was when code was first implemented (in Serbian and English).

The example in attribution_serbia.ipynb is given for Belgrade. The input file for the example (indata/belgrade_era5_1950-2026.nc) is included in this repository.

## Reports

All attribution reports are available here: [HAOS attribution reports](https://haos.ff.bg.ac.rs/attribution/)

## Status (2026-12-17)

- Attribution (attribution_serbia.ipynb): updated and fixed.
- Synthesis (synthesis_functions.py): NOT yet updated or fixed. Do not use for new results.
- The previous attribution version used for the paper is in archive/.
