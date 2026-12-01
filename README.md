# Active Restoration and Grassland Ecosystem Multifunctionality

This repository contains the R scripts used for data processing, statistical analyses, and figure generation in the study *Active restoration increased grassland ecosystem multifunctionality*.

## Code

All analysis scripts are located in the `R/` directory.

The main script is `R/run_all.R`, which runs the analyses and generates the corresponding tables and figures.

## Requirements

The analyses were conducted in R 4.5.0.

Key R packages include `dplyr`, `lme4`, `lmerTest`, `multcomp`, `vegan`, `ape`, `car`, `ggplot2`, and `patchwork`.

## How to Run

1. Download the corresponding data and reference outputs from Zenodo.
2. Place the `data/` and `out_reference/` directories in the project root, alongside `R/`.
3. Set the R working directory to the project root.
4. Run:

```r
source("R/run_all.R")
```

All generated tables and figures will be saved in `out/`. The final verification step compares the numerical outputs with the reference results.

## Data Availability

The data associated with this study will be available on Zenodo.

Zenodo DOI: To be added.
