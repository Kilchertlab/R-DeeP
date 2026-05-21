# R-DeeP Analysis in *S. cerevisiae* and *S. pombe*

## Overview
This repository contains R scripts used to analyze **R-DeeP** data from the yeasts *Saccharomyces cerevisiae* and *Schizosaccharomyces pombe*, including 
comparisons to the original human dataset (Caudron-Herger et al., 2019). R-DeeP measures the RNA-dependent sedimentation behaviour of cellular proteins
in sucrose gradients.
For more information, and an interactive search interface to browse sedimentation profiles of all proteins detected in the experiment, 
visit https://yeast-r-deep.computational.bio/
These scripts were used to generate  manuscript figures.

## Repository Structure
	
```
repository/
├── scripts/        # R scripts for data analysis and figure generation
├── data/           # Input data and annotation files
├── output/         # Major data output tables for each organism
└── environment/    # R environment files for reproducibility

```

## Reproducing the Analysis

### 1. Restore the R Environment
To ensure reproducibility, restore the exact R package versions using `renv`:

```r
source("environment/activate.R")
renv::restore()

```

### 2. Run the Scripts

Scripts are located in the scripts/ folder and should be run in numerical order.

## R Environment

Details of the R environment (package versions etc.) are provided in the environment/
folder, which contains:


    renv.lock — package version snapshot

    .Rprofile — project R profile

    activate.R — activates the renv environment




