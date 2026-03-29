# Weight-thesis-code

An R workflow for multi-variable GCM evaluation using Kling-Gupta Efficiency (KGE) and weighted spatial ensemble projection for climate uncertainty analysis.

## Overview

This repository contains R code for a KGE-based weighting framework used to evaluate multiple General Circulation Models (GCMs) and generate weighted ensemble projections, along with a companion script for visualising inter-GCM prediction divergence across bioclimatic variables.

The workflow includes the following main parts:

1. Historical evaluation
   - Read historical observations and GCM simulations for four variables:
     - Pr
     - Tmean
     - Tmax
     - Tmin
   - Compute KGE components for each variable and each GCM:
     - Correlation
     - Alpha
     - Beta
     - KGE
     - Score

2. Weighted spatial ensemble projection
   - Average the four variable-specific scores to obtain the final score of each GCM
   - Normalize scores into final GCM weights
   - Apply the weights to future precipitation rasters
   - Generate weighted spatial outputs:
     - weighted mean
     - weighted standard deviation
     - weighted coefficient of variation (CV)

3. GCM prediction divergence analysis
   - Visualise inter-GCM prediction differences for four bioclimatic variables (bio2, bio3, bio4, bio13) under each scenario–period combination
   - Generate facet spatial maps, ensemble mean/SD/CV maps, boxplots, anomaly heatmaps, and Ward.D2 hierarchical clustering dendrograms
   - Clustering uses cross-GCM z-score standardisation with a common NA mask to ensure spatial alignment

## Scripts

- `KGE_weighted_ensemble.R` — KGE-based GCM evaluation, weight derivation, and weighted ensemble of future precipitation rasters.
- `GCM_prediction_divergence_analysis.R` — Visualisation of inter-GCM prediction differences across bioclimatic variables under different SSP scenarios and time periods.

## Requirements

Required R packages:

```r
# KGE_weighted_ensemble.R
install.packages("readxl")
install.packages("terra")

# GCM_prediction_divergence_analysis.R
install.packages(c("terra", "ggplot2", "tidyterra", "patchwork",
                   "RColorBrewer", "dplyr", "tidyr", "pheatmap",
                   "sf", "scales"))
```

## Note

File paths in both scripts are hardcoded to local directories and must be adjusted before use.
