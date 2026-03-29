# Weight-thesis-code

An R workflow for multi-variable GCM evaluation using Kling-Gupta Efficiency (KGE) and weighted spatial ensemble projection for climate uncertainty analysis.

## Overview

This repository contains R code for a KGE-based weighting framework used to evaluate multiple General Circulation Models (GCMs) and generate weighted ensemble projections.

The workflow includes two main parts:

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

## Main script

- `KGE_weighted_ensemble.R`

## Requirements

Required R packages:

- `readxl`
- `terra`

Install them in R before running:

```r
install.packages("readxl")
install.packages("terra")
