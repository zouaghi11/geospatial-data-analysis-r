# Statistical Analysis for Geospatial Data — R

Statistical modelling and data analysis techniques applied to geospatial and environmental datasets, implemented in R. Developed as part of the **Probability, Statistics & Data Processing** coursework in the Geomatics Engineering programme at Manouba School of Engineering.

---

## Methods Implemented

| Method | Application in Earth Observation |
|--------|----------------------------------|
| Weighted statistical analysis | Multi-temporal satellite compositing weighted by cloud cover |
| Pareto distribution fitting (MOM + MLE) | Land cover patch size distributions, precipitation modelling |
| Portfolio risk metrics (variance, VaR) | Uncertainty quantification in change detection products |
| Covariance matrix analysis | Multi-sensor data fusion error propagation |

---

## Requirements

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "scales", "gridExtra"))
```

## Usage

```r
source("statistical_analysis.R")
```

Produces `statistical_analysis_results.png` with four panels:
- Cloud-weighted reflectance compositing vs simple mean
- Pareto CDF — true vs MLE-estimated
- Per-asset change scores with uncertainty bars
- Pareto sample histogram vs theoretical PDF

---

## Key Results

- **Weighted compositing**: demonstrates bias correction when satellite observations have unequal quality (cloud cover weighting)
- **Pareto MLE**: accurately recovers shape parameter α from simulated heavy-tailed data
- **Portfolio VaR**: quantifies 95% lower bound on multi-parcel change detection reliability

---

## Relevance to Remote Sensing & EO

Heavy-tailed distributions such as the Pareto distribution are found throughout geospatial data:
- Natural patch size distributions follow power laws (forests, urban blocks, agricultural parcels)
- Precipitation extremes and flood event magnitudes are modelled with Pareto/GPD families
- Weighted compositing is the standard approach in cloud-free mosaic generation from Sentinel-2 and Landsat time series

---

## Author

**Amenallah Zouaghi**  
Geomatics Engineering Student  
Manouba School of Engineering, Tunisia  
amenallahzouaghi750@gmail.com
