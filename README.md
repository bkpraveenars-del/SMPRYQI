# smpryqi

R package for the Standardized Multi-Pest Resistance, Yield and Quality Index (SMPRYQI) for sugarcane genotype selection: reverse-standardised pest traits (ESB, INB, scale insect) aggregated into SMPRI, cane yield, CCS yield and a target-based fibre score aggregated into YQI, and their 50:50 combination, by both Z-score and min-max pathways.

```r
# install.packages("remotes"); remotes::install_github("<owner>/SMPRYQI")
library(smpryqi)
m <- smp_means(sugarcane_reps, "entry",
               c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs"))
res <- smpryqi(m)                 # fibre target 12% by default
res
smp_sensitivity(res)              # robustness to the pest / yield-quality weight
smp_export(res, "smpryqi.xlsx")   # or .csv
```

`tests/` reproduces the original 45-genotype worked example exactly; `validation/` holds the comparison and the 39-genotype run.
