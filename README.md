# smpryqi

R package for the Standardized Multi-Pest Resistance, Yield and Quality Index (SMPRYQI) for sugarcane genotype selection: reverse-standardised pest traits (ESB, INB, scale insect) aggregated into SMPRI, cane yield, CCS yield and a target-based fibre score aggregated into YQI, and their 50:50 combination, by both Z-score and min-max pathways.

```r
# install.packages("remotes"); remotes::install_github("bkpraveenars-del/smpryqi")
library(smpryqi)
m <- smp_means(sugarcane_reps, "entry",
               c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs"))
res <- smpryqi(m)                 # fibre target 12% by default
res
smp_sensitivity(res)              # robustness to the pest / yield-quality weight
smp_export(res, "smpryqi.xlsx")   # or .csv
plot(res)                         # circular index plot, top 15% selected
plot(res, type = "strengths")     # component profile of the selected entries
```

`tests/` reproduces the original 45-genotype worked example exactly; `validation/` holds the comparison and the 39-genotype run.

## Plots (v0.4.0)

`plot()` draws two figures, one panel per trial when results are standardised per trial (`smpryqi(m, trial = "trial")`).

The index plot places entries around a circle in rank order. Distance from the centre is the index, the shaded zone outside the dashed cut-off holds the selected entries (top `SI`%, default 15%), and the selected entries carry their rank.

![SMPRYQI index plot](man/figures/smpryqi_index_plot_per_trial.png)

The strengths plot splits each selected entry's index into its six weighted components; on the min-max pathway each bar's length equals the entry's SMPRYQI.

![SMPRYQI strengths plot](man/figures/smpryqi_strengths_plot_per_trial.png)
