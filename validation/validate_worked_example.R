# Reproduce the worked example supplied with the request and compare every value.
for (f in list.files("R", full.names = TRUE)) source(f)
sugarcane_reps <- read.csv("inst/extdata/sugarcane_raw45_long_original.csv", check.names = FALSE)
tr <- c("esb","inb_inc","inb_int","si_inc","si_int","phenols","sucrose","fibre","cy","ccs")
m <- smp_means(sugarcane_reps, "entry", tr)
res <- suppressWarnings(smpryqi(m, fibre_target = 12))
ref <- read.csv("validation/worked_example_reference.csv", check.names = FALSE)
s <- res$scores
map <- c(ESB="esb", `INB incidence`="inb_inc", `INB intensity`="inb_int",
         `Scale incidence`="si_inc", `Scale intensity`="si_int", CY="cy", `CCS yield`="ccs", Fibre="fibre",
         `ESB Zrev`="esb_z", `INB incidence Zrev`="inb_inc_z", `INB intensity Zrev`="inb_int_z",
         `Scale incidence Zrev`="si_inc_z", `Scale intensity Zrev`="si_int_z",
         `ESB MMrev`="esb_mm", `INB incidence MMrev`="inb_inc_mm", `INB intensity MMrev`="inb_int_mm",
         `Scale incidence MMrev`="si_inc_mm", `Scale intensity MMrev`="si_int_mm",
         INB_Zrev="P_INB_Z", Scale_Zrev="P_SI_Z", SMPRI_Zrev="SMPRI_Z",
         INB_MMrev="P_INB_MM", Scale_MMrev="P_SI_MM", SMPRI_MMrev="SMPRI_MM",
         CY_Z="cy_z", CY_MM="cy_mm", CCS_Z="ccs_z", CCS_MM="ccs_mm",
         Fibre_Ztarget="fibre_z", Fibre_MMtarget="fibre_mm", YQZ="YQI_Z", YQMM="YQI_MM",
         SMPRYQI_Z="SMPRYQI_Z", Rank_Z="rank_Z", SMPRYQI_MM="SMPRYQI_MM", Rank_MM="rank_MM")
stopifnot(identical(ref$GEN, s$genotype))
s2 <- cbind(s, m[c("esb","inb_inc","inb_int","si_inc","si_int","cy","ccs","fibre")])
cmp <- data.frame(column = names(map),
                  max_abs_diff = sapply(names(map), function(k) max(abs(ref[[k]] - s2[[map[[k]]]]))))
print(cmp, row.names = FALSE, digits = 3)
cat("\nLargest difference over all", length(map), "columns x 45 entries:", signif(max(cmp$max_abs_diff), 3), "\n")
cat("Spearman (published 0.9946):", round(res$spearman, 4), "\n")
cat("Ties in SMPRYQI_MM ranks at 4 dp:\n"); print(s[round(s$SMPRYQI_MM,4) %in% round(s$SMPRYQI_MM,4)[duplicated(round(s$SMPRYQI_MM,4))], c("genotype","SMPRYQI_MM","rank_MM")])
print(res)
cat("\nWeight sensitivity:\n"); print(smp_sensitivity(res))
cat("\nSpread of each standardised term in YQI_Z (equal SD would mean equal leverage):\n")
print(round(sapply(s[c("cy_z","ccs_z","fibre_z")], function(v) c(mean=mean(v), sd=sd(v))), 3))
cat("\nDuplicate-label entries:\n")
dl <- m$genotype %in% m$genotype[duplicated(m$genotype)] | grepl("86249|92081|01061|06030|3151|99082", m$genotype)
print(cbind(m[dl, c("entry","genotype","esb","inb_inc","cy","ccs","fibre")], rank_MM = s$rank_MM[dl]), row.names = FALSE, digits = 4)
saveRDS(res, "validation/smpryqi_result.rds")
write.csv(s, "validation/smpryqi_scores_all_entries.csv", row.names = FALSE)
