# Rerun on the revised 39-genotype data (Purushotama Rao, 9 Dec 2026), F* = 12.
for (f in list.files("R", full.names = TRUE)) source(f)
load("data/sugarcane_reps.rda")
tr <- c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs")
m <- smp_means(sugarcane_reps, "entry", tr)
res <- smpryqi(m)
print(res, top = 39)
cat("\nReference statistics:\n"); print(res$reference, digits = 5, row.names = FALSE)
cat("\nWeight sensitivity:\n"); print(smp_sensitivity(res))
# Compare ranks with the 45-entry run for the shared entries
old <- read.csv("validation/smpryqi_scores_all_entries.csv")
o <- old[old$entry <= 39, c("entry","rank_Z","rank_MM")]
cmp <- merge(res$scores[c("entry","genotype","rank_Z","rank_MM")], o, by = "entry", suffixes = c("_39","_45"))
cat("\nSpearman 39-run vs 45-run (same entries): Z", round(cor(cmp$rank_Z_39, cmp$rank_Z_45, method="spearman"),4),
    "MM", round(cor(cmp$rank_MM_39, cmp$rank_MM_45, method="spearman"),4), "\n")
cat("Top 5 MM, 39 run:", paste(res$scores$genotype[order(res$scores$rank_MM)][1:5], collapse="; "), "\n")
smp_export(res, "validation/smpryqi_39_genotypes.csv")
