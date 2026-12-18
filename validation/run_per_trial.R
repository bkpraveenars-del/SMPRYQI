# Per-trial standardisation (Rao, 17 Dec 2026: the data come from two trials).
# Trial membership is inferred from sheet order: entries 1-18 hold the (C) checks,
# entries 19-39 the (C2) checks. To be confirmed by the data owner.
for (f in list.files("R", full.names = TRUE)) source(f)
load("data/sugarcane_reps.rda")
tr <- c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs")
m <- smp_means(sugarcane_reps, "entry", tr)
m$trial <- ifelse(m$entry <= 18, "Trial 1", "Trial 2")
res <- smpryqi(m, trial = "trial")
pooled <- smpryqi(m)
print(res, top = 21)
s <- merge(res$scores[c("entry","trial","genotype","SMPRYQI_Z","rank_Z","SMPRYQI_MM","rank_MM")],
           pooled$scores[c("entry","rank_Z","rank_MM")], by = "entry", suffixes = c("_trial","_pooled"))
for (t in unique(s$trial)) {
  x <- s[s$trial == t, ]
  pr <- rank(x$rank_MM_pooled)  # pooled order restricted to this trial
  cat(sprintf("\n%s (n=%d): Spearman per-trial vs pooled MM rank = %.4f; Z = %.4f\n", t, nrow(x),
      cor(x$rank_MM_trial, pr, method = "spearman"), cor(x$rank_Z_trial, rank(x$rank_Z_pooled), method = "spearman")))
  x <- x[order(x$rank_MM_trial), ]
  cat("Top 3 (MM):", paste(x$genotype[1:3], collapse = "; "), "\n")
  cat("Largest rank moves (MM, within trial):\n")
  x$pooled_within <- rank(x$rank_MM_pooled)[order(order(x$rank_MM_trial))]
}
smp_export(res, "validation/smpryqi_per_trial.csv")
write.csv(s, "validation/per_trial_vs_pooled_ranks.csv", row.names = FALSE)
