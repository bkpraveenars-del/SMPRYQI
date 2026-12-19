library(smpryqi)
tr <- c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs")
d45 <- read.csv(system.file("extdata", "sugarcane_raw45_long_original.csv", package = "smpryqi"), check.names = FALSE)
m <- smp_means(d45, "entry", tr)
res <- suppressWarnings(smpryqi(m, fibre_target = 12))
s <- res$scores
# Values published in the supplied worked example (rounded to 4 dp)
stopifnot(abs(s$SMPRYQI_Z[1] - (-0.5354)) < 5e-5, abs(s$SMPRYQI_MM[1] - 0.4430) < 5e-5)
stopifnot(s$genotype[s$rank_Z == 1] == "CoA 20321", s$genotype[s$rank_MM == 1] == "CoA 20321")
stopifnot(abs(res$spearman[["SMPRYQI"]] - 0.9946) < 5e-5)
# Min-max index must be bounded
stopifnot(all(s$SMPRYQI_MM >= 0 & s$SMPRYQI_MM <= 1))
# Guards
stopifnot(inherits(try(smpryqi(m, fibre_target = "12"), silent = TRUE), "try-error"))  # bad target
stopifnot(identical(smpryqi(m)$scores, res$scores))  # default F* = 12
f <- smp_export(res, file.path(tempdir(), "out.csv")); stopifnot(all(file.exists(f)))
m0 <- m; m0$esb <- 5
stopifnot(inherits(try(smpryqi(m0, fibre_target = 12), silent = TRUE), "try-error"))  # zero spread
m1 <- m; m1$cy[3] <- NA
stopifnot(inherits(try(smpryqi(m1, fibre_target = 12), silent = TRUE), "try-error"))  # missing value
# Per-trial standardisation: each trial gets its own reference statistics
m2 <- smp_means(sugarcane_reps, "entry", tr); m2$trial <- ifelse(m2$entry <= 18, "T1", "T2")
rt <- smpryqi(m2, trial = "trial")
stopifnot(nrow(rt$scores) == 39, all(tapply(rt$scores$rank_MM, rt$scores$trial, max) == c(18, 21)))
stopifnot(all.equal(rt$scores$SMPRYQI_MM[rt$scores$trial == "T2"], smpryqi(m2[m2$trial == "T2", ])$scores$SMPRYQI_MM))

## plot method (v0.4.0)
pdf(NULL)
sel <- plot(res39 <- smpryqi(smp_means(sugarcane_reps, "entry",
          c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs"))), SI = 15)
stopifnot(nrow(sel) == round(39 * 0.15), sel$rank_MM[1] == 1)
sel2 <- plot(res39, type = "strengths", pathway = "Z")
stopifnot(nrow(sel2) == 6)
st <- plot(rt)                                  # one panel per trial
stopifnot(length(st) == 2, nrow(st$T1) == 3, nrow(st$T2) == 3)
dev.off()
