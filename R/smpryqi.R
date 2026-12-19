# SMPRYQI: Standardized Multi-Pest Resistance, Yield and Quality Index.
# Implements the hierarchical framework supplied by D. Purushotama Rao.

# ---- standardisation helpers ------------------------------------------------

.check_spread <- function(x, name, what) {
  if (!is.finite(what) || what == 0)
    stop(sprintf("Zero spread in '%s': its standardised score is undefined (framework s.15). ", name),
         "Apply a prespecified rule before computing the index.", call. = FALSE)
}

#' Standardise one trait
#'
#' @param x Numeric vector of genotype means (the reference population).
#' @param direction "higher" (forward), "lower" (reverse) or "target".
#' @param method "z" or "mm" (min-max).
#' @param target Optimum value, required when \code{direction = "target"}.
#' @param name Trait name used in error messages.
#' @return Numeric vector of standardised scores; higher is always better.
#' @export
smp_standardise <- function(x, direction = c("higher", "lower", "target"),
                            method = c("z", "mm"), target = NULL, name = "trait") {
  direction <- match.arg(direction); method <- match.arg(method)
  if (anyNA(x)) stop(sprintf("Missing values in '%s'; do not replace with zero (framework s.15).", name),
                     call. = FALSE)
  if (direction == "target") {
    if (is.null(target)) stop("A predefined optimum 'target' is needed for a target trait.", call. = FALSE)
    dev <- abs(x - target)
    if (method == "z") {
      s <- stats::sd(x); .check_spread(x, name, s)
      return(-dev / s)
    }
    dmax <- max(dev)
    if (dmax == 0) return(rep(1, length(x)))   # all genotypes on target (s.8.3)
    return(1 - dev / dmax)
  }
  if (method == "z") {
    s <- stats::sd(x); .check_spread(x, name, s)
    z <- (x - mean(x)) / s
  } else {
    r <- max(x) - min(x); .check_spread(x, name, r)
    z <- (x - min(x)) / r
  }
  if (direction == "lower") {
    z <- if (method == "z") -z else 1 - z
  }
  z
}

#' Genotype means from replicated data
#'
#' Averages replicates within each entry. Replicates are never used as extra
#' genotypes for the standardisation parameters (framework s.2).
#'
#' @param data Long data frame, one row per plot.
#' @param entry Column identifying the entry (unique per tested genotype).
#' @param traits Character vector of trait columns to average.
#' @param keep Extra columns, constant within entry, to carry over (e.g. genotype label).
#' @return Data frame with one row per entry.
#' @export
smp_means <- function(data, entry = "entry", traits, keep = "genotype") {
  keep <- intersect(keep, names(data))
  m <- stats::aggregate(data[traits], by = data[entry], FUN = mean)
  if (length(keep)) {
    k <- data[!duplicated(data[[entry]]), c(entry, keep), drop = FALSE]
    m <- merge(k, m, by = entry, sort = FALSE)
  }
  m[order(m[[entry]]), , drop = FALSE]
}

# ---- main index -------------------------------------------------------------

#' Compute SMPRYQI (Z-score and min-max pathways)
#'
#' @param data Data frame of genotype means (one row per entry).
#' @param traits Named character vector mapping framework roles to column names:
#'   \code{esb, inb_inc, inb_int, si_inc, si_int, cy, ccs, fibre}.
#' @param fibre_target Predefined optimum fibre percentage (F*); default 12, the
#'   target adopted by the method's authors for conventional sugar processing.
#' @param w_pest Weight of SMPRI in the final index (default 0.5; yield-quality gets 1 - w_pest).
#' @param id Column(s) to carry into the output as identifiers.
#' @param trial Optional name of a column identifying the trial. When given, each
#'   trial is standardised against its own reference population (framework s.14)
#'   and ranks are within trial.
#' @return An object of class "smpryqi": a list with \code{scores} (all intermediate
#'   and final values, ranks and bands), \code{reference} (mean, SD, min, max per
#'   trait), \code{spearman} (Z vs MM rank agreement for SMPRI, YQI and SMPRYQI)
#'   and \code{settings}.
#' @export
smpryqi <- function(data,
                    traits = c(esb = "esb", inb_inc = "inb_inc", inb_int = "inb_int",
                               si_inc = "si_inc", si_int = "si_int",
                               cy = "cy", ccs = "ccs", fibre = "fibre"),
                    fibre_target = 12, w_pest = 0.5, id = c("entry", "genotype"),
                    trial = NULL) {
  if (!is.null(trial)) {
    if (!trial %in% names(data)) stop("Trial column '", trial, "' not found in data.")
    parts <- lapply(split(data, data[[trial]]), function(d)
      smpryqi(d, traits = traits, fibre_target = fibre_target, w_pest = w_pest,
              id = unique(c(trial, id))))
    sc <- do.call(rbind, lapply(parts, `[[`, "scores")); rownames(sc) <- NULL
    ref <- do.call(rbind, lapply(names(parts), function(k) cbind(trial = k, parts[[k]]$reference)))
    sp <- do.call(rbind, lapply(parts, `[[`, "spearman"))
    return(structure(list(scores = sc, reference = ref, spearman = sp,
                          settings = list(fibre_target = fibre_target, w_pest = w_pest,
                                          n = nrow(sc), trial = trial, traits = traits)),
                     class = "smpryqi"))
  }
  roles <- c("esb", "inb_inc", "inb_int", "si_inc", "si_int", "cy", "ccs", "fibre")
  if (!all(roles %in% names(traits))) stop("'traits' must name all of: ", paste(roles, collapse = ", "))
  miss <- setdiff(traits[roles], names(data))
  if (length(miss)) stop("Columns not found in data: ", paste(miss, collapse = ", "))
  if (!is.numeric(fibre_target) || length(fibre_target) != 1 || !is.finite(fibre_target))
    stop("'fibre_target' must be a single number (F*, framework s.8).")
  if (w_pest < 0 || w_pest > 1) stop("'w_pest' must lie in [0, 1].")
  id <- intersect(id, names(data))
  if ("genotype" %in% id && anyDuplicated(data$genotype))
    warning("Duplicated genotype labels: ",
            paste(unique(data$genotype[duplicated(data$genotype)]), collapse = "; "),
            ". Each row is treated as a separate entry in the reference population.", call. = FALSE)

  X <- lapply(traits[roles], function(v) as.numeric(data[[v]])); names(X) <- roles
  pests <- c("esb", "inb_inc", "inb_int", "si_inc", "si_int")
  out <- data[id]

  for (m in c("z", "mm")) {
    s <- lapply(pests, function(p) smp_standardise(X[[p]], "lower", m, name = traits[[p]]))
    names(s) <- pests
    for (p in pests) out[[paste0(p, "_", m)]] <- s[[p]]
    p_esb <- s$esb
    p_inb <- (s$inb_inc + s$inb_int) / 2
    p_si  <- (s$si_inc + s$si_int) / 2
    smpri <- (p_esb + p_inb + p_si) / 3
    cy  <- smp_standardise(X$cy, "higher", m, name = traits[["cy"]])
    ccs <- smp_standardise(X$ccs, "higher", m, name = traits[["ccs"]])
    fib <- smp_standardise(X$fibre, "target", m, target = fibre_target, name = traits[["fibre"]])
    yqi <- (cy + ccs + fib) / 3
    idx <- w_pest * smpri + (1 - w_pest) * yqi
    M <- toupper(m)
    out[[paste0("P_ESB_", M)]] <- p_esb
    out[[paste0("P_INB_", M)]] <- p_inb
    out[[paste0("P_SI_", M)]]  <- p_si
    out[[paste0("SMPRI_", M)]] <- smpri
    out[[paste0("cy_", m)]]    <- cy
    out[[paste0("ccs_", m)]]   <- ccs
    out[[paste0("fibre_", m)]] <- fib
    out[[paste0("YQI_", M)]]   <- yqi
    out[[paste0("SMPRYQI_", M)]] <- idx
    out[[paste0("rank_", M)]] <- rank(-idx, ties.method = "min")
  }
  out$band_MM <- cut(out$SMPRYQI_MM, c(-Inf, 0.2, 0.4, 0.6, 0.8, Inf),
                     labels = c("Lower", "Below average", "Intermediate",
                                "Above average", "Higher"), right = TRUE)

  ref <- data.frame(trait = unname(traits[roles]), role = roles,
                    mean = sapply(X, mean), sd = sapply(X, stats::sd),
                    min = sapply(X, min), max = sapply(X, max), row.names = NULL)
  sp <- c(SMPRI   = stats::cor(out$SMPRI_Z, out$SMPRI_MM, method = "spearman"),
          YQI     = stats::cor(out$YQI_Z, out$YQI_MM, method = "spearman"),
          SMPRYQI = stats::cor(out$SMPRYQI_Z, out$SMPRYQI_MM, method = "spearman"))
  structure(list(scores = out, reference = ref, spearman = sp,
                 settings = list(fibre_target = fibre_target, w_pest = w_pest,
                                 fibre_dmax = max(abs(X$fibre - fibre_target)),
                                 n = nrow(out), traits = traits)),
            class = "smpryqi")
}

#' @export
print.smpryqi <- function(x, top = 10, ...) {
  s <- x$scores
  cat(sprintf("SMPRYQI: %d entries, F* = %g, weights pest %.2f / yield-quality %.2f\n",
              x$settings$n, x$settings$fibre_target, x$settings$w_pest, 1 - x$settings$w_pest))
  if (is.matrix(x$spearman)) { cat("Spearman rho (Z vs MM) by trial:\n"); print(round(x$spearman, 4)); cat("\n") }
  else cat(sprintf("Spearman rho (Z vs MM): SMPRI %.4f | YQI %.4f | SMPRYQI %.4f\n\n",
              x$spearman[1], x$spearman[2], x$spearman[3]))
  cols <- intersect(c(x$settings$trial, "genotype", "SMPRI_Z", "YQI_Z", "SMPRYQI_Z", "rank_Z",
                      "SMPRI_MM", "YQI_MM", "SMPRYQI_MM", "rank_MM"), names(s))
  o <- if (is.null(x$settings$trial)) s[order(s$rank_MM), cols] else s[order(s[[x$settings$trial]], s$rank_MM), cols]
  print(utils::head(o, top), digits = 4, row.names = FALSE)
  invisible(x)
}

#' Weight sensitivity of the SMPRYQI ranking
#'
#' Recomputes the index over a grid of pest weights and reports Spearman
#' correlation with the baseline (0.5) ranking and the identity of the top entries.
#' @param x An "smpryqi" object.
#' @param w Grid of pest weights.
#' @param top Number of top entries to track.
#' @return Data frame, one row per weight and pathway.
#' @export
smp_sensitivity <- function(x, w = seq(0.3, 0.7, by = 0.1), top = 5) {
  s <- x$scores
  res <- lapply(c("Z", "MM"), function(M) {
    base <- s[[paste0("SMPRYQI_", M)]]
    btop <- order(-base)[seq_len(top)]
    do.call(rbind, lapply(w, function(wi) {
      idx <- wi * s[[paste0("SMPRI_", M)]] + (1 - wi) * s[[paste0("YQI_", M)]]
      data.frame(pathway = M, w_pest = wi,
                 rho_vs_baseline = stats::cor(idx, base, method = "spearman"),
                 top_overlap = length(intersect(order(-idx)[seq_len(top)], btop)))
    }))
  })
  do.call(rbind, res)
}

#' Export SMPRYQI results
#'
#' Writes the full score table, reference statistics and rank agreement.
#' A \code{.csv} path writes three CSV files (suffixes _scores, _reference,
#' _spearman); a \code{.xlsx} path writes one workbook with three sheets and
#' needs the writexl package.
#' @param x An "smpryqi" object.
#' @param file Output path ending in .csv or .xlsx.
#' @return The path(s) written, invisibly.
#' @export
smp_export <- function(x, file) {
  sp <- if (is.matrix(x$spearman)) data.frame(trial = rownames(x$spearman), x$spearman, row.names = NULL)
        else data.frame(index = names(x$spearman), spearman_rho = unname(x$spearman))
  sc <- x$scores; sc$band_MM <- as.character(sc$band_MM)
  if (grepl("\\.xlsx$", file, ignore.case = TRUE)) {
    if (!requireNamespace("writexl", quietly = TRUE))
      stop("Install the 'writexl' package to export to Excel, or use a .csv path.")
    writexl::write_xlsx(list(scores = sc, reference = x$reference, spearman = sp), file)
    return(invisible(file))
  }
  stem <- sub("\\.csv$", "", file, ignore.case = TRUE)
  out <- paste0(stem, c("_scores", "_reference", "_spearman"), ".csv")
  utils::write.csv(sc, out[1], row.names = FALSE)
  utils::write.csv(x$reference, out[2], row.names = FALSE)
  utils::write.csv(sp, out[3], row.names = FALSE)
  invisible(out)
}

#' Plot SMPRYQI results
#'
#' \code{type = "index"} draws a circular plot in the style of the MTSI plot in
#' the metan package: entries sit around a circle in rank order, the distance
#' from the centre is the index (higher is better), the selected entries are
#' drawn in red and the dashed circle marks the selection cut-off.
#' \code{type = "strengths"} shows, for the selected entries, the six component
#' scores (pest categories, cane yield, CCS yield, fibre), weighted as in the
#' index, as stacked bars: on the MM pathway each bar's length equals the
#' entry's SMPRYQI, so each entry's strengths and weaknesses are visible.
#' With per-trial results, one panel is drawn per trial.
#' @param x An "smpryqi" object.
#' @param type "index" or "strengths".
#' @param pathway "MM" (min-max, default) or "Z".
#' @param SI Selection intensity in percent: the top SI\% of entries are selected.
#' @param label Column used to label entries.
#' @param ... Further arguments passed to the plotting functions.
#' @return The selected entries, invisibly.
#' @export
plot.smpryqi <- function(x, type = c("index", "strengths"), pathway = c("MM", "Z"),
                         SI = 15, label = "genotype", ...) {
  type <- match.arg(type); pathway <- match.arg(pathway)
  if (!is.numeric(SI) || SI <= 0 || SI > 100) stop("'SI' must be a percentage in (0, 100].")
  s <- x$scores
  if (!label %in% names(s)) label <- names(s)[1]
  tr <- x$settings$trial
  groups <- if (is.null(tr)) list(all = s) else split(s, s[[tr]])
  if (length(groups) > 1) {
    op <- graphics::par(mfrow = c(1, length(groups))); on.exit(graphics::par(op))
  }
  sel <- lapply(names(groups), function(g) {
    d <- groups[[g]]
    ttl <- if (is.null(tr)) "SMPRYQI" else paste0("SMPRYQI: ", g)
    .smp_plot_one(d, type, pathway, SI, label, ttl, x$settings$w_pest, ...)
  })
  names(sel) <- names(groups)
  invisible(if (length(sel) == 1) sel[[1]] else sel)
}

.smp_plot_one <- function(d, type, pathway, SI, label, main, w, ...) {
  idx <- d[[paste0("SMPRYQI_", pathway)]]
  n <- length(idx); k <- max(1, round(n * SI / 100))
  o <- order(-idx); chosen <- o[seq_len(k)]
  lab <- as.character(d[[label]])
  rk <- integer(n); rk[o] <- seq_len(n)
  red <- "#C0392B"; ink <- "#2B2B2B"; soft <- "#8C8C8C"
  if (type == "index") {
    rng <- range(idx); pad <- 0.18 * diff(rng)
    r <- (idx - rng[1] + pad) / (diff(rng) + pad)          # worst entry kept off the centre
    aa <- numeric(n); aa[o] <- pi / 2 - 2 * pi * (seq_len(n) - 1) / n
    cut_r <- mean(c(r[o[k]], if (k < n) r[o[k + 1]] else r[o[k]]))
    cut_v <- rng[1] - pad + cut_r * (diff(rng) + pad)
    op <- graphics::par(mar = c(2.5, 1, 3.2, 1), xpd = NA, family = "sans")
    on.exit(graphics::par(op))
    graphics::plot(NA, xlim = c(-1.62, 1.62), ylim = c(-1.62, 1.62), asp = 1,
                   axes = FALSE, xlab = "", ylab = "", ...)
    graphics::title(main, adj = 0.5, font.main = 2, cex.main = 1.15, col.main = ink, line = 1.6)
    th <- seq(0, 2 * pi, length.out = 361)
    # selection zone: shaded annulus outside the cut-off
    graphics::polygon(c(cos(th), rev(cut_r * cos(th))), c(sin(th), rev(cut_r * sin(th))),
                      col = grDevices::adjustcolor(red, 0.07), border = NA)
    rings <- pretty(c(rng[1] - pad, rng[2]), 4)
    rings <- rings[rings > rng[1] - pad & rings <= rng[2]]
    for (v in rings) {
      rv <- (v - rng[1] + pad) / (diff(rng) + pad)
      graphics::lines(rv * cos(th), rv * sin(th), col = "grey88", lwd = 0.8)
      la <- pi / 2 + pi / n                                # between the last and first entry
      graphics::text(rv * cos(la), rv * sin(la), format(v), cex = 0.5, col = soft, adj = c(1.1, -0.3))
    }
    graphics::lines(cos(th), sin(th), col = "grey75", lwd = 0.8)
    graphics::lines(cut_r * cos(th), cut_r * sin(th), lty = 2, lwd = 1.3, col = red)
    pal <- grDevices::hcl.colors(100, "Blues 3", rev = TRUE)
    colp <- pal[pmax(1, ceiling(99 * (idx - rng[1]) / diff(rng)) + 1)]
    isel <- seq_len(n) %in% chosen
    graphics::segments(0, 0, r * cos(aa), r * sin(aa), col = ifelse(isel, grDevices::adjustcolor(red, 0.5), "grey90"),
                       lwd = ifelse(isel, 1.6, 0.8))
    graphics::points(r * cos(aa), r * sin(aa), pch = 21, bg = ifelse(isel, red, colp),
                     col = "white", lwd = 1.2, cex = ifelse(isel, 1.9, 1.35))
    graphics::text(r[isel] * cos(aa[isel]), r[isel] * sin(aa[isel]), rk[isel], cex = 0.5,
                   col = "white", font = 2)
    for (i in seq_len(n)) {                                  # srt takes one angle per call
      right <- cos(aa[i]) >= -1e-9
      graphics::text(1.07 * cos(aa[i]), 1.07 * sin(aa[i]), lab[i],
                     cex = if (isel[i]) 0.66 else 0.58, font = if (isel[i]) 2 else 1,
                     col = if (isel[i]) red else soft,
                     srt = (if (right) aa[i] else aa[i] + pi) * 180 / pi, adj = if (right) 0 else 1)
    }
    graphics::text(0, -cut_r - 0.06, sprintf("cut-off %.3f", cut_v), cex = 0.55, col = red)
    graphics::mtext(sprintf("%s pathway  |  selected: top %d of %d (SI %g%%)  |  farther out = higher index",
                            if (pathway == "MM") "Min-max" else "Z-score", k, n, SI),
                    side = 1, line = 0.6, cex = 0.62, col = soft)
  } else {
    m <- tolower(pathway)
    comp <- c(ESB = paste0("P_ESB_", pathway), INB = paste0("P_INB_", pathway),
              `Scale insect` = paste0("P_SI_", pathway), `Cane yield` = paste0("cy_", m),
              `CCS yield` = paste0("ccs_", m), Fibre = paste0("fibre_", m))
    M <- as.matrix(d[chosen, comp, drop = FALSE]); colnames(M) <- names(comp)
    if (pathway == "Z") M <- M - min(M)                    # shift so the bars stack from zero
    M <- sweep(M, 2, c(rep(w / 3, 3), rep((1 - w) / 3, 3)), `*`)  # weighted; MM bars sum to SMPRYQI
    cols <- c("#7F1D1D", "#C2410C", "#F59E0B", "#1E3A8A", "#2563EB", "#7DD3FC")
    tot <- rowSums(M); xmax <- max(tot) * 1.14
    labs <- sprintf("%s  #%d", lab[chosen], rk[chosen])
    op <- graphics::par(mar = c(7.2, max(4, 0.42 * max(nchar(labs)) + 1), 3.2, 1.2), family = "sans")
    on.exit(graphics::par(op))
    MM <- t(M[nrow(M):1, , drop = FALSE])
    bp <- graphics::barplot(MM, horiz = TRUE, names.arg = rev(labs), las = 1, col = cols,
                            border = "white", lwd = 1.2, space = 0.45, xlim = c(0, xmax),
                            axes = FALSE, cex.names = 0.72, ...)
    graphics::abline(v = pretty(c(0, xmax)), col = "grey92", lwd = 0.8)
    graphics::barplot(MM, horiz = TRUE, names.arg = rev(labs), las = 1, col = cols,
                      border = "white", lwd = 1.2, space = 0.45, xlim = c(0, xmax),
                      axes = FALSE, cex.names = 0.72, add = TRUE, ...)
    graphics::axis(1, at = pretty(c(0, xmax)), cex.axis = 0.75, col = soft, col.axis = ink, lwd = 0.8)
    if (pathway == "MM") graphics::abline(v = mean(idx) , lty = 3, col = soft)
    graphics::text(rev(tot) + 0.012 * xmax, bp, sprintf("%.3f", rev(tot)), adj = 0, cex = 0.68,
                   col = ink, font = 2, xpd = NA)
    graphics::title(main, font.main = 2, cex.main = 1.15, col.main = ink, line = 1.6)
    graphics::mtext(if (pathway == "MM") "Weighted contribution to SMPRYQI (bar = index; dotted line = trial mean)"
                    else "Weighted contribution (Z scores shifted to zero)",
                    side = 1, line = 2.3, cex = 0.66, col = ink)
    graphics::legend("bottom", inset = c(0, -0.47), xpd = NA, ncol = 2, bty = "n",
                     legend = c(sprintf("Pest resistance (SMPRI, w = %.2f): ESB, INB, Scale insect", w),
                                sprintf("Yield-quality (YQI, w = %.2f): Cane, CCS, Fibre", 1 - w)),
                     text.col = c(cols[1], cols[4]), cex = 0.62, text.font = 2)
    graphics::legend("bottom", inset = c(0, -0.36), xpd = NA, horiz = TRUE, bty = "n",
                     legend = colnames(M), fill = cols, border = "white", cex = 0.62)
  }
  d[chosen, intersect(c(label, paste0("SMPRYQI_", pathway), paste0("rank_", pathway)), names(d))]
}
