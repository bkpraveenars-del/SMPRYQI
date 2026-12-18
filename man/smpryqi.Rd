\name{smpryqi}
\alias{smpryqi}
\alias{print.smpryqi}
\title{Standardized Multi-Pest Resistance, Yield and Quality Index}
\description{
Computes SMPRYQI by both the Z-score and the min-max pathway. Five pest traits
(lower is better) are reverse-standardised and averaged within pest (ESB; INB
incidence and intensity; scale insect incidence and intensity) into SMPRI.
Cane yield and CCS yield (higher is better) are forward-standardised and fibre is
scored by distance from a predefined optimum; these three are averaged into YQI.
The final index is \code{w_pest * SMPRI + (1 - w_pest) * YQI}.
}
\usage{
smpryqi(data, traits = c(esb = "esb", inb_inc = "inb_inc", inb_int = "inb_int",
        si_inc = "si_inc", si_int = "si_int", cy = "cy", ccs = "ccs", fibre = "fibre"),
        fibre_target = 12, w_pest = 0.5, id = c("entry", "genotype"),
        trial = NULL)
\method{print}{smpryqi}(x, top = 10, ...)
}
\arguments{
\item{data}{Data frame of genotype means, one row per entry (the reference population).}
\item{traits}{Named character vector mapping the eight framework roles to columns of \code{data}.}
\item{fibre_target}{Predefined optimum fibre percentage (F*). Default 12; set another value for other studies.}
\item{w_pest}{Weight of SMPRI in the final index; default 0.5.}
\item{id}{Identifier columns copied to the output.}
\item{trial}{Optional column naming the trial. Each trial is then standardised against its own reference population (framework s.14); ranks, reference statistics and Spearman agreement are per trial.}
\item{x}{An \code{smpryqi} object.}
\item{top}{Number of entries to print.}
\item{...}{Unused.}
}
\value{A list of class \code{smpryqi}: \code{scores} (every standardised score,
pest-category score, SMPRI, YQI, final index, rank and descriptive band, for both
pathways), \code{reference} (mean, sample SD, min and max of each trait),
\code{spearman} (Z vs min-max rank agreement for SMPRI, YQI and SMPRYQI) and
\code{settings}.}
\details{Zero spread in a trait, missing values and a missing fibre target stop
the calculation with a message, as the framework requires. Duplicated genotype
labels give a warning; each row is still treated as a separate entry. Ties are
ranked with \code{ties.method = "min"}.}
\examples{
m <- smp_means(sugarcane_reps, "entry",
               c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs"))
res <- smpryqi(m)                     # F* = 12 by default
res14 <- smpryqi(m, fibre_target = 13)  # another optimum
res
head(res$scores)
}
