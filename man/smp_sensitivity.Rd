\name{smp_sensitivity}
\alias{smp_sensitivity}
\title{Sensitivity of the ranking to the pest / yield-quality weight}
\usage{smp_sensitivity(x, w = seq(0.3, 0.7, by = 0.1), top = 5)}
\arguments{
\item{x}{An \code{smpryqi} object.}
\item{w}{Pest weights to try.}
\item{top}{Size of the top set to compare.}
}
\value{Data frame with Spearman correlation against the baseline ranking and the overlap of the top entries, per pathway and weight.}
\description{Framework sections 15 and 18 ask for robustness to the a priori 50:50 weighting; this gives a first check.}
\examples{
m <- smp_means(sugarcane_reps, "entry",
               c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs"))
smp_sensitivity(smpryqi(m, fibre_target = 12))
}
