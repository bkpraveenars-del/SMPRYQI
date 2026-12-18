\name{smp_export}
\alias{smp_export}
\title{Export SMPRYQI results to CSV or Excel}
\usage{smp_export(x, file)}
\arguments{
\item{x}{An \code{smpryqi} object.}
\item{file}{Path ending in \code{.csv} (three CSV files: _scores, _reference, _spearman) or \code{.xlsx} (one workbook with three sheets; needs writexl).}
}
\value{The path(s) written, invisibly.}
\description{Writes every standardised score, pest-category score, SMPRI, YQI, final index, rank and band, plus the reference statistics and the Z vs min-max rank agreement.}
\examples{
m <- smp_means(sugarcane_reps, "entry",
               c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs"))
smp_export(smpryqi(m), file.path(tempdir(), "smpryqi.csv"))
}
