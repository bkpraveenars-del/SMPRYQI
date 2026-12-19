\name{plot.smpryqi}
\alias{plot.smpryqi}
\title{Plot SMPRYQI results}
\description{
Two graphical summaries of an \code{smpryqi} result. \code{type = "index"}
draws a circular plot in the style of the MTSI plot of the metan package:
entries sit around a circle in rank order, the distance from the centre is
the index (farther out is better), the selected entries are drawn in red and
the dashed circle marks the selection cut-off. \code{type = "strengths"}
shows the selected entries' six component scores (ESB, INB and scale insect
categories, cane yield, CCS yield and fibre), weighted as in the index, as
stacked bars; on the MM pathway each bar's length equals the entry's SMPRYQI.
With per-trial results, one panel is drawn per trial.
}
\usage{
\method{plot}{smpryqi}(x, type = c("index", "strengths"), pathway = c("MM", "Z"),
     SI = 15, label = "genotype", ...)
}
\arguments{
  \item{x}{An object of class \code{"smpryqi"}.}
  \item{type}{\code{"index"} or \code{"strengths"}.}
  \item{pathway}{\code{"MM"} (min-max, default) or \code{"Z"}.}
  \item{SI}{Selection intensity in percent: the top \code{SI}\% of entries are selected.}
  \item{label}{Column used to label entries.}
  \item{\dots}{Further arguments passed to the plotting functions.}
}
\value{The selected entries (label, index and rank), invisibly; a list per trial for per-trial results.}
\seealso{\code{\link{smpryqi}}}
\examples{
m <- smp_means(sugarcane_reps, "entry",
               c("esb","inb_inc","inb_int","si_inc","si_int","fibre","cy","ccs"))
res <- smpryqi(m)
plot(res)                       # circular index plot, top 15\% in red
plot(res, type = "strengths")   # component profile of the selected entries
}
