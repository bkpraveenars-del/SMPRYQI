\name{smp_standardise}
\alias{smp_standardise}
\title{Direction-adjusted standardisation of one trait}
\usage{smp_standardise(x, direction = c("higher", "lower", "target"),
                method = c("z", "mm"), target = NULL, name = "trait")}
\arguments{
\item{x}{Genotype means.}
\item{direction}{\code{"higher"}, \code{"lower"} or \code{"target"}.}
\item{method}{\code{"z"} (sample SD) or \code{"mm"} (min-max).}
\item{target}{Optimum value for \code{direction = "target"}.}
\item{name}{Trait name for messages.}
}
\value{Scores where higher is always more favourable. Target Z-scores are
\code{-|x - target| / sd(x)}; target min-max scores are \code{1 - |x - target| / max|x - target|}.}
\description{Implements framework sections 3, 6, 7 and 8.}
\examples{smp_standardise(c(10, 20, 30), "lower", "mm")}
