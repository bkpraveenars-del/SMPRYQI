\name{smp_means}
\alias{smp_means}
\title{Genotype means from replicated plots}
\usage{smp_means(data, entry = "entry", traits, keep = "genotype")}
\arguments{
\item{data}{Long data frame, one row per plot.}
\item{entry}{Column that identifies each tested entry.}
\item{traits}{Trait columns to average.}
\item{keep}{Columns constant within entry to carry over.}
}
\value{Data frame, one row per entry.}
\description{Averages replicates so that replicates are not treated as extra genotypes when standardisation parameters are computed.}
\examples{head(smp_means(sugarcane_reps, "entry", c("esb", "cy")))}
