\name{compatibility_index}
\alias{compatibility_index}
\title{Calculate a Tissue, Age, Platform and Coverage Compatibility Index}
\description{Produces a transparent score and mandatory traffic-light warning state.}
\usage{
compatibility_index(clock, tissue = NULL, platform = NULL,
  chronAge = NULL, coverage = NA_real_)
}
\arguments{
  \item{clock}{Clock identifier.}
  \item{tissue}{Observed tissue.}
  \item{platform}{Observed platform.}
  \item{chronAge}{Chronological age vector.}
  \item{coverage}{Required-probe coverage.}
}
\value{One-row data frame containing Compatibility_Index, traffic light and alert reasons.}
