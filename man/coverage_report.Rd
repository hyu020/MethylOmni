\name{coverage_report}
\alias{coverage_report}
\title{Report Required-Probe Coverage}
\description{Compares input probes with the required coefficient set for one clock.}
\usage{coverage_report(betaM, clock, weights = NULL)}
\arguments{
  \item{betaM}{CpG-by-sample beta matrix.}
  \item{clock}{Clock identifier.}
  \item{weights}{Optional coefficient table.}
}
\value{A one-row coverage report.}
