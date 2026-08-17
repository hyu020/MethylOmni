\name{deconvolve_cells}
\alias{deconvolve_cells}
\title{Reference-Based Cell Composition Deconvolution}
\description{Fits nonnegative sum-to-one cell proportions from a tissue-specific reference.}
\usage{
deconvolve_cells(betaM, reference_id = "auto", tissue = NULL,
  reference_matrix = NULL, min_coverage = 0.8, maxit = 1000L)
}
\arguments{
  \item{betaM}{CpG-by-sample beta matrix.}
  \item{reference_id}{Bundled adult blood, cord blood or placenta reference, or \code{auto}.}
  \item{tissue}{Tissue used for automatic selection.}
  \item{reference_matrix}{Optional CpG-by-cell-type reference matrix.}
  \item{min_coverage}{Probe-coverage warning threshold.}
  \item{maxit}{Maximum projected-gradient iterations.}
}
\value{A list with nonnegative sum-to-one proportions, QC and provenance.}
