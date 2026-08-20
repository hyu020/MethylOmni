\name{compute_eaa}
\alias{compute_eaa}
\alias{compute_gaa}
\title{Compute Epigenetic or Gestational Age Acceleration with Explicit Computability States}
\description{Computes simple differences and cohort-residual acceleration measures while
reporting a sample-level status for every requested output. IEAA and EEAA are not implied
when cell-count or declared extrinsic-age inputs are absent.}
\usage{
compute_eaa(clockAge, chronAge, cellCounts = NULL,
  method = c("DeltaAge", "ResidualEAA", "IEAA", "EEAA"),
  extrinsicAge = NULL, reorder_covariates = FALSE,
  clock_id = NA_character_)

compute_gaa(clockAge, gestAge, residual = TRUE,
  reorder_covariates = FALSE, clock_id = NA_character_)
}
\arguments{
  \item{clockAge}{Numeric DNAm age vector, preferably named by sample. NA values are retained as not computable.}
  \item{chronAge}{Numeric chronological age vector aligned to samples.}
  \item{cellCounts}{Optional sample-by-cell-type matrix required for IEAA.}
  \item{method}{Requested EAA measures.}
  \item{extrinsicAge}{Declared extrinsic age index required for EEAA.}
  \item{reorder_covariates}{Whether named inputs may be reordered by sample ID.}
  \item{clock_id}{Optional clock label in the result.}
  \item{gestAge}{Observed gestational age in weeks.}
  \item{residual}{Whether residual GAA is requested.}
}
\value{A sample-level data frame containing measures and corresponding status columns.
Residual measures are cohort fitted and distinguished from simple differences.}
