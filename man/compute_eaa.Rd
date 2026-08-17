\name{compute_eaa}
\alias{compute_eaa}
\alias{compute_gaa}
\title{Compute Epigenetic or Gestational Age Acceleration}
\description{Computes differences and cohort-residual age-acceleration measures with aligned samples.}
\usage{
compute_eaa(clockAge, chronAge, cellCounts = NULL,
  method = c("DeltaAge", "ResidualEAA", "IEAA", "EEAA"),
  extrinsicAge = NULL, reorder_covariates = FALSE, clock_id = NA_character_)

compute_gaa(clockAge, gestAge, residual = TRUE,
  reorder_covariates = FALSE, clock_id = NA_character_)
}
\arguments{
  \item{clockAge}{Numeric DNAm age vector named by sample.}
  \item{chronAge}{Numeric chronological age vector aligned to samples.}
  \item{cellCounts}{Optional sample-by-cell-type matrix for IEAA.}
  \item{method}{Requested EAA measures.}
  \item{extrinsicAge}{Declared extrinsic age index used for EEAA residualization.}
  \item{reorder_covariates}{Whether named inputs may be reordered by sample ID.}
  \item{clock_id}{Optional clock label in the result.}
  \item{gestAge}{Observed gestational age in weeks.}
  \item{residual}{Whether residual GAA is returned.}
}
\value{A sample-level data frame. Residual measures are cohort fitted and are
explicitly distinguished from simple age differences.}
