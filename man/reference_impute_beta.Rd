\name{reference_impute_beta}
\alias{reference_impute_beta}
\title{Reference-based missing-probe imputation with an audit trail}
\usage{
reference_impute_beta(betaM, reference, clockNames = "all",
  max_impute_fraction = 0.25, allow_above = FALSE, fill_sample_na = TRUE)
}
\arguments{
  \item{betaM}{Numeric CpG-by-sample beta matrix.}
  \item{reference}{Named numeric reference means or a two-column data frame.}
  \item{clockNames}{Clock identifiers or \code{"all"}.}
  \item{max_impute_fraction}{Maximum structurally absent fraction per clock.}
  \item{allow_above}{Permit research-only imputation above the boundary.}
  \item{fill_sample_na}{Also fill sporadic non-finite values from the reference.}
}
\value{A list containing the completed beta matrix, clock-level audit, and added probes.}
\description{Adds missing probes only when reference values and clock-specific policy permit it.}
