\name{reference_impute_beta}
\alias{reference_impute_beta}
\title{Reference-Based Missing-Probe Imputation with Leakage Protection}
\usage{
reference_impute_beta(betaM, reference, clockNames = "all",
  max_impute_fraction = 0.25, allow_above = FALSE,
  fill_sample_na = TRUE, reference_id = "user_supplied_reference",
  reference_sample_ids = NULL, reference_frozen_at = NA_character_)
}
\arguments{
  \item{betaM}{Numeric CpG-by-sample beta matrix.}
  \item{reference}{Named numeric reference means or a two-column data frame.}
  \item{clockNames}{Clock identifiers or \code{"all"}.}
  \item{max_impute_fraction}{Maximum structurally absent fraction per clock.}
  \item{allow_above}{Permit explicitly labelled research-only imputation above the boundary.}
  \item{fill_sample_na}{Also fill sporadic non-finite required-probe values from the reference.}
  \item{reference_id}{Stable identifier for the frozen reference source.}
  \item{reference_sample_ids}{Optional IDs used to construct the reference. Any overlap with target samples stops execution.}
  \item{reference_frozen_at}{Optional reference version or freeze date.}
}
\value{A list containing the completed beta matrix, clock-level audit, added probes,
sample/probe filled-value audit and reference provenance.}
\description{Adds missing required probes only when reference values and clock-specific
policy permit it. Declared reference-target sample overlap is rejected; omission of
reference sample IDs is explicitly labelled unverified.}
