\name{compute_clock_v2}
\alias{compute_clock_v2}
\alias{compute_clocks_v2}
\alias{cabrp_clock_score}
\title{Reference-conditioned clock scoring with explicit CABRP uncertainty}
\usage{
compute_clock_v2(
  betaM,
  clock,
  reference_beta = NULL,
  ref_mean = NULL,
  ref_cov = NULL,
  resource_dir = getOption("MethylOmni.resource_dir"),
  ...
)

compute_clocks_v2(
  betaM,
  clockNames = "all",
  reference_beta = NULL,
  ...
)

cabrp_clock_score(
  beta_mat,
  weights,
  intercept = 0,
  ref_mean = NULL,
  ref_cov = NULL,
  ridge_lambda = 0.15,
  dwr_max_missing_weight = 0.15,
  dwr_max_missing_fraction = 0.20
)
}
\arguments{
\item{betaM, beta_mat}{CpG-by-sample DNA methylation beta matrix.}
\item{clock}{Clock identifier from \code{clock_catalog()}.}
\item{clockNames}{Character vector of clock IDs or \code{"all"}.}
\item{reference_beta}{Optional independent CpG-by-sample reference beta matrix.}
\item{ref_mean}{Optional named numeric vector of reference probe means.}
\item{ref_cov}{Optional numeric reference covariance matrix.}
\item{weights}{Named numeric vector of clock weights.}
\item{intercept}{Numeric clock intercept.}
\item{ridge_lambda}{Numeric diagonal shrinkage parameter.}
\item{dwr_max_missing_weight}{Maximum missing weight fraction for DWR retention.}
\item{dwr_max_missing_fraction}{Maximum missing probe fraction for DWR retention.}
\item{resource_dir}{Optional directory containing coefficient CSV files.}
\item{...}{Additional arguments passed to \code{compute_clock()}.}
}
\value{
\code{compute_clock_v2()} returns a clock result list augmented with \code{score_variance},
\code{native_score}, \code{cabrp_qc}, and \code{cabrp_diagnostics}.
\code{compute_clocks_v2()} returns a multi-clock list containing \code{scores}, \code{results},
and \code{failures}.
}
\description{
Computes DNA methylation clock scores using Covariance-Anchored Bayesian Ridge Projection (CABRP)
conditioned on an independent reference panel, propagating sample-specific missing-probe variance
through linear or Horvath inverse-link transformations.
}
