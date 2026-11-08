\name{export_evg_inputs}
\alias{export_evg_inputs}
\title{Export aligned methylation, clock weights, and score matrices for EVG analysis}
\usage{
export_evg_inputs(
  betaM,
  clockNames = c("Horvath2013", "Hannum2013", "PhenoAge2018", "SkinBlood2018", "PedBE2019"),
  exposure = NULL,
  covariates = NULL,
  clusters = NULL,
  reference_beta = NULL,
  out_dir = NULL,
  resource_dir = getOption("MethylOmni.resource_dir")
)
}
\arguments{
\item{betaM}{CpG-by-sample DNA methylation beta matrix (\code{P x N}).}
\item{clockNames}{Character vector of linear clock IDs to include in the weight and score matrices.}
\item{exposure}{Optional numeric exposure vector of length \code{N}.}
\item{covariates}{Optional numeric matrix or data frame of covariates (\code{N x q}).}
\item{clusters}{Optional vector of family or cluster identifiers of length \code{N}.}
\item{reference_beta}{Optional independent CpG-by-sample reference beta matrix for \code{compute_clocks_v2()}.}
\item{out_dir}{Optional directory path to write \code{B.csv}, \code{W.csv}, \code{scores.csv}, and \code{sample_metadata.csv}.}
\item{resource_dir}{Optional directory containing clock weight CSV files.}
}
\value{
A list with aligned matrices \code{B} (\code{N x P_common}), \code{W} (\code{P_common x K}),
\code{intercepts}, \code{scores} (\code{N x K}), \code{exposure}, \code{covariates},
\code{clusters}, \code{sample_ids}, \code{probe_ids}, and \code{clock_ids}.
}
\description{
Prepares a synchronized bundle of sample-by-probe methylation matrices (\code{B}),
probe-by-clock weight matrices (\code{W}), and sample-by-clock score matrices (\code{scores})
for downstream Exposure-Visibility Geometry (\code{evg}) subspace visibility analysis.
}
