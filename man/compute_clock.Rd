\name{compute_clock}
\alias{compute_clock}
\alias{compute_clocks}
\alias{epiMarker}
\title{Compute One or Multiple DNA Methylation Clocks}
\usage{
compute_clock(betaM, clock, chronAge = NULL, sexVec = NULL, gestAge = NULL,
  tissue = NULL, platform = NULL, missing_policy = c("strict", "dwr", "row_mean", "training_median"),
  reorder_covariates = FALSE, resource_dir = getOption("MethylOmni.resource_dir"),
  return_eaa = TRUE, ...)

compute_clocks(betaM, clockNames = "all", chronAge = NULL, sexVec = NULL,
  gestAge = NULL, tissue = NULL, platform = NULL,
  missing_policy = c("strict", "dwr", "row_mean", "training_median"),
  reorder_covariates = FALSE, resource_dir = getOption("MethylOmni.resource_dir"),
  return_eaa = TRUE, batch_size = NULL, ...)

epiMarker(betaM, clockNames = "all", chronAge = NULL, sexVec = NULL,
  minCoverage = 0.5, verbose = TRUE, ...)
}
\arguments{
  \item{betaM}{Numeric beta-value matrix with CpG probes in rows and samples in columns.}
  \item{clock}{One clock identifier returned by \code{clock_catalog()}.}
  \item{clockNames}{Clock identifiers or \code{"all"}.}
  \item{chronAge}{Numeric chronological age vector, preferably named by sample. NA is retained as unknown context.}
  \item{sexVec}{Character/factor vector containing \code{Male}, \code{Female}, or NA. Covariate-dependent clocks fail only affected samples.}
  \item{gestAge}{Numeric gestational-age vector in weeks.}
  \item{tissue}{Observed tissue label of length one or one value per sample.}
  \item{platform}{Observed array platform of length one or one value per sample; EPIC v1 and EPIC v2 are distinct.}
  \item{missing_policy}{The missing-probe policy. GlobalClock supports strict complete-probe scoring and training_median. The latter requires at least 80 percent probe coverage and 90 percent absolute-coefficient-weight coverage and uses the model training medians. Other models retain their existing strict, dwr and row_mean policies. Unsupported combinations return an explicit per-model status.}
  \item{reorder_covariates}{Whether named covariates may be reordered to sample columns.}
  \item{resource_dir}{Optional directory containing coefficient CSV files.}
  \item{return_eaa}{Whether eligible age-acceleration outputs are returned.}
  \item{batch_size}{Optional positive number of samples processed per chunk.
  Chunk outputs retain original sample order, and cohort-level EAA/GAA
  residuals are calculated after all chunks are recombined.}
  \item{minCoverage}{Minimum required-probe coverage. Clocks below this
  threshold are removed consistently from scores, QC, compatibility,
  provenance, and EAA outputs.}
  \item{verbose}{Whether the alias reports progress.}
  \item{...}{Model-specific options reserved for future engines.}
}
\value{\code{compute_clock()} returns a list with score, sample-level QC and compatibility,
provenance and optional EAA. \code{compute_clocks()} and \code{epiMarker()}
return a \code{MethylOmniResult}.}
\description{The public input convention matches OmniAgeR: CpG-by-sample beta
matrix and sample-aligned chronological age and sex vectors.}
\examples{
if (requireNamespace("MethylOmniData", quietly = TRUE)) {
  w <- load_clock_weights("Horvath2013")
  probes <- setdiff(w$probe, "(Intercept)")
  beta <- matrix(0.5, nrow = length(probes), ncol = 2,
                 dimnames = list(probes, c("S1", "S2")))
  age <- c(S1 = 40, S2 = 55)
  result <- compute_clock(beta, "Horvath2013", chronAge = age)
  result$qc
}
}

\details{GlobalClock160 and GlobalClock12 return ages in years. Supplying chronAge also returns DeltaAge and cohort-fitted ResidualEAA. See \link{GlobalClock} for model descriptions and \link{compute_eaa} for acceleration definitions.}
