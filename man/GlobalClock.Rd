\name{GlobalClock}
\alias{GlobalClock}
\alias{GlobalClock160}
\alias{GlobalClock12}
\title{GlobalClock DNA Methylation Age Models}
\description{GlobalClock160 and GlobalClock12 predict age in years from 160 and 12 CpG beta values, respectively. Both use fixed coefficients on the original beta scale. The models share five CpGs.}
\details{
Use \code{compute_clock()} or \code{compute_clocks()} with the identifiers \code{GlobalClock160} or \code{GlobalClock12}. The companion MethylOmniData package supplies coefficients and training medians.

The default \code{strict} policy requires all model probes. The \code{training_median} policy uses fixed training medians if at least 80 percent of probes and 90 percent of absolute coefficient weight are observed. Other missing-value policies are unsupported for these models.

Supplying chronological age returns DeltaAge, predicted age minus actual age, and ResidualEAA, the cohort residual of predicted age regressed on chronological age. ResidualEAA requires at least three complete pairs with varying ages. Missing age does not prevent age prediction. Cell-adjusted IEAA requires cell counts through \code{compute_eaa()}; EEAA requires a specified extrinsic-age index.

The development age ranges are 18 to 101 years for GlobalClock160 and 18.09 to 101 years for GlobalClock12, using blood methylation measurements on 450K, EPIC v1 and EPIC v2 arrays. Input suitability and biological interpretation should be assessed for each study.
}
\seealso{\code{\link{compute_clock}}, \code{\link{compute_eaa}}, \code{\link{load_clock_weights}}}
\examples{
if (requireNamespace("MethylOmniData", quietly = TRUE) &&
    utils::packageVersion("MethylOmniData") >= "0.4.0") {
  w <- load_clock_weights("GlobalClock12")
  probes <- w$probe[w$probe != "(Intercept)"]
  beta <- matrix(0.5, length(probes), 3,
    dimnames = list(probes, c("S1", "S2", "S3")))
  fit <- compute_clock(beta, "GlobalClock12", chronAge = c(S1 = 30, S2 = 50, S3 = 70))
  fit$eaa[, c("sample_id", "DeltaAge", "ResidualEAA")]
}
}
