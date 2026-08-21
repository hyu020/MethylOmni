\name{compatibility_index}
\alias{compatibility_index}
\title{Calculate a Sample-Level Tissue, Age, Platform and Coverage Compatibility Index}
\description{Produces one row per sample and clock with a transparent rule-based score,
mandatory traffic-light state, explicit reason codes and model provenance. The v0.3.0
rule score was externally evaluated in M6 but did not outperform a simple coverage gate;
it is therefore explicitly not a calibrated probability of biological validity. Traffic
states are \code{GREEN}, \code{YELLOW}, \code{RED}, and \code{UNVERIFIED}.}
\usage{
compatibility_index(clock, tissue = NULL, platform = NULL,
  chronAge = NULL, coverage = NA_real_, sample_ids = NULL,
  gestAge = NULL, sample_coverage = NA_real_,
  effective_weight_coverage = NA_real_, qc_status = NA_character_,
  rescue_method = NA_character_, n_imputed = NA_integer_,
  score = NA_real_, validation_tier = "UNASSIGNED_M2",
  model_version = NA_character_, resource_hash = NA_character_,
  reorder_context = FALSE)
}
\arguments{
  \item{clock}{Clock identifier.}
  \item{tissue}{Observed tissue; length one or one value per sample.}
  \item{platform}{Observed platform; length one or one value per sample. EPIC v1 and EPIC v2 are distinct.}
  \item{chronAge}{Chronological age in years.}
  \item{coverage}{Backward-compatible structural required-probe coverage.}
  \item{sample_ids}{Explicit unique sample identifiers.}
  \item{gestAge}{Gestational age in weeks for gestational-age clocks.}
  \item{sample_coverage}{Per-sample finite required-probe coverage.}
  \item{effective_weight_coverage}{Per-sample effective-weight coverage.}
  \item{qc_status}{Per-sample clock QC state.}
  \item{rescue_method}{Per-sample missing-probe rescue method.}
  \item{n_imputed}{Number of imputed or rescued probes per sample.}
  \item{score}{Optional per-sample clock score.}
  \item{validation_tier}{Scientific validation tier.}
  \item{model_version}{Model or package version.}
  \item{resource_hash}{Model-resource checksum.}
  \item{reorder_context}{Whether named context vectors may be reordered to sample_ids.}
}
\value{A sample-by-clock data frame containing Compatibility_Index, traffic light,
component scores, hard-fail state, warning codes and provenance.}
