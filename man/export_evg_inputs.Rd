\name{export_evg_inputs}
\alias{export_evg_inputs}
\title{Export native scores and complete linear-clock inputs for EVG}
\usage{
export_evg_inputs(betaM,
  clockNames = c("Horvath2013", "Hannum2013", "PhenoAge2018", "SkinBlood2018", "PedBE2019"),
  exposure = NULL, covariates = NULL, clusters = NULL,
  reference_beta = NULL, out_dir = NULL,
  resource_dir = getOption("MethylOmni.resource_dir"),
  mode = c("both", "scores", "linear"), ...)
}
\arguments{
\item{betaM}{CpG-by-sample numeric beta matrix with unique identifiers.}
\item{clockNames}{Unique IDs from \code{clock_catalog()}.}
\item{exposure}{Numeric exposure vector, named by sample ID or positional.}
\item{covariates}{Numeric covariates with sample row names or positional rows.}
\item{clusters}{Family IDs, named by sample ID or positional.}
\item{reference_beta}{Independent reference for CABRP scoring.}
\item{out_dir}{New export directory for CSV matrices, masks and metadata.}
\item{resource_dir}{Optional coefficient resource directory.}
\item{mode}{\code{scores} supports nonlinear clocks; \code{linear} requires linear clocks;
\code{both} exports native scores and available linear weights.}
\item{...}{Additional arguments passed to \code{compute_clocks_v2()}.}
}
\value{A list with \code{scores}, \code{B}, \code{W}, \code{intercepts},
\code{missing_mask}, \code{platform_missing}, \code{clock_metadata}, exposure,
covariates, clusters and their IDs. B and W are NULL in scores-only mode.
W columns contain only linear clocks.}
\description{Matches named inputs to sample identifiers and retains required absent
probes as NA columns with original weights. Native scores may include imputation
or inverse links and need not equal B times W plus the intercept. The exported
probe basis is the union of requested linear-clock probes, not the whole epigenome.}
\details{Covariate row names, when supplied, must match sample IDs exactly.
Unspecified row names in a data frame are positional. Categorical covariates
must be explicitly encoded. The export directory must not already contain a
bundle. EVG 1.0.1 provides \code{read_methylomni_bundle()} for Python ingestion.}
