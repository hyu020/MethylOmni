\name{load_clock_weights}
\alias{load_clock_weights}
\title{Load a Versioned Clock Coefficient Table}
\description{Resolves coefficient resources from a user directory or MethylOmniData.}
\usage{load_clock_weights(clock, resource_dir = getOption("MethylOmni.resource_dir"))}
\arguments{
  \item{clock}{Clock identifier.}
  \item{resource_dir}{Optional local coefficient directory.}
}
\value{A coefficient data frame.}
\examples{
if (requireNamespace("MethylOmniData", quietly = TRUE)) {
  head(load_clock_weights("Horvath2013"))
}
}
