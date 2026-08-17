\name{clock_catalog}
\alias{clock_catalog}
\alias{clock_info}
\title{Inspect the Versioned Clock Registry}
\description{Lists registered clocks and their applicability and implementation metadata.}
\usage{
clock_catalog(target = NULL)
clock_info(clock)
}
\arguments{
  \item{target}{Optional prediction-target filter.}
  \item{clock}{Clock identifier.}
}
\value{A data frame containing model, tissue, age, platform, engine and coverage metadata.}
