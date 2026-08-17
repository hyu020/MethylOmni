\name{audit_input}
\alias{audit_input}
\title{Audit a DNA Methylation Beta Matrix}
\description{Validates orientation, identifiers, beta-value range and missingness.}
\usage{audit_input(betaM, platform = NULL)}
\arguments{
  \item{betaM}{Numeric matrix with CpGs in rows and samples in columns.}
  \item{platform}{Optional platform label.}
}
\value{A one-row input-QC data frame.}
