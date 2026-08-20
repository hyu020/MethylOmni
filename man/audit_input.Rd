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
\examples{
beta <- matrix(c(0.2, 0.8), ncol = 1,
               dimnames = list(c("cg00000029", "cg00000108"), "S1"))
audit_input(beta, platform = "EPICv2")
}
