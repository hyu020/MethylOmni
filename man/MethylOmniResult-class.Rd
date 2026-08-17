\name{MethylOmniResult-class}
\alias{MethylOmniResult-class}
\alias{show,MethylOmniResult-method}
\title{MethylOmni Multi-Clock Result}
\description{S4 container holding sample-by-clock scores and the paired QC,
compatibility, EAA and provenance tables.}
\section{Slots}{
\describe{
  \item{scores}{Sample-by-clock data frame.}
  \item{qc}{Long-format sample and clock QC.}
  \item{compatibility}{Compatibility_Index results.}
  \item{eaa}{Age-acceleration outputs.}
  \item{provenance}{Model and resource provenance.}
  \item{status}{Run status.}
  \item{call}{Matched call.}
}}
