methods::setClass(
  "MethylOmniResult",
  slots = c(
    scores = "data.frame",
    qc = "data.frame",
    compatibility = "data.frame",
    eaa = "data.frame",
    provenance = "data.frame",
    status = "character",
    call = "call"
  )
)

methods::setMethod("show", "MethylOmniResult", function(object) {
  cat("MethylOmniResult\n")
  cat("  samples:", nrow(object@scores), "\n")
  cat("  clocks :", max(0L, ncol(object@scores) - 1L), "\n")
  if (nrow(object@qc)) print(table(object@qc$status, useNA = "ifany"))
})

