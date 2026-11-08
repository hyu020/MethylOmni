# MethylOmni 0.4.0.9000

- Added reference-conditioned Covariance-Anchored Bayesian Ridge Projection scoring (`compute_clock_v2()`, `compute_clocks_v2()`, `cabrp_clock_score()`) with sample-specific conditional variance propagation.
- Added `export_evg_inputs()` to export synchronized methylation (`B`), clock weight (`W`), and clock score matrices for Exposure-Visibility Geometry (`EVG`) analysis.
- Updated package vignette and documentation for integration with `DEVCLOCK` and `EVG`.

# MethylOmni 0.4.0

- Added GlobalClock160 and GlobalClock12 with fixed original-beta coefficients and training medians.
- Added GlobalClock training-median imputation with 80% probe and 90% absolute-weight coverage requirements.
- Added age-acceleration examples and linked GlobalClock to the existing DeltaAge and ResidualEAA functions.
- Added model-level unsupported-policy states and explicit scoring context for automatic age-acceleration results.
- Updated installation instructions, model information and the user guide.

# MethylOmni 0.2.2.9000

- Corrected fixed-denominator EpiTOC scoring and made rescue modes explicit.
- Corrected DNAmFitAge dependencies and required-probe accounting.
- Added sample-level failure states for non-finite input and deconvolution.
- Enforced `epiMarker()` coverage filtering and restricted reference imputation
  to clock-required probes.
- Added resource caching, regression tests, provenance notices, and a vignette.
# MethylOmni 0.3.0

- Assigned explicit scientific validation tiers to all 69 registered clocks.
  Tier A requires independent authoritative-output equivalence, Tier C marks a
  versioned computable implementation awaiting such equivalence, and Tier D
  marks an optional backend not executed in the frozen validation environment.
  These tiers describe implementation evidence, not biological fitness.
- Corrected the evidence-state presentation: 16 linear clocks have completed
  internal direct-formula equivalence tests, while 47 computable clocks remain
  explicitly pending authoritative-output equivalence.
- Compatibility output is now one row per sample and clock, with controlled
  tissue/platform vocabularies, explicit EPIC v1/v2 distinction, per-sample age
  range checks, coverage/EWC, QC, rescue, provenance and warning codes.
- The current Compatibility Index is explicitly labelled rule-based and
  uncalibrated until the independent M6 benchmark is complete.
- Reference imputation records a frozen-reference identity and rejects any
  declared reference/target sample-ID overlap.
- EAA and GAA outputs now include sample-level computability states; IEAA and
  EEAA are never implied when their required cell-count or extrinsic-age inputs
  are absent.
- Partial missing age or sex context is preserved as unknown and only blocks
  samples whose selected clock requires that covariate.
