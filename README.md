# MethylOmni

MethylOmni provides one audited R interface for DNA methylation clocks. The input contract is the same for one clock and for the complete catalog: a numeric beta matrix with CpGs in rows and samples in columns. Every result includes sample-level probe QC, provenance, a `Compatibility_Index`, and explicit EAA/GAA computability fields.

The companion `MethylOmniData` package contains coefficient tables and model resources. Install it before the core package.

## Installation

### GitHub development repositories

The companion data repository is maintained at `hyu020/MethylOmniData`.

```r
install.packages("remotes")
remotes::install_github("hyu020/MethylOmniData")
remotes::install_github("hyu020/MethylOmni")
```

### Bioconductor (after acceptance)

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("MethylOmniData", "MethylOmni"))
```

The Haftorn five-CpG model uses the optional R package `mgcv`. The GP-age models use the optional `reticulate` plus Python `GPy` backend. These optional components never block installation or other clocks.

## Prepare the input

MethylOmni does not read IDAT files directly. Preprocess IDATs with a standard methylation workflow, then provide:

- `betaM`: numeric matrix/data frame; unique CpG row names, unique sample column names, beta values in `[0, 1]`.
- `chronAge`: named numeric vector in years, with names matching `colnames(betaM)`; NA is retained as unknown for the affected sample.
- `gestAge`: named numeric vector in weeks for gestational-age clocks.
- `sexVec`: optional named vector (`Male`/`Female`/NA) for clocks that require sex.
- `tissue` and `platform`: explicit labels used by the safety layer, for example `"whole blood"` and `"EPICv2"`.

Do not silently transpose the matrix, use M-values in place of beta values, or discard missing-probe QC.

## Core examples

```r
library(MethylOmni)

betaM <- readRDS("beta_matrix.rds")
pheno <- read.csv("sample_annotation.csv", stringsAsFactors = FALSE)
pheno <- pheno[match(colnames(betaM), pheno$sample_id), ]
stopifnot(!anyNA(pheno$sample_id))

age <- setNames(pheno$chronological_age_years, pheno$sample_id)
sex <- setNames(pheno$sex, pheno$sample_id)

fit <- compute_clocks(
  betaM,
  clockNames = "all",
  chronAge = age,
  sexVec = sex,
  tissue = "whole blood",
  platform = "EPICv2",
  missing_policy = "dwr",
  batch_size = 100, # recommended for large cohorts
  reorder_covariates = TRUE
)

fit@scores
fit@qc
fit@compatibility
fit@eaa
fit@provenance
```

`compute_clocks()` returns a `MethylOmniResult` object, so its components are
accessed with `@`. `compute_clock()` returns a single-clock list, whose
components are accessed with `$` (for example, `one$score` and `one$qc`).
For large cohorts, `batch_size` limits intermediate memory use while preserving
sample order. Cohort-level residual EAA/GAA is calculated after chunks are
recombined, not separately within each chunk.

The strictest option is `missing_policy = "strict"`; `"dwr"` applies only model-specific dynamic-weight-rescaling gates; `"row_mean"` is an explicit sensitivity option.

## Gestational and newly added clocks

```r
gest <- setNames(pheno$gestational_age_weeks, pheno$sample_id)

huvec <- compute_clock(
  betaM, "HUVEC_GA2023", tissue = "HUVEC", platform = "EPIC"
)

stable5 <- compute_clock(
  betaM, "Haftorn_stability5_2023", gestAge = gest,
  tissue = "cord blood", platform = "EPIC"
)

gp <- compute_clocks(
  betaM, c("GPAge10", "GPAge30", "GPAge71"), chronAge = age,
  tissue = "whole blood", platform = "EPIC"
)
gp@qc[, c("clock_id", "status")]
```

`HUVEC_GA2023` uses the exact author coefficient table. `Haftorn_stability5_2023` uses the exact author GAM and returns gestational weeks. GP-age scores are returned only when the optional GPy backend is available; otherwise the QC status is `OPTIONAL_GPY_BACKEND_UNAVAILABLE`.

## Reference-based missing-probe rescue

```r
reference_means <- readRDS("validated_probe_reference_means.rds")
imp <- reference_impute_beta(
  betaM, reference_means, clockNames = "all",
  max_impute_fraction = 0.25,
  reference_id = "external_reference_v1",
  reference_sample_ids = reference_sample_ids,
  reference_frozen_at = "2026-08-21"
)
write.csv(imp$audit, "reference_imputation_audit.csv", row.names = FALSE)
fit_imp <- compute_clocks(imp$betaM, "all", chronAge = age, sexVec = sex)
```

Always retain `imp$audit`. A rescued score is not equivalent to a directly measured score.

## Output interpretation

`MethylOmniResult` contains `scores`, `qc`, `compatibility`, `eaa`, `provenance`, `status`, and `call`. `compatibility` contains exactly one row for every sample-clock pair. Treat its traffic lights as part of the result contract: `ALERT` means the numeric value should not be reported as biologically valid, even if it is finite. The v0.3.0 rule-based `Compatibility_Index` is explicitly uncalibrated until the independent benchmark is complete; it is not a probability.

Use `compatibility_vocabularies()` to inspect accepted tissue and platform aliases. `EPIC` is the EPIC v1 alias; provide `EPICv2` or `GPL33022` explicitly for EPIC v2.

## Documentation and citation

See the full MethylOmni User Guide in the project release. Please cite the MethylOmni paper and the original publication for each clock used.

## License and model provenance

Core code is MIT-licensed. Model coefficients and third-party resources retain their upstream attribution and license notices in `MethylOmniData/inst/extdata/resource_manifest.csv`. Check redistribution status before making a public release or using a model commercially.
