# MethylOmni

MethylOmni is an R package for calculating DNA methylation clocks and age acceleration from CpG-by-sample beta matrices. Version 0.4.1 includes 71 models, including **GlobalClock160** and **GlobalClock12**, alongside reference-conditioned Covariance-Anchored Bayesian Ridge Projection (`compute_clock_v2()`, `compute_clocks_v2()`) and direct input export (`export_evg_inputs()`) for the companion [DEVCLOCK](https://github.com/hyu020/DEVCLOCK) and [EVG](https://github.com/hyu020/EVG) packages. Results include predicted values, sample-specific missing-probe variance, probe coverage, missing-data methods, model information and age-acceleration measures.

Model coefficients and reference data are supplied by the companion [MethylOmniData](https://github.com/hyu020/MethylOmniData) package.

## Installation

Install the data package first:

```r
install.packages("remotes")
remotes::install_github("hyu020/MethylOmniData", ref = "v0.4.0")
remotes::install_github("hyu020/MethylOmni", ref = "v0.4.1")
```

The current version is also available from the default branches by omitting `ref`. Access to a private repository requires an authorised GitHub account.

## GlobalClock: age and age acceleration

The following runnable example creates synthetic beta values and example ages. Replace these with your own methylation matrix and sample ages for analysis.

```r
library(MethylOmni)

ids <- c("GlobalClock160", "GlobalClock12")
probes <- unique(unlist(lapply(ids, function(id) {
  w <- load_clock_weights(id)
  w$probe[w$probe != "(Intercept)"]
})))
set.seed(4010)
betaM <- matrix(runif(length(probes) * 8, .1, .9),
  nrow = length(probes), dimnames = list(probes, paste0("S", 1:8)))
chronAge <- setNames(c(25, 32, 39, 46, 53, 60, 67, 74), colnames(betaM))

fit <- compute_clocks(
  betaM, clockNames = ids, chronAge = chronAge,
  tissue = "whole blood", platform = "EPICv2",
  missing_policy = "strict"
)
fit@scores
fit@eaa[, c("sample_id", "clock_id", "DeltaAge", "ResidualEAA")]
```

`DeltaAge` is predicted age minus chronological age, in years. `ResidualEAA` is the residual from regressing predicted age on chronological age within the supplied cohort. A single sample can have a DeltaAge; a cohort residual requires at least three complete age-prediction pairs with varying ages.

## Missing GlobalClock probes

GlobalClock provides two choices:

- `strict` requires all probes for the selected model and is the default.
- `training_median` uses the model's fixed training medians if at least 80% of probes and 90% of absolute coefficient weight are observed.

```r
with_imputation <- compute_clocks(
  betaM, ids, chronAge = chronAge,
  tissue = "whole blood", platform = "EPICv2",
  missing_policy = "training_median"
)
with_imputation@qc
```

Training medians are supplied with the coefficients; values are not estimated from the analysis cohort. The `dwr` and `row_mean` options are not supported for GlobalClock. Unsupported model-policy combinations return `NOT_COMPUTABLE_UNSUPPORTED_MISSING_POLICY` for the affected model.

## Other clocks and larger cohorts

```r
clock_catalog()
clock_info("GlobalClock160")

# beta_full is your complete methylation matrix.
# chronAge and sexVec are named vectors matching its sample columns.
fit_all <- compute_clocks(
  beta_full, clockNames = "all", chronAge = chronAge, sexVec = sexVec,
  tissue = "whole blood", platform = "EPICv2",
  missing_policy = "strict", batch_size = 100
)
```

`compute_clock()` returns a list, accessed with `$`. `compute_clocks()` and `epiMarker()` return a `MethylOmniResult`, accessed with `@`. `batch_size` limits intermediate memory; residual age acceleration is fitted once after all sample blocks have been combined.

The Haftorn five-CpG model optionally uses `mgcv`. GP-age models optionally use `reticulate` and Python `GPy`. GlobalClock runs entirely in R.

## Understanding the output

- `scores`: model values and sample identifiers. Check the model's output unit before comparison.
- `qc`: structural and sample-level coverage, absolute-weight coverage, missing and imputed probe counts, and calculation status.
- `eaa`: DeltaAge, ResidualEAA and their calculation states. Cell-adjusted IEAA can be requested through `compute_eaa()` with appropriate cell-count inputs; EEAA additionally requires a defined extrinsic-age index.
- `compatibility`: tissue, age and platform information, coverage and interpretation notes. Its rule-based index is not a calibrated probability of biological validity.
- `provenance`: model and resource identities and versions.

Age acceleration based on imputed values carries the same missing-data status as its age prediction. Missing chronological age does not prevent GlobalClock age prediction, but it prevents age acceleration for that sample.

## Reference-conditioned CABRP scoring and EVG subspace integration

For cross-platform cohorts with probe dropout, `compute_clock_v2()` and `compute_clocks_v2()` apply Covariance-Anchored Bayesian Ridge Projection (CABRP) conditioned on an independent reference matrix (`reference_beta`) or pre-computed reference moments (`ref_mean`, `ref_cov`), returning both point predictions and sample-specific conditional variances (`score_variance`).

For [EVG](https://github.com/hyu020/EVG), export native scores and complete linear weights, retaining required missing probes as NA columns. The following continues the GlobalClock example above:

```r
evg_bundle <- export_evg_inputs(
  betaM,
  clockNames = ids,
  exposure = chronAge,
  out_dir = "evg_inputs", mode = "both",
  tissue = "whole blood", platform = "EPICv2", missing_policy = "strict"
)
```

## Documentation

- [中文用户指南](docs/MethylOmni_User_Guide_zh-CN.md)
- [Clock catalog](docs/clock_catalog.csv)
- Companion packages: [DEVCLOCK](https://github.com/hyu020/DEVCLOCK) | [EVG](https://github.com/hyu020/EVG) | [MethylOmniData](https://github.com/hyu020/MethylOmniData)
- R help: `help("GlobalClock", package = "MethylOmni")`
- R vignette: `vignette("MethylOmni", package = "MethylOmni")`

## Citation and licence

Use `citation("MethylOmni")` and cite the original sources for the selected models. Core code is distributed under the MIT licence. The data package includes resource-specific source and licence information in its resource manifest.

### EVG export modes and score spaces

Use `mode="scores"` for native outputs from linear or nonlinear clocks, `mode="linear"`
for linear clocks only, or `mode="both"` for native scores and available linear
weights. Covariate row names and vector names, when supplied, must match sample
IDs exactly; unnamed inputs are positional. Encode categorical covariates before
export. Each export uses a new directory to prevent mixing bundles.

The CSV bundle contains sample metadata, native scores and clock transformations;
linear bundles also contain B, W, per-sample missingness masks, platform-missing
probe indicators and intercepts. Load it with `evg.read_methylomni_bundle()` in
EVG 1.0.1. The probe basis is the union of requested linear-clock probes. Native
outputs can include inverse links or CABRP reconstruction and need not equal
`B %*% W + intercept`. All-missing target probes do not have observed exposure
effects; analyze an observed subspace or specify a reference-based design.
