.methylomni_registry <- local({
  data.frame(
    clock_id = c(
      "Horvath2013", "Hannum2013", "PhenoAge2018", "SkinBlood2018",
      "PedBE2019", "Wu2019", "DNAmTL2019", "Zhang_BLUP2019",
      "Zhang_EN2019", "Knight2016", "Bohlin_US2016", "Mayne2017",
      "Haftorn_EPIC_GA2021", "Lee_RPC2019", "Lee_CPC2019", "Lee_rRPC2019"
    ),
    display_name = c(
      "Horvath pan-tissue", "Hannum blood", "DNAm PhenoAge", "Skin and blood",
      "PedBE", "Wu pediatric", "DNAmTL", "Zhang BLUP",
      "Zhang elastic net", "Knight gestational age", "Bohlin gestational age",
      "Mayne placental gestational age", "Haftorn EPIC gestational age",
      "Lee robust placental clock", "Lee control placental clock", "Lee refined RPC"
    ),
    target = c(rep("chronological_age", 6), "telomere_length", rep("chronological_age", 2),
               rep("gestational_age", 7)),
    tissue = c("multi-tissue", "blood", "blood", "skin|blood", "buccal", "pediatric multi-tissue",
               "blood", "blood|saliva", "blood|saliva", "cord blood", "cord blood", "placenta",
               "cord blood", "placenta", "placenta", "placenta"),
    age_min = c(0, 19, 21, 0, 0, 0, 18, 18, 18, rep(NA_real_, 7)),
    age_max = c(100, 101, 100, 94, 20, 20, 100, 100, 100, rep(NA_real_, 7)),
    platform = c("27K|450K|EPIC", "450K", "27K|450K|EPIC", "450K|EPIC", "450K|EPIC",
                 "27K|450K", "450K|EPIC", "450K|EPIC", "450K|EPIC", "27K|450K",
                 "450K", "27K|450K", "EPIC", "450K|EPIC", "450K|EPIC", "450K|EPIC"),
    transform = c("anti_trafo", "identity", "identity", "anti_trafo", "anti_trafo",
                  "anti_trafo_divide_12", "identity", "sample_zscore", "sample_zscore",
                  "identity", "divide_7", "identity", "divide_7", "identity", "identity", "identity"),
    min_coverage = c(rep(0.80, 7), 0.70, rep(0.80, 8)),
    hard_coverage_gate = c(rep(FALSE, 7), TRUE, rep(FALSE, 8)),
    resource_file = paste0(c(
      "Horvath2013", "Hannum2013", "PhenoAge2018", "SkinBlood2018",
      "PedBE2019", "Wu2019", "DNAmTL2019", "Zhang_BLUP2019",
      "Zhang_EN2019", "Knight2016", "Bohlin_US2016", "Mayne2017",
      "Haftorn_EPIC_GA2021", "Lee_RPC2019", "Lee_CPC2019", "Lee_rRPC2019"
    ), ".csv"),
    engine = "linear",
    source_implementation = "methylclock-compatible native R",
    implementation_state = "computable_pending_official_equivalence",
    stringsAsFactors = FALSE
  ) -> base
  complex <- data.frame(
    clock_id = c("GrimAgeV1", "GrimAgeV2", "DunedinPACE", "PCHorvath1", "PCHorvath2",
                 "PCHannum", "PCPhenoAge", "PCDNAmTL", "PCGrimAge", "EpiTOC1", "EpiTOC2", "AltumAge"),
    display_name = c("DNAm GrimAge version 1", "DNAm GrimAge version 2", "DunedinPACE",
                     "PC Horvath 1", "PC Horvath 2", "PC Hannum", "PC PhenoAge", "PC DNAmTL", "PC GrimAge",
                     "Epigenetic timer of cancer 1", "Epigenetic timer of cancer 2", "AltumAge deep neural clock"),
    target = c("mortality_risk_age", "mortality_risk_age", "pace_of_aging",
               rep("chronological_age", 4), "telomere_length", "mortality_risk_age", rep("mitotic_age", 2), "chronological_age"),
    tissue = c(rep("blood", 9), rep("pan-tissue", 3)),
    age_min = c(40, 40, 18, 0, 0, 19, 21, 18, 40, NA, NA, 0),
    age_max = c(100, 100, 100, 100, 94, 101, 100, 100, 100, NA, NA, 100),
    platform = c(rep("450K|EPIC", 11), "27K|450K|EPIC"),
    transform = rep("complex_native", 12),
    min_coverage = c(rep(0.80, 11), 0.85),
    hard_coverage_gate = c(FALSE, FALSE, TRUE, rep(FALSE, 8), TRUE),
    resource_file = c(rep("mage_ref.RData", 2), "mPOA_Models.RData", rep("pcclock_models", 6), rep("mage_ref.RData", 2), "AltumAge_R_native.rds"),
    engine = c("grim_v1", "grim_v2", "dunedin_pace", rep("pc_clock", 6), "epitoc1", "epitoc2", "altumage"),
    source_implementation = "ENmix-compatible native R",
    implementation_state = "computable_pending_official_equivalence",
    stringsAsFactors = FALSE
  )
  omni_ids <- c(
    "Lin2016", "VidalBralo2016", "Weidner2014", "Garagnani2012",
    "IntrinClock2024", "ICClock2025", "ABEC2020", "eABEC2020", "cABEC2020",
    "PipekElasticNet2023", "PipekFilteredH2023", "PipekRetrainedH2023",
    "RepliTali2022", "Zhang10Mortality2017", "CausalAge2024", "DamAge2024",
    "AdaptAge2024", "ENCen40_2023", "ENCen100_2023", "RetroAgeV1_2024",
    "RetroAgeV2_2024"
  )
  omni <- data.frame(
    clock_id = omni_ids,
    display_name = c(
      "Lin age clock", "Vidal-Bralo simplified age", "Weidner three-CpG age",
      "Garagnani ELOVL2 marker", "Immune-composition-resistant IntrinClock",
      "Intrinsic Capacity clock", "Adult Blood EPIC Clock", "Extended ABEC",
      "Common-platform ABEC", "Pipek elastic-net clock", "Pipek filtered Horvath",
      "Pipek retrained Horvath", "RepliTali mitotic score", "Zhang 10-CpG mortality score",
      "CausalAge", "DamAge", "AdaptAge", "Centenarian EN40", "Centenarian EN100",
      "RetroAge version 1", "RetroAge version 2"
    ),
    target = c(rep("chronological_age", 5), "intrinsic_capacity", rep("chronological_age", 6),
               "mitotic_age", "mortality_risk", rep("biological_age", 3),
               rep("chronological_age", 4)),
    tissue = c(rep("blood", 9), rep("multi-tissue", 3), "multi-tissue",
               rep("blood", 8)),
    age_min = c(18, 18, 18, 18, 18, 20, 18, 18, 18, 0, 0, 0,
                NA, 18, 18, 18, 18, 40, 40, 18, 18),
    age_max = c(100, 100, 100, 110, 100, 100, 91, 88, 88, 100, 100, 100,
                NA, 100, 100, 100, 100, 120, 120, 100, 100),
    platform = c(rep("27K|450K|EPIC", 4), "450K|EPIC", "450K|EPIC",
                 "EPIC", "EPIC", "450K|EPIC", rep("27K|450K|EPIC", 3),
                 "450K|EPIC", rep("450K|EPIC", 8)),
    transform = c(rep("identity", 4), "anti_trafo", rep("identity", 4),
                  rep("anti_trafo", 3), rep("identity", 9)),
    min_coverage = rep(0.80, length(omni_ids)),
    hard_coverage_gate = rep(FALSE, length(omni_ids)),
    resource_file = paste0(omni_ids, ".csv"),
    engine = rep("linear", length(omni_ids)),
    source_implementation = rep("OmniAgeR-compatible native R (MIT)", length(omni_ids)),
    implementation_state = rep("computable_pending_official_equivalence", length(omni_ids)),
    stringsAsFactors = FALSE
  )
  omni_special <- data.frame(
    clock_id = c("EpiTOC3", "StemTOC2024", "StemTOCvitro2024", "HypoClock2020",
                 "EpiCMIT_Hyper2020", "EpiCMIT_Hypo2020", "CorticalClock2020",
                 "Bernabeu_cAge2023"),
    display_name = c("EpiTOC3", "StemTOC", "StemTOC in vitro", "HypoClock",
                     "EpiCMIT hypermethylation", "EpiCMIT hypomethylation",
                     "Cortical DNAm clock", "Bernabeu chronological age"),
    target = c(rep("mitotic_age", 6), rep("chronological_age", 2)),
    tissue = c(rep("pan-tissue", 6), "brain cortex", "multi-tissue"),
    age_min = c(rep(NA_real_, 6), 0, 0),
    age_max = c(rep(NA_real_, 6), 100, 100),
    platform = c(rep("450K|EPIC", 6), "450K|EPIC", "450K|EPIC"),
    transform = rep("complex_native", 8),
    min_coverage = rep(0.80, 8),
    hard_coverage_gate = rep(FALSE, 8),
    resource_file = c("omniager_epitoc3_model.rds", "omniager_stemtoc_cpg.rds",
                      "omniager_stemtocvitro_cpg.rds", "omniager_hypoclock_cpg.rds",
                      "omniager_epicmit_model.rds", "omniager_epicmit_model.rds",
                      "omniager_cortical_clock_coef.rds",
                      "omniager_bernabeu_cage_coef.rds"),
    engine = c("epitoc3", "stemtoc", "stemtoc_vitro", "hypoclock",
               "epicmit_hyper", "epicmit_hypo", "cortical_clock", "bernabeu_cage"),
    source_implementation = rep("OmniAgeR-compatible native R (MIT)", 8),
    implementation_state = rep("computable_pending_official_equivalence", 8),
    stringsAsFactors = FALSE
  )
  biolearn <- data.frame(
    clock_id = c("Bocklandt2011", "DunedinPoAm38", "StocH2024", "StocP2024", "StocZ2024"),
    display_name = c("Bocklandt age marker", "DunedinPoAm 38-CpG pace of aging",
                     "StocH chronological age", "StocP chronological age", "StocZ mortality score"),
    target = c("chronological_age", "pace_of_aging", "chronological_age",
               "chronological_age", "mortality_risk"),
    tissue = c("blood", "blood", "multi-tissue", "blood", "blood"),
    age_min = c(18, 26, 0, 18, 18),
    age_max = c(100, 45, 100, 100, 100),
    platform = c("27K|450K|EPIC", rep("450K|EPIC", 4)),
    transform = rep("identity", 5),
    min_coverage = c(1, rep(0.80, 4)),
    hard_coverage_gate = c(TRUE, TRUE, FALSE, FALSE, FALSE),
    resource_file = paste0(c("Bocklandt2011", "DunedinPoAm38", "StocH2024",
                             "StocP2024", "StocZ2024"), ".csv"),
    engine = rep("linear", 5),
    source_implementation = rep("BioLearn-compatible native R (GPL-3.0)", 5),
    implementation_state = rep("computable_pending_official_equivalence", 5),
    stringsAsFactors = FALSE
  )
  miage <- data.frame(
    clock_id = "MiAge2018", display_name = "MiAge mitotic age",
    target = "mitotic_age", tissue = "blood", age_min = NA_real_, age_max = NA_real_,
    platform = "450K|EPIC", transform = "complex_native", min_coverage = 0.80,
    hard_coverage_gate = FALSE, resource_file = "MiAge.csv", engine = "miage",
    source_implementation = "BioLearn-compatible native R (GPL-3.0)",
    implementation_state = "computable_pending_official_equivalence",
    stringsAsFactors = FALSE
  )
  fitage <- data.frame(
    clock_id = "DNAmFitAge2023", display_name = "DNAmFitAge",
    target = "biological_age", tissue = "adult blood", age_min = 18, age_max = 100,
    platform = "450K|EPIC", transform = "complex_native", min_coverage = 0.80,
    hard_coverage_gate = FALSE, resource_file = "omniager_dnamfitage_coef.rds",
    engine = "dnam_fitage", source_implementation = "OmniAgeR-compatible native R (MIT)",
    implementation_state = "computable_pending_official_equivalence",
    stringsAsFactors = FALSE
  )
  developmental <- data.frame(
    clock_id = c("HUVEC_GA2023", "Haftorn_stability5_2023",
                 "GPAge10", "GPAge30", "GPAge71"),
    display_name = c("HUVEC gestational-age clock",
                     "Haftorn stable five-CpG gestational-age clock",
                     "GP-age 10-CpG", "GP-age 30-CpG", "GP-age 71-CpG"),
    target = c(rep("gestational_age", 2), rep("chronological_age", 3)),
    tissue = c("HUVEC", "cord blood", rep("blood", 3)),
    age_min = c(NA_real_, NA_real_, 18, 18, 18),
    age_max = c(NA_real_, NA_real_, 100, 100, 100),
    platform = c("EPIC", "EPIC", rep("450K|EPIC", 3)),
    transform = c("identity", "complex_native", rep("complex_optional", 3)),
    min_coverage = c(1, 1, 0.90, 0.90, 0.90),
    hard_coverage_gate = c(TRUE, TRUE, TRUE, TRUE, TRUE),
    resource_file = c("HUVEC_GA2023.csv", "Haftorn_stable_clock_5_cpg.RData",
                      "GP-age_model_10_cpgs.json.zip",
                      "GP-age_model_30_cpgs.json.zip",
                      "GP-age_model_71_cpgs.json.zip"),
    engine = c("linear", "haftorn_stability5", rep("gpage", 3)),
    source_implementation = c(
      "Author supplementary coefficients; native R",
      "Haftorn et al. author GAM; optional mgcv R backend",
      rep("BioLearn-compatible optional GPy backend", 3)
    ),
    implementation_state = c(
      "computable_exact_author_coefficients",
      "computable_exact_author_model_optional_mgcv",
      rep("computable_optional_gpy_backend", 3)
    ),
    stringsAsFactors = FALSE
  )
  globalclock <- data.frame(
    clock_id = c("GlobalClock160", "GlobalClock12"),
    display_name = c("GlobalClock 160-CpG age", "GlobalClock 12-CpG age"),
    target = "chronological_age", tissue = "blood",
    age_min = c(18.0, 18.09), age_max = c(101.0, 101.0),
    platform = "450K|EPICv1|EPICv2", transform = "identity", min_coverage = 0.80,
    hard_coverage_gate = TRUE,
    resource_file = c("GlobalClock160.csv", "GlobalClock12.csv"),
    engine = "globalclock", source_implementation = "GlobalClock author implementation; native R",
    implementation_state = "author_implementation_equivalent",
    stringsAsFactors = FALSE
  )
  registry <- rbind(base, complex, omni, omni_special, biolearn, miage, fitage, developmental, globalclock)
  official_equivalent <- c("AltumAge", "EpiTOC1", "EpiTOC2", "GlobalClock160", "GlobalClock12")
  internal_formula_equivalent <- c(
    "Horvath2013", "Hannum2013", "PhenoAge2018", "SkinBlood2018",
    "PedBE2019", "Wu2019", "DNAmTL2019", "Zhang_BLUP2019",
    "Zhang_EN2019", "Knight2016", "Bohlin_US2016", "Mayne2017",
    "Haftorn_EPIC_GA2021", "Lee_RPC2019", "Lee_CPC2019", "Lee_rRPC2019"
  )
  optional_not_executed <- c("GPAge10", "GPAge30", "GPAge71")
  registry$validation_tier <- ifelse(
    registry$clock_id %in% official_equivalent, "A",
    ifelse(registry$clock_id %in% optional_not_executed, "D", "C")
  )
  registry$equivalence_state <- ifelse(
    registry$clock_id %in% official_equivalent, "OFFICIAL_OUTPUT_EQUIVALENT",
    ifelse(registry$clock_id %in% optional_not_executed,
           "OPTIONAL_BACKEND_NOT_EXECUTED",
           ifelse(registry$clock_id %in% internal_formula_equivalent,
                  "INTERNAL_FORMULA_EQUIVALENT_ONLY",
                  "AUTHORITATIVE_OUTPUT_PENDING"))
  )
  is_globalclock <- registry$engine == "globalclock"
  registry$equivalence_state[is_globalclock] <- "AUTHOR_IMPLEMENTATION_EQUIVALENT"
  registry$model_definition_id <- registry$clock_id
  registry$model_definition_id[is_globalclock] <- c(
    "Parent_V7_A4_EA_PUBLIC_RESCUED", "Lite_V7_CORE_MAIN_standardized_K12")
  registry$model_source_version <- NA_character_
  registry$model_source_version[is_globalclock] <- "2026-10-06"
  registry
})

#' List registered clocks
#' @param target Optional target filter.
#' @export
clock_catalog <- function(target = NULL) {
  out <- .methylomni_registry
  if (!is.null(target)) out <- out[out$target %in% target, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Return metadata for one clock
#' @param clock Clock identifier.
#' @export
clock_info <- function(clock) {
  hit <- match(clock, .methylomni_registry$clock_id)
  if (is.na(hit)) stop("Unknown clock: ", clock, call. = FALSE)
  .methylomni_registry[hit, , drop = FALSE]
}

#' Report available computational backends
#' @export
backend_status <- function() {
  available <- function(x) nzchar(system.file(package = x))
  data.frame(
    backend = c("r_native", "mgcv_optional", "gpage_python_optional", "onnx_optional"),
    available = c(TRUE, available("mgcv"), available("reticulate"), available("onnxruntime")),
    blocking = FALSE,
    stringsAsFactors = FALSE
  )
}
