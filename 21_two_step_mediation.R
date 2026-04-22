# ============================================================
# 21_two_step_mediation.R
# Section 2.12 / Supplementary Table 11
# Two-step MR mediation using summary-level data only
#
# Purpose:
#   Step A: target  -> mediator
#   Step B: mediator -> OC outcome
#   Indirect effect = beta_A * beta_B (delta method)
#
# Inputs required:
#   1) Outputs from 14_prepare_target_instruments.R
#      - outputs/01_prepared_inputs/target_iv_manifest.xlsx
#      - outputs/01_prepared_inputs/<target>__<source>.xlsx
#   2) Primary target -> outcome MR results from 15_drug_target_primary_MR.R
#      - outputs/02_drug_target_main_mr/drug_target_primary_MR_results.xlsx
#   3) Mediation manifests (auto-generated as templates if absent)
#      - data/mediation/mediator_manifest.xlsx
#      - data/mediation/mediation_pair_manifest.xlsx
#
# Output:
#   outputs/08_mediation/two_step_mediation_results.xlsx
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(c(PKGS_REQUIRED, "stats", "openxlsx"))
ensure_jwt(JWT)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(readxl)
  library(openxlsx)
  library(TwoSampleMR)
  library(ieugwasr)
})

OUT_MED <- file.path(DIR_OUTPUT, "08_mediation")
dir.create(OUT_MED, recursive = TRUE, showWarnings = FALSE)

DIR_MED_DATA <- file.path(DIR_DATA, "mediation")
dir.create(DIR_MED_DATA, recursive = TRUE, showWarnings = FALSE)

MEDIATOR_MANIFEST_PATH <- file.path(DIR_MED_DATA, "mediator_manifest.xlsx")
PAIR_MANIFEST_PATH     <- file.path(DIR_MED_DATA, "mediation_pair_manifest.xlsx")
PRIMARY_MR_PATH        <- file.path(OUT_MR_MAIN, "drug_target_primary_MR_results.xlsx")

# -------------------------
# Helper functions
# -------------------------

create_default_mediator_manifest <- function(path){
  x <- tibble::tribble(
    ~mediator_id,    ~mediator_label,      ~p1_main, ~p1_fallback,
    "ukb-b-19953",  "BMI",               5e-8,     5e-6,
    "ieu-a-81",     "WHR_female",        5e-8,     5e-6,
    "ieu-b-116",    "Fasting_insulin",   5e-8,     5e-6,
    "ieu-b-117",    "HOMA_B",            5e-8,     5e-6
  )
  openxlsx::write.xlsx(list(mediators = x), file = path, overwrite = TRUE)
}

create_default_pair_manifest <- function(path, iv_manifest, mediator_manifest){
  x <- tidyr::crossing(
    iv_manifest %>% dplyr::select(target, source),
    mediator_manifest %>% dplyr::select(mediator_id, mediator_label),
    tibble::tibble(outcome_id = OUTCOME_IDS_ALL)
  ) %>%
    dplyr::mutate(
      outcome_label = OUTCOME_LABELS[outcome_id],
      run_two_step = TRUE,
      note = NA_character_
    )
  openxlsx::write.xlsx(list(pairs = x), file = path, overwrite = TRUE)
}

safe_extract_instruments2 <- function(id, p1_try = 5e-8, p1_fallback = 5e-6,
                                      r2 = 0.01, kb = 1000, retry = 3){
  for(k in seq_len(retry)){
    d <- tryCatch(
      TwoSampleMR::extract_instruments(
        outcomes = id,
        p1 = p1_try,
        clump = TRUE,
        r2 = r2,
        kb = kb,
        opengwas_jwt = JWT
      ),
      error = function(e) e
    )
    if(!inherits(d, "error") && !is.null(d) && nrow(d) > 0) return(d)
    if(inherits(d, "error") && grepl("429|allowance|Too many requests", conditionMessage(d), ignore.case = TRUE)) {
      Sys.sleep(10)
      next
    }
  }

  d2 <- tryCatch(
    TwoSampleMR::extract_instruments(
      outcomes = id,
      p1 = p1_fallback,
      clump = TRUE,
      r2 = r2,
      kb = kb,
      opengwas_jwt = JWT
    ),
    error = function(e) NULL
  )
  if(is.null(d2) || nrow(d2) == 0){
    return(NULL)
  }
  d2
}

pick_primary_method_row <- function(mr_df){
  if(is.null(mr_df) || nrow(mr_df) == 0) return(NULL)
  if(any(grepl("Wald ratio", mr_df$method, fixed = TRUE))){
    return(mr_df[grepl("Wald ratio", mr_df$method, fixed = TRUE), , drop = FALSE] %>% dplyr::slice(1))
  }
  if(any(grepl("Inverse variance weighted", mr_df$method, fixed = TRUE))){
    return(mr_df[grepl("Inverse variance weighted", mr_df$method, fixed = TRUE), , drop = FALSE] %>% dplyr::slice(1))
  }
  mr_df %>% dplyr::slice(1)
}

run_target_to_mediator <- function(exp_dat, mediator_id, mediator_label){
  out_dat <- extract_outcomes_safe(
    snps = unique(exp_dat$SNP),
    outcomes = mediator_id,
    jwt = JWT,
    proxies = USE_PROXIES,
    rsq = PROXY_RSQ
  )
  if(is.null(out_dat) || nrow(out_dat) == 0) return(NULL)

  hdat <- harmonise_safe(exp_dat, out_dat)
  if(is.null(hdat) || nrow(hdat) == 0) return(NULL)

  nsnp <- length(unique(hdat$SNP))
  method_list <- if(nsnp == 1) {
    c("mr_wald_ratio")
  } else if(nsnp == 2) {
    c("mr_ivw_mre")
  } else {
    c("mr_ivw_mre", "mr_weighted_median", "mr_egger_regression")
  }

  mr <- tryCatch(TwoSampleMR::mr(hdat, method_list = method_list), error = function(e) NULL)
  if(is.null(mr) || nrow(mr) == 0) return(NULL)

  prim <- pick_primary_method_row(mr)
  if(is.null(prim)) return(NULL)

  tibble::tibble(
    mediator_id = mediator_id,
    mediator_label = mediator_label,
    step = "A_target_to_mediator",
    method = prim$method,
    nsnp = prim$nsnp,
    b = prim$b,
    se = prim$se,
    pval = prim$pval,
    mean_F = mean(calc_F_stat(hdat$beta.exposure, hdat$se.exposure), na.rm = TRUE),
    median_F = stats::median(calc_F_stat(hdat$beta.exposure, hdat$se.exposure), na.rm = TRUE)
  )
}

run_mediator_to_outcome <- function(mediator_id, mediator_label, outcome_id, p1_main = 5e-8, p1_fallback = 5e-6){
  exp_dat <- safe_extract_instruments2(
    id = mediator_id,
    p1_try = p1_main,
    p1_fallback = p1_fallback,
    r2 = 0.01,
    kb = 1000,
    retry = 3
  )
  if(is.null(exp_dat) || nrow(exp_dat) == 0) return(NULL)

  out_dat <- extract_outcomes_safe(
    snps = unique(exp_dat$SNP),
    outcomes = outcome_id,
    jwt = JWT,
    proxies = USE_PROXIES,
    rsq = PROXY_RSQ
  )
  if(is.null(out_dat) || nrow(out_dat) == 0) return(NULL)

  hdat <- harmonise_safe(exp_dat, out_dat)
  if(is.null(hdat) || nrow(hdat) == 0) return(NULL)

  nsnp <- length(unique(hdat$SNP))
  method_list <- if(nsnp == 1) {
    c("mr_wald_ratio")
  } else if(nsnp == 2) {
    c("mr_ivw_mre")
  } else {
    c("mr_ivw_mre", "mr_weighted_median", "mr_egger_regression")
  }

  mr <- tryCatch(TwoSampleMR::mr(hdat, method_list = method_list), error = function(e) NULL)
  if(is.null(mr) || nrow(mr) == 0) return(NULL)

  prim <- pick_primary_method_row(mr)
  if(is.null(prim)) return(NULL)

  tibble::tibble(
    mediator_id = mediator_id,
    mediator_label = mediator_label,
    outcome_id = outcome_id,
    outcome_label = OUTCOME_LABELS[outcome_id],
    step = "B_mediator_to_outcome",
    method = prim$method,
    nsnp = prim$nsnp,
    b = prim$b,
    se = prim$se,
    pval = prim$pval,
    or = exp(prim$b),
    or_lci95 = exp(prim$b - 1.96 * prim$se),
    or_uci95 = exp(prim$b + 1.96 * prim$se),
    mean_F = mean(calc_F_stat(hdat$beta.exposure, hdat$se.exposure), na.rm = TRUE),
    median_F = stats::median(calc_F_stat(hdat$beta.exposure, hdat$se.exposure), na.rm = TRUE)
  )
}

compute_indirect <- function(beta_a, se_a, beta_b, se_b, beta_total = NA_real_){
  beta_indirect <- beta_a * beta_b
  se_indirect <- sqrt((beta_b^2) * (se_a^2) + (beta_a^2) * (se_b^2))
  z_indirect  <- beta_indirect / se_indirect
  p_indirect  <- 2 * pnorm(abs(z_indirect), lower.tail = FALSE)
  prop_med <- if(is.na(beta_total) || beta_total == 0) NA_real_ else beta_indirect / beta_total

  tibble::tibble(
    indirect_b = beta_indirect,
    indirect_se = se_indirect,
    indirect_pval = p_indirect,
    indirect_or = exp(beta_indirect),
    indirect_or_lci95 = exp(beta_indirect - 1.96 * se_indirect),
    indirect_or_uci95 = exp(beta_indirect + 1.96 * se_indirect),
    proportion_mediated = prop_med
  )
}

# -------------------------
# Input manifests
# -------------------------

if(!file.exists(MEDIATOR_MANIFEST_PATH)){
  create_default_mediator_manifest(MEDIATOR_MANIFEST_PATH)
  message("Template mediator manifest created at: ", MEDIATOR_MANIFEST_PATH)
}

if(!file.exists(file.path(OUT_PREP, "target_iv_manifest.xlsx"))){
  stop("Missing target IV manifest: ", file.path(OUT_PREP, "target_iv_manifest.xlsx"),
       "\nPlease run 14_prepare_target_instruments.R first.")
}

iv_manifest <- readxl::read_xlsx(file.path(OUT_PREP, "target_iv_manifest.xlsx"), sheet = "iv_manifest")
mediator_manifest <- readxl::read_xlsx(MEDIATOR_MANIFEST_PATH, sheet = 1)

if(!file.exists(PAIR_MANIFEST_PATH)){
  create_default_pair_manifest(PAIR_MANIFEST_PATH, iv_manifest, mediator_manifest)
  stop("Template pair manifest created at: ", PAIR_MANIFEST_PATH,
       "\nPlease review and rerun 21_two_step_mediation.R.")
}

pair_manifest <- readxl::read_xlsx(PAIR_MANIFEST_PATH, sheet = 1)
if("run_two_step" %in% names(pair_manifest)){
  pair_manifest <- pair_manifest %>% dplyr::filter(is.na(run_two_step) | run_two_step)
}

if(!file.exists(PRIMARY_MR_PATH)){
  stop("Missing primary MR results: ", PRIMARY_MR_PATH,
       "\nPlease run 15_drug_target_primary_MR.R first.")
}
primary_ivw <- readxl::read_xlsx(PRIMARY_MR_PATH, sheet = "ivw_only")

# -------------------------
# Main loop
# -------------------------

stepA_rows <- list()
stepB_rows <- list()
med_rows   <- list()

for(i in seq_len(nrow(pair_manifest))){
  target       <- pair_manifest$target[i]
  source       <- pair_manifest$source[i]
  outcome_id   <- pair_manifest$outcome_id[i]
  mediator_id  <- pair_manifest$mediator_id[i]

  mediator_meta <- mediator_manifest %>% dplyr::filter(mediator_id == !!mediator_id) %>% dplyr::slice(1)
  if(nrow(mediator_meta) == 0) next
  mediator_label <- mediator_meta$mediator_label[[1]]
  p1_main <- if("p1_main" %in% names(mediator_meta)) mediator_meta$p1_main[[1]] else 5e-8
  p1_fallback <- if("p1_fallback" %in% names(mediator_meta)) mediator_meta$p1_fallback[[1]] else 5e-6

  exp_path <- file.path(OUT_PREP, paste0(target, "__", source, ".xlsx"))
  if(!file.exists(exp_path)) next
  target_exp <- readxl::read_xlsx(exp_path, sheet = "exposure")

  # Step A: target -> mediator
  A <- run_target_to_mediator(target_exp, mediator_id, mediator_label)
  if(is.null(A)) next
  A <- A %>% dplyr::mutate(target = target, source = source)
  stepA_rows[[length(stepA_rows) + 1]] <- A

  # Step B: mediator -> outcome
  B <- run_mediator_to_outcome(mediator_id, mediator_label, outcome_id, p1_main, p1_fallback)
  if(is.null(B)) next
  B <- B %>% dplyr::mutate(target = target, source = source)
  stepB_rows[[length(stepB_rows) + 1]] <- B

  total_row <- primary_ivw %>%
    dplyr::filter(target == !!target, source == !!source, outcome_id == !!outcome_id) %>%
    dplyr::slice(1)

  total_b <- if(nrow(total_row) > 0) total_row$b[[1]] else NA_real_
  total_se <- if(nrow(total_row) > 0) total_row$se[[1]] else NA_real_
  total_p  <- if(nrow(total_row) > 0) total_row$pval[[1]] else NA_real_
  total_method <- if(nrow(total_row) > 0) total_row$method[[1]] else NA_character_

  indirect <- compute_indirect(A$b[[1]], A$se[[1]], B$b[[1]], B$se[[1]], total_b)

  med_rows[[length(med_rows) + 1]] <- tibble::tibble(
    target = target,
    source = source,
    mediator_id = mediator_id,
    mediator_label = mediator_label,
    outcome_id = outcome_id,
    outcome_label = OUTCOME_LABELS[outcome_id],
    beta_A = A$b[[1]],
    se_A = A$se[[1]],
    p_A = A$pval[[1]],
    method_A = A$method[[1]],
    nsnp_A = A$nsnp[[1]],
    beta_B = B$b[[1]],
    se_B = B$se[[1]],
    p_B = B$pval[[1]],
    method_B = B$method[[1]],
    nsnp_B = B$nsnp[[1]],
    total_b = total_b,
    total_se = total_se,
    total_p = total_p,
    total_method = total_method,
    indirect_b = indirect$indirect_b,
    indirect_se = indirect$indirect_se,
    indirect_pval = indirect$indirect_pval,
    indirect_or = indirect$indirect_or,
    indirect_or_lci95 = indirect$indirect_or_lci95,
    indirect_or_uci95 = indirect$indirect_or_uci95,
    proportion_mediated = indirect$proportion_mediated
  )
}

stepA_df <- dplyr::bind_rows(stepA_rows)
stepB_df <- dplyr::bind_rows(stepB_rows)
med_df   <- dplyr::bind_rows(med_rows)

if(nrow(med_df) > 0){
  med_df <- med_df %>%
    add_fdr_by_group(
      p_col = "indirect_pval",
      group_cols = c("target", "source", "mediator_id"),
      out_col = "q_fdr_indirect",
      only_subtypes = FALSE
    )
}

safe_write_xlsx(
  list(
    stepA_target_to_mediator = stepA_df,
    stepB_mediator_to_outcome = stepB_df,
    mediation_summary = med_df
  ),
  file.path(OUT_MED, "two_step_mediation_results.xlsx")
)

message("Two-step mediation results written to: ", file.path(OUT_MED, "two_step_mediation_results.xlsx"))
