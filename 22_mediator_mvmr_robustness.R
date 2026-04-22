# ============================================================
# 22_mediator_mvmr_robustness.R
# Section 2.12 / Supplementary Table 11
# Target + mediator MVMR robustness analysis (summary-data only)
#
# Strategy:
#   - Use the prepared target cis-IV set as the anchor SNP set
#   - Extract mediator associations at the same SNPs
#   - Extract outcome associations at the same SNPs
#   - Fit a 2-exposure IVW-MVMR model and compare target total vs direct effects
#
# Notes:
#   This script is intended as a robustness analysis for mediation
#   interpretation. It is not the primary source of the total effect,
#   which comes from 15_drug_target_primary_MR.R.
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(c(PKGS_REQUIRED, "MVMR", "openxlsx"))
ensure_jwt(JWT)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readxl)
  library(openxlsx)
  library(TwoSampleMR)
  library(ieugwasr)
  library(MVMR)
})

OUT_MED <- file.path(DIR_OUTPUT, "08_mediation")
dir.create(OUT_MED, recursive = TRUE, showWarnings = FALSE)

DIR_MED_DATA <- file.path(DIR_DATA, "mediation")
MEDIATOR_MANIFEST_PATH <- file.path(DIR_MED_DATA, "mediator_manifest.xlsx")
PAIR_MANIFEST_PATH     <- file.path(DIR_MED_DATA, "mediation_pair_manifest.xlsx")
PRIMARY_MR_PATH        <- file.path(OUT_MR_MAIN, "drug_target_primary_MR_results.xlsx")

# -------------------------
# Helper functions
# -------------------------

extract_association_as_exposure <- function(snps, trait_id, exposure_name){
  out <- extract_outcomes_safe(
    snps = snps,
    outcomes = trait_id,
    jwt = JWT,
    proxies = USE_PROXIES,
    rsq = PROXY_RSQ
  )
  if(is.null(out) || nrow(out) == 0) return(NULL)

  out %>%
    dplyr::transmute(
      SNP = as.character(SNP),
      beta.exposure = as.numeric(beta.outcome),
      se.exposure = as.numeric(se.outcome),
      pval.exposure = as.numeric(pval.outcome),
      effect_allele.exposure = as.character(effect_allele.outcome),
      other_allele.exposure = as.character(other_allele.outcome),
      eaf.exposure = if("eaf.outcome" %in% names(out)) as.numeric(eaf.outcome) else NA_real_,
      chr.exposure = if("chr.outcome" %in% names(out)) as.integer(chr.outcome) else NA_integer_,
      pos.exposure = if("pos.outcome" %in% names(out)) as.integer(pos.outcome) else NA_integer_,
      samplesize.exposure = if("samplesize.outcome" %in% names(out)) as.numeric(samplesize.outcome) else NA_real_,
      exposure = exposure_name,
      id.exposure = trait_id,
      chr_name = if("chr.outcome" %in% names(out)) as.integer(chr.outcome) else NA_integer_,
      chrom_start = if("pos.outcome" %in% names(out)) as.integer(pos.outcome) else NA_integer_
    ) %>%
    dplyr::distinct(SNP, .keep_all = TRUE)
}

align_to_reference <- function(df_ref, df_other){
  x <- df_ref %>%
    dplyr::select(
      SNP,
      ref_ea = effect_allele.exposure,
      ref_oa = other_allele.exposure
    ) %>%
    dplyr::inner_join(df_other, by = "SNP")

  if(nrow(x) == 0) return(NULL)

  same <- toupper(x$ref_ea) == toupper(x$effect_allele.exposure) &
    toupper(x$ref_oa) == toupper(x$other_allele.exposure)
  swap <- toupper(x$ref_ea) == toupper(x$other_allele.exposure) &
    toupper(x$ref_oa) == toupper(x$effect_allele.exposure)

  keep <- same | swap
  x <- x[keep, , drop = FALSE]
  if(nrow(x) == 0) return(NULL)

  x$beta.exposure <- ifelse(same[keep], x$beta.exposure, -x$beta.exposure)
  x$effect_allele.exposure <- x$ref_ea
  x$other_allele.exposure  <- x$ref_oa
  x
}

align_outcome_to_reference <- function(df_ref, out_dat){
  if(is.null(out_dat) || nrow(out_dat) == 0) return(NULL)

  x <- df_ref %>%
    dplyr::select(
      SNP,
      ref_ea = effect_allele.exposure,
      ref_oa = other_allele.exposure
    ) %>%
    dplyr::inner_join(out_dat, by = "SNP")

  if(nrow(x) == 0) return(NULL)

  same <- toupper(x$ref_ea) == toupper(x$effect_allele.outcome) &
    toupper(x$ref_oa) == toupper(x$other_allele.outcome)
  swap <- toupper(x$ref_ea) == toupper(x$other_allele.outcome) &
    toupper(x$ref_oa) == toupper(x$effect_allele.outcome)

  keep <- same | swap
  x <- x[keep, , drop = FALSE]
  if(nrow(x) == 0) return(NULL)

  x$beta.outcome <- ifelse(same[keep], x$beta.outcome, -x$beta.outcome)
  x$effect_allele.outcome <- x$ref_ea
  x$other_allele.outcome  <- x$ref_oa
  x
}

run_anchor_mvmr <- function(target_exp, mediator_id, mediator_label, outcome_id){
  # Strictly clump target IVs for MVMR robustness
  target_anchor <- safe_clump(target_exp, r2 = 0.001, kb = 10000, pop = POP_REF)
  if(is.null(target_anchor) || nrow(target_anchor) < 2) return(NULL)

  mediator_exp <- extract_association_as_exposure(
    snps = unique(target_anchor$SNP),
    trait_id = mediator_id,
    exposure_name = mediator_label
  )
  if(is.null(mediator_exp) || nrow(mediator_exp) == 0) return(NULL)

  mediator_aligned <- align_to_reference(target_anchor, mediator_exp)
  if(is.null(mediator_aligned) || nrow(mediator_aligned) < 2) return(NULL)

  snp_keep <- intersect(target_anchor$SNP, mediator_aligned$SNP)
  target_anchor <- target_anchor %>% dplyr::filter(SNP %in% snp_keep)
  mediator_aligned <- mediator_aligned %>% dplyr::filter(SNP %in% snp_keep)
  if(nrow(target_anchor) < 2 || nrow(mediator_aligned) < 2) return(NULL)

  out_dat <- extract_outcomes_safe(
    snps = unique(target_anchor$SNP),
    outcomes = outcome_id,
    jwt = JWT,
    proxies = USE_PROXIES,
    rsq = PROXY_RSQ
  )
  if(is.null(out_dat) || nrow(out_dat) == 0) return(NULL)

  out_aligned <- align_outcome_to_reference(target_anchor, out_dat)
  if(is.null(out_aligned) || nrow(out_aligned) < 2) return(NULL)

  snp_final <- Reduce(intersect, list(target_anchor$SNP, mediator_aligned$SNP, out_aligned$SNP))
  if(length(snp_final) < 2) return(NULL)

  target_anchor <- target_anchor %>% dplyr::filter(SNP %in% snp_final) %>% dplyr::arrange(SNP)
  mediator_aligned <- mediator_aligned %>% dplyr::filter(SNP %in% snp_final) %>% dplyr::arrange(SNP)
  out_aligned <- out_aligned %>% dplyr::filter(SNP %in% snp_final) %>% dplyr::arrange(SNP)

  BXGs <- cbind(
    target_anchor$beta.exposure,
    mediator_aligned$beta.exposure
  )
  colnames(BXGs) <- c(target_anchor$exposure[[1]], mediator_label)

  seBXGs <- cbind(
    target_anchor$se.exposure,
    mediator_aligned$se.exposure
  )
  colnames(seBXGs) <- c(target_anchor$exposure[[1]], mediator_label)

  r_input <- MVMR::format_mvmr(
    BXGs = BXGs,
    BYG = out_aligned$beta.outcome,
    seBXGs = seBXGs,
    seBYG = out_aligned$se.outcome,
    RSID = out_aligned$SNP
  )

  ivw_fit <- tryCatch(MVMR::ivw_mvmr(r_input), error = function(e) NULL)
  if(is.null(ivw_fit)) return(NULL)

  strength <- tryCatch(MVMR::strength_mvmr(r_input, gencov = 0), error = function(e) NULL)
  F_target <- if(!is.null(strength) && "target_anchor$exposure[[1]]" %in% names(strength)) strength[[target_anchor$exposure[[1]]]] else if(!is.null(strength)) strength[[1]] else NA_real_
  F_mediator <- if(!is.null(strength) && mediator_label %in% names(strength)) strength[[mediator_label]] else if(!is.null(strength) && length(strength) >= 2) strength[[2]] else NA_real_

  est <- as.data.frame(ivw_fit)
  est$exposure <- rownames(est)
  rownames(est) <- NULL
  names(est) <- sub("Estimate", "b", names(est))
  names(est) <- sub("StdError", "se", names(est))
  names(est) <- sub("P_value", "pval", names(est))
  names(est) <- sub("P-value", "pval", names(est))
  if(!"b" %in% names(est) && "Estimate" %in% names(est)) names(est)[names(est) == "Estimate"] <- "b"
  if(!"se" %in% names(est) && "StdError" %in% names(est)) names(est)[names(est) == "StdError"] <- "se"
  if(!"pval" %in% names(est)) {
    pcol <- grep("^P", names(est), value = TRUE)
    if(length(pcol) > 0) names(est)[names(est) == pcol[1]] <- "pval"
  }

  est %>%
    dplyr::mutate(
      outcome_id = outcome_id,
      outcome_label = OUTCOME_LABELS[outcome_id],
      mediator_id = mediator_id,
      mediator_label = mediator_label,
      nsnp = length(snp_final),
      conditional_F = dplyr::case_when(
        exposure == target_anchor$exposure[[1]] ~ as.numeric(F_target),
        exposure == mediator_label ~ as.numeric(F_mediator),
        TRUE ~ NA_real_
      ),
      or = exp(b),
      or_lci95 = exp(b - 1.96 * se),
      or_uci95 = exp(b + 1.96 * se)
    ) %>%
    dplyr::select(exposure, mediator_id, mediator_label, outcome_id, outcome_label, nsnp,
                  b, se, pval, or, or_lci95, or_uci95, conditional_F)
}

# -------------------------
# Manifests and inputs
# -------------------------

if(!file.exists(MEDIATOR_MANIFEST_PATH)){
  stop("Missing mediator manifest: ", MEDIATOR_MANIFEST_PATH,
       "\nPlease run 21_two_step_mediation.R first to create the templates.")
}
if(!file.exists(PAIR_MANIFEST_PATH)){
  stop("Missing pair manifest: ", PAIR_MANIFEST_PATH,
       "\nPlease run 21_two_step_mediation.R first to create the templates.")
}
if(!file.exists(file.path(OUT_PREP, "target_iv_manifest.xlsx"))){
  stop("Missing target IV manifest: ", file.path(OUT_PREP, "target_iv_manifest.xlsx"),
       "\nPlease run 14_prepare_target_instruments.R first.")
}
if(!file.exists(PRIMARY_MR_PATH)){
  stop("Missing primary MR results: ", PRIMARY_MR_PATH,
       "\nPlease run 15_drug_target_primary_MR.R first.")
}

mediator_manifest <- readxl::read_xlsx(MEDIATOR_MANIFEST_PATH, sheet = 1)
pair_manifest <- readxl::read_xlsx(PAIR_MANIFEST_PATH, sheet = 1)
if("run_mvmr" %in% names(pair_manifest)){
  pair_manifest <- pair_manifest %>% dplyr::filter(is.na(run_mvmr) | run_mvmr)
}
iv_manifest <- readxl::read_xlsx(file.path(OUT_PREP, "target_iv_manifest.xlsx"), sheet = "iv_manifest")
primary_ivw <- readxl::read_xlsx(PRIMARY_MR_PATH, sheet = "ivw_only")

# -------------------------
# Main loop
# -------------------------

rows_all <- list()
summary_rows <- list()

for(i in seq_len(nrow(pair_manifest))){
  target       <- pair_manifest$target[i]
  source       <- pair_manifest$source[i]
  outcome_id   <- pair_manifest$outcome_id[i]
  mediator_id  <- pair_manifest$mediator_id[i]

  mediator_meta <- mediator_manifest %>% dplyr::filter(mediator_id == !!mediator_id) %>% dplyr::slice(1)
  if(nrow(mediator_meta) == 0) next
  mediator_label <- mediator_meta$mediator_label[[1]]

  exp_path <- file.path(OUT_PREP, paste0(target, "__", source, ".xlsx"))
  if(!file.exists(exp_path)) next
  target_exp <- readxl::read_xlsx(exp_path, sheet = "exposure")

  fit <- run_anchor_mvmr(target_exp, mediator_id, mediator_label, outcome_id)
  if(is.null(fit) || nrow(fit) == 0) next

  fit <- fit %>% dplyr::mutate(target = target, source = source)
  rows_all[[length(rows_all) + 1]] <- fit

  target_total <- primary_ivw %>%
    dplyr::filter(target == !!target, source == !!source, outcome_id == !!outcome_id) %>%
    dplyr::slice(1)
  target_direct <- fit %>% dplyr::filter(exposure == target) %>% dplyr::slice(1)
  mediator_direct <- fit %>% dplyr::filter(exposure == mediator_label) %>% dplyr::slice(1)

  if(nrow(target_direct) == 0) next

  total_b <- if(nrow(target_total) > 0) target_total$b[[1]] else NA_real_
  direct_b <- target_direct$b[[1]]
  attenuation_pct <- if(is.na(total_b) || total_b == 0) NA_real_ else 100 * (1 - direct_b / total_b)

  summary_rows[[length(summary_rows) + 1]] <- tibble::tibble(
    target = target,
    source = source,
    mediator_id = mediator_id,
    mediator_label = mediator_label,
    outcome_id = outcome_id,
    outcome_label = OUTCOME_LABELS[outcome_id],
    nsnp = target_direct$nsnp[[1]],
    total_b = total_b,
    total_se = if(nrow(target_total) > 0) target_total$se[[1]] else NA_real_,
    total_p = if(nrow(target_total) > 0) target_total$pval[[1]] else NA_real_,
    direct_b = target_direct$b[[1]],
    direct_se = target_direct$se[[1]],
    direct_p = target_direct$pval[[1]],
    direct_or = target_direct$or[[1]],
    direct_or_lci95 = target_direct$or_lci95[[1]],
    direct_or_uci95 = target_direct$or_uci95[[1]],
    mediator_direct_b = if(nrow(mediator_direct) > 0) mediator_direct$b[[1]] else NA_real_,
    mediator_direct_se = if(nrow(mediator_direct) > 0) mediator_direct$se[[1]] else NA_real_,
    mediator_direct_p = if(nrow(mediator_direct) > 0) mediator_direct$pval[[1]] else NA_real_,
    target_conditional_F = target_direct$conditional_F[[1]],
    mediator_conditional_F = if(nrow(mediator_direct) > 0) mediator_direct$conditional_F[[1]] else NA_real_,
    attenuation_pct = attenuation_pct
  )
}

all_df <- dplyr::bind_rows(rows_all)
summary_df <- dplyr::bind_rows(summary_rows)

if(nrow(summary_df) > 0){
  summary_df <- summary_df %>%
    add_fdr_by_group(
      p_col = "direct_p",
      group_cols = c("target", "source", "mediator_id"),
      out_col = "q_fdr_direct",
      only_subtypes = FALSE
    )
}

safe_write_xlsx(
  list(
    mvmr_all_effects = all_df,
    mvmr_target_summary = summary_df
  ),
  file.path(OUT_MED, "mvmr_robustness_results.xlsx")
)

message("MVMR robustness results written to: ", file.path(OUT_MED, "mvmr_robustness_results.xlsx"))
