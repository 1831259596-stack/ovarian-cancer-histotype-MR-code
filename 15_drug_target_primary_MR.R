# ============================================================
# 15_drug_target_primary_MR.R
# Main drug-target MR:
#   merged IV = primary
#   article IV = replication
#   online IV = supplementary sensitivity
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(PKGS_REQUIRED)
ensure_jwt(JWT)

manifest <- readxl::read_xlsx(file.path(OUT_PREP, "target_iv_manifest.xlsx"), sheet = "iv_manifest")

run_one_source <- function(target, source, exp_dat){
  exp_relaxed <- safe_clump(exp_dat, r2 = CLUMP_RELAXED_R2, kb = CLUMP_RELAXED_KB, pop = POP_REF)

  out_union <- extract_outcomes_safe(
    snps = exp_relaxed$SNP,
    outcomes = OUTCOME_IDS_ALL,
    jwt = JWT,
    proxies = USE_PROXIES,
    rsq = PROXY_RSQ
  )
  if(is.null(out_union) || nrow(out_union) == 0) return(NULL)

  hdat <- harmonise_safe(exp_relaxed, out_union)
  if(is.null(hdat) || nrow(hdat) == 0) return(NULL)

  all_rows <- list()
  for(outcome_id in OUTCOME_IDS_ALL){
    h <- hdat %>% dplyr::filter(id.outcome == outcome_id)
    if(nrow(h) == 0) next

    nsnp <- length(unique(h$SNP))
    method_list <- if(nsnp == 1){
      c("mr_wald_ratio")
    } else if(nsnp == 2){
      c("mr_ivw_mre")
    } else {
      c("mr_ivw_mre","mr_weighted_median","mr_egger_regression","mr_weighted_mode")
    }

    res <- tryCatch(TwoSampleMR::mr(h, method_list = method_list), error=function(e) NULL)
    if(is.null(res)) next
    res_or <- TwoSampleMR::generate_odds_ratios(res)

    res_or <- res_or %>%
      dplyr::mutate(
        target = target,
        source = source,
        outcome_id = outcome_id,
        outcome_name = OUTCOME_LABELS[outcome_id],
        snp_set = paste0("relaxed_r2_", CLUMP_RELAXED_R2, "_kb_", CLUMP_RELAXED_KB),
        mean_F = mean(calc_F_stat(h$beta.exposure, h$se.exposure), na.rm = TRUE),
        median_F = median(calc_F_stat(h$beta.exposure, h$se.exposure), na.rm = TRUE)
      ) %>%
      dplyr::select(target, source, outcome_id, outcome_name, snp_set, method, nsnp, b, se, pval,
                    or, or_lci95, or_uci95, mean_F, median_F)

    all_rows[[length(all_rows) + 1]] <- res_or
  }

  if(length(all_rows) == 0) return(NULL)
  dplyr::bind_rows(all_rows)
}

res_list <- list()

for(i in seq_len(nrow(manifest))){
  target <- manifest$target[i]
  source <- manifest$source[i]
  file_path <- file.path(OUT_PREP, paste0(target, "__", source, ".xlsx"))
  if(!file.exists(file_path)) next

  exp_dat <- readxl::read_xlsx(file_path, sheet = "exposure")
  one <- run_one_source(target, source, exp_dat)
  if(!is.null(one)) res_list[[length(res_list) + 1]] <- one
}

mr_all <- dplyr::bind_rows(res_list) %>%
  add_fdr_by_group(p_col = "pval", group_cols = c("target","source","method"), out_col = "q_fdr_subtypes", only_subtypes = TRUE) %>%
  add_fdr_by_group(p_col = "pval", group_cols = c("target","source","method"), out_col = "q_fdr_all13", only_subtypes = FALSE)

safe_write_xlsx(list(
  all_methods = mr_all,
  ivw_only = mr_all %>% dplyr::filter(grepl("Inverse variance weighted|Wald ratio", method))
), file.path(OUT_MR_MAIN, "drug_target_primary_MR_results.xlsx"))

message("Primary MR complete: ", file.path(OUT_MR_MAIN, "drug_target_primary_MR_results.xlsx"))
