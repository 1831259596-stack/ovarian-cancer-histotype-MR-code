# ============================================================
# 06_target_metabolite_screening.R
# Drug target -> plasma metabolite screening
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(PKGS_REQUIRED)
ensure_jwt(JWT)

manifest_iv <- readxl::read_xlsx(file.path(OUT_PREP, "target_iv_manifest.xlsx"), sheet = "iv_manifest")
metab_manifest <- readxl::read_xlsx(METABOLITE_MANIFEST_PATH)

needed_cols <- c("metabolite_id","metabolite_name")
miss_cols <- setdiff(needed_cols, names(metab_manifest))
if(length(miss_cols) > 0){
  stop("Metabolite manifest missing columns: ", paste(miss_cols, collapse = ", "))
}

screen_one_target <- function(target, source, exp_dat, metabolite_ids){
  exp_relaxed <- safe_clump(exp_dat, r2 = CLUMP_RELAXED_R2, kb = CLUMP_RELAXED_KB, pop = POP_REF)
  out_union <- extract_outcomes_safe(exp_relaxed$SNP, metabolite_ids, jwt = JWT, proxies = USE_PROXIES, rsq = PROXY_RSQ)
  if(is.null(out_union) || nrow(out_union) == 0) return(NULL)

  hdat <- harmonise_safe(exp_relaxed, out_union)
  if(is.null(hdat) || nrow(hdat) == 0) return(NULL)

  rows <- list()
  for(metab_id in metabolite_ids){
    h <- hdat %>% dplyr::filter(id.outcome == metab_id)
    if(nrow(h) == 0) next

    nsnp <- length(unique(h$SNP))
    method_list <- if(nsnp == 1) c("mr_wald_ratio") else if(nsnp == 2) c("mr_ivw_mre") else c("mr_ivw_mre","mr_weighted_median","mr_egger_regression")
    res <- tryCatch(TwoSampleMR::mr(h, method_list = method_list), error=function(e) NULL)
    if(is.null(res)) next

    res_or <- TwoSampleMR::generate_odds_ratios(res) %>%
      dplyr::mutate(
        target = target,
        source = source,
        metabolite_id = metab_id
      )
    rows[[length(rows) + 1]] <- res_or
  }

  if(length(rows) == 0) return(NULL)
  dplyr::bind_rows(rows)
}

all_rows <- list()

for(i in seq_len(nrow(manifest_iv))){
  target <- manifest_iv$target[i]
  source <- manifest_iv$source[i]
  file_path <- file.path(OUT_PREP, paste0(target, "__", source, ".xlsx"))
  if(!file.exists(file_path)) next
  exp_dat <- readxl::read_xlsx(file_path, sheet = "exposure")

  one <- screen_one_target(target, source, exp_dat, unique(metab_manifest$metabolite_id))
  if(!is.null(one)) all_rows[[length(all_rows) + 1]] <- one
}

tm_screen <- dplyr::bind_rows(all_rows) %>%
  dplyr::left_join(metab_manifest, by = c("metabolite_id" = "metabolite_id")) %>%
  add_fdr_by_group(p_col = "pval", group_cols = c("target","source","method"), out_col = "q_fdr_metabolites", only_subtypes = FALSE)

safe_write_xlsx(list(
  all_results = tm_screen,
  ivw_only = tm_screen %>% dplyr::filter(grepl("Inverse variance weighted|Wald ratio", method)),
  significant_ivw = tm_screen %>% dplyr::filter(grepl("Inverse variance weighted|Wald ratio", method), q_fdr_metabolites < 0.05)
), file.path(OUT_TM_SCREEN, "target_to_metabolite_screening.xlsx"))

message("Target -> metabolite screening complete.")
