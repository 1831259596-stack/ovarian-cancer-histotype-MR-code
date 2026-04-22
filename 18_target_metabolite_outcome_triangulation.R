# ============================================================
# 07_target_metabolite_outcome_triangulation.R
# Target -> metabolite -> outcome triangulation
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(PKGS_REQUIRED)
ensure_jwt(JWT)

METABOLITE_TO_OUTCOME_PATH <- file.path(OUT_TRIANGLE, "metabolite_to_outcome_input.xlsx")

target_metab <- readxl::read_xlsx(file.path(OUT_TM_SCREEN, "target_to_metabolite_screening.xlsx"), sheet = "ivw_only")

if(!file.exists(METABOLITE_TO_OUTCOME_PATH)){
  stop("Please provide metabolite -> outcome MR results at: ", METABOLITE_TO_OUTCOME_PATH)
}

metab_out <- readxl::read_xlsx(METABOLITE_TO_OUTCOME_PATH)

need_mo <- c("metabolite_id","outcome_id","b","se","pval")
miss_mo <- setdiff(need_mo, names(metab_out))
if(length(miss_mo) > 0){
  stop("metabolite_to_outcome_input.xlsx missing columns: ", paste(miss_mo, collapse = ", "))
}

target_out <- readxl::read_xlsx(file.path(OUT_MR_MAIN, "drug_target_primary_MR_results.xlsx"), sheet = "ivw_only")

triangle <- target_metab %>%
  dplyr::transmute(
    target, target_source = source,
    metabolite_id,
    tm_b = b, tm_se = se, tm_p = pval,
    tm_or = or, tm_or_lci95 = or_lci95, tm_or_uci95 = or_uci95
  ) %>%
  dplyr::inner_join(
    metab_out %>% dplyr::transmute(
      metabolite_id, outcome_id,
      mo_b = b, mo_se = se, mo_p = pval,
      mo_or = if("or" %in% names(metab_out)) or else exp(b),
      mo_or_lci95 = if("or_lci95" %in% names(metab_out)) or_lci95 else exp(b - 1.96 * se),
      mo_or_uci95 = if("or_uci95" %in% names(metab_out)) or_uci95 else exp(b + 1.96 * se)
    ),
    by = "metabolite_id"
  ) %>%
  dplyr::left_join(
    target_out %>% dplyr::transmute(
      target, source, outcome_id,
      to_b = b, to_se = se, to_p = pval,
      to_or = or, to_or_lci95 = or_lci95, to_or_uci95 = or_uci95
    ),
    by = c("target" = "target", "target_source" = "source", "outcome_id" = "outcome_id")
  ) %>%
  dplyr::mutate(
    product_b = tm_b * mo_b,
    product_se = sqrt((mo_b^2) * (tm_se^2) + (tm_b^2) * (mo_se^2)),
    product_z  = product_b / product_se,
    product_p  = 2 * pnorm(abs(product_z), lower.tail = FALSE)
  )

safe_write_xlsx(list(
  triangulation = triangle
), file.path(OUT_TRIANGLE, "target_metabolite_outcome_triangulation.xlsx"))

message("Triangulation table written to: ", file.path(OUT_TRIANGLE, "target_metabolite_outcome_triangulation.xlsx"))
