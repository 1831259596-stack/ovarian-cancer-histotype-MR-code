# ============================================================
# 23_export_supp_table11_bundle.R
# Section 2.12 / Supplementary Table 11
# Assemble two-step mediation + MVMR robustness outputs into
# one workbook for sharing / supplementary-table preparation
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(c(PKGS_REQUIRED, "openxlsx", "readxl"))

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(openxlsx)
})

OUT_MED <- file.path(DIR_OUTPUT, "08_mediation")
dir.create(OUT_MED, recursive = TRUE, showWarnings = FALSE)

MED_PATH  <- file.path(OUT_MED, "two_step_mediation_results.xlsx")
MVMR_PATH <- file.path(OUT_MED, "mvmr_robustness_results.xlsx")
OUT_PATH  <- file.path(OUT_MED, "Supplementary_Table_11_bundle.xlsx")

if(!file.exists(MED_PATH)){
  stop("Missing mediation results file: ", MED_PATH,
       "\nPlease run 21_two_step_mediation.R first.")
}
if(!file.exists(MVMR_PATH)){
  stop("Missing MVMR robustness results file: ", MVMR_PATH,
       "\nPlease run 22_mediator_mvmr_robustness.R first.")
}

stepA_df <- readxl::read_xlsx(MED_PATH, sheet = "stepA_target_to_mediator")
stepB_df <- readxl::read_xlsx(MED_PATH, sheet = "stepB_mediator_to_outcome")
med_df   <- readxl::read_xlsx(MED_PATH, sheet = "mediation_summary")

mvmr_all <- readxl::read_xlsx(MVMR_PATH, sheet = "mvmr_all_effects")
mvmr_sum <- readxl::read_xlsx(MVMR_PATH, sheet = "mvmr_target_summary")

supp11_main <- med_df %>%
  dplyr::left_join(
    mvmr_sum %>% dplyr::select(
      target, source, mediator_id, mediator_label, outcome_id,
      direct_b, direct_se, direct_p,
      direct_or, direct_or_lci95, direct_or_uci95,
      target_conditional_F, mediator_conditional_F,
      attenuation_pct, q_fdr_direct
    ),
    by = c("target", "source", "mediator_id", "mediator_label", "outcome_id")
  ) %>%
  dplyr::arrange(target, source, mediator_label, outcome_id)

readme_df <- tibble::tribble(
  ~sheet, ~description,
  "supp_table11_main", "Integrated table for manuscript / supplement assembly: Step A, Step B, indirect effect, mediated proportion, and MVMR robustness summary.",
  "stepA_target_to_mediator", "Primary target -> mediator MR results used in Step A.",
  "stepB_mediator_to_outcome", "Primary mediator -> outcome MR results used in Step B.",
  "mediation_summary", "Two-step MR indirect effects computed using the product-of-coefficients approach and the delta method.",
  "mvmr_all_effects", "All target + mediator IVW-MVMR robustness effects from the anchor-SNP model.",
  "mvmr_target_summary", "Collapsed summary comparing target total effects with target direct effects after mediator adjustment.",
  "sessionInfo", "R session information for reproducibility."
)

# Capture session info
sess_txt <- capture.output(sessionInfo())
sess_df <- tibble::tibble(sessionInfo = sess_txt)

safe_write_xlsx(
  list(
    README = readme_df,
    supp_table11_main = supp11_main,
    stepA_target_to_mediator = stepA_df,
    stepB_mediator_to_outcome = stepB_df,
    mediation_summary = med_df,
    mvmr_all_effects = mvmr_all,
    mvmr_target_summary = mvmr_sum,
    sessionInfo = sess_df
  ),
  OUT_PATH
)

message("Supplementary Table 11 bundle written to: ", OUT_PATH)
