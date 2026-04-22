# ============================================================
# 24_export_reproducibility_bundle.R
# Gather key outputs into a shareable bundle
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

dir.create(file.path(DIR_OUTPUT, "repro_bundle"), recursive = TRUE, showWarnings = FALSE)
BUNDLE_DIR <- file.path(DIR_OUTPUT, "repro_bundle")

key_files <- c(
  file.path(OUT_PREP, "target_iv_manifest.xlsx"),
  file.path(OUT_MR_MAIN, "drug_target_primary_MR_results.xlsx"),
  file.path(OUT_MR_SENS, "drug_target_sensitivity_results.xlsx"),
  file.path(OUT_TM_SCREEN, "target_to_metabolite_screening.xlsx"),
  file.path(OUT_TRIANGLE, "target_metabolite_outcome_triangulation.xlsx"),
  file.path(OUT_COLOC, "coloc_summary.xlsx")
)

for(fp in key_files){
  if(file.exists(fp)){
    file.copy(fp, BUNDLE_DIR, overwrite = TRUE)
  }
}

sink(file.path(BUNDLE_DIR, "sessionInfo.txt"))
print(sessionInfo())
sink()

message("Reproducibility bundle assembled in: ", BUNDLE_DIR)
