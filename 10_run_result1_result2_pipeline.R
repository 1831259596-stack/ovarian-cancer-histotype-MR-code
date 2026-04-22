# =========================================================
# 09_run_result1_result2_pipeline.R
# One-click runner for Result1 + Result2
# =========================================================

source("01_config_result1_result2.R")
source("02_utils_result1_result2.R")

# Result1
source("02_result1_metabolomewide_mr_screening.R")
source("03_result1_pathway_enrichment_and_plots.R")

# Result2
source("04_result2_univariable_pathway_mr.R")
source("05_result2_bwmr_validation.R")
source("06_result2_build_master_tables.R")
source("07_result2_plot_overview_heatmap.R")
source("08_result2_plot_panel_forestplots.R")

message("Result1 + Result2 pipeline completed.")
