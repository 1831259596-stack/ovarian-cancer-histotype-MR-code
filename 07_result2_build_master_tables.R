# =========================================================
# 06_result2_build_master_tables.R
# Build final master workbook for Result2 figures/tables
# =========================================================
source("01_config_result1_result2.R")
source("02_utils_result1_result2.R")

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(data.table); library(writexl)
})

ivw_plot <- data.table::fread(
  file.path(CFG$output_dir, "result2", "result2_ivw_only_master.csv"),
  data.table = FALSE
)

tsmr_long <- data.table::fread(
  file.path(CFG$output_dir, "result2", "result2_tsmr_long.csv"),
  data.table = FALSE
)

# Standardize outcome labels
out_lookup <- CFG$result2_outcomes %>%
  transmute(outcome = outcome_label, outcome_id, dataset_tag, outcome_short, outcome_order)

ivw_plot <- ivw_plot %>%
  left_join(out_lookup, by = c("outcome_id","dataset_tag"), suffix = c("", ".new")) %>%
  mutate(
    outcome = dplyr::coalesce(outcome, outcome.new),
    outcome_order = dplyr::coalesce(outcome_order, outcome_order.new),
    notes = notes %||% NA_character_
  ) %>%
  select(exposure, exposure_id, outcome, outcome_id, dataset_tag, method, nsnp, b, se, pval,
         or, or_lci95, or_uci95, qval_fdr, sig_p_lt_0.05, sig_q_lt_0.05,
         pathway, panel, exposure_order, outcome_order, notes)

# Build TSMR wide
tsmr_wide <- tsmr_long %>%
  mutate(method_key = case_when(
    method == "MR Egger" ~ "egger",
    method == "Weighted median" ~ "weighted_median",
    method == "Inverse variance weighted" ~ "ivw",
    method == "Simple mode" ~ "simple_mode",
    method == "Weighted mode" ~ "weighted_mode",
    method == "BWMR" ~ "bwmr",
    TRUE ~ str_replace_all(tolower(method), "[^a-z0-9]+", "_")
  )) %>%
  select(exposure, exposure_id, outcome, outcome_id, dataset_tag, method_key, nsnp, b, se, pval, or, or_lci95, or_uci95) %>%
  pivot_wider(
    names_from = method_key,
    values_from = c(b, se, pval, or, or_lci95, or_uci95),
    names_vary = "slowest"
  )

# Build IVW positive merged table
ivw_positive_pairs <- ivw_plot %>%
  filter(sig_p_lt_0.05 == 1) %>%
  left_join(
    tsmr_wide %>% select(-outcome, -exposure, -dataset_tag, -nsnp),
    by = c("exposure_id","outcome_id")
  ) %>%
  mutate(
    direction_consistent_bwmr = ifelse(is.na(b_bwmr), NA, sign(b) == sign(b_bwmr)),
    bwmr_supported = ifelse(is.na(pval_bwmr), NA, pval_bwmr < 0.05 & direction_consistent_bwmr)
  )

pathway_lookup <- CFG$result2_exposures %>%
  transmute(exposure, exposure_id, pathway, panel, exposure_order)

outcome_lookup <- CFG$result2_outcomes %>%
  transmute(outcome, outcome_id, dataset_tag, outcome_short, outcome_order)

save_list_to_xlsx(
  list(
    IVW_plot = ivw_plot,
    IVW_positive_pairs = ivw_positive_pairs,
    TSMR_long = tsmr_long,
    TSMR_wide = tsmr_wide,
    Pathway_lookup = pathway_lookup,
    Outcome_lookup = outcome_lookup
  ),
  file.path(CFG$output_dir, "result2", "IVW_forestplot_example_filled_UPDATED2_rebuilt.xlsx")
)

message("Master workbook created.")
