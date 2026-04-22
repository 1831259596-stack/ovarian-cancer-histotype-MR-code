# =========================================================
# 04_result2_univariable_pathway_mr.R
# Result2: pathway-tracing univariable MR across 11 OC subtypes
# =========================================================
source("01_config_result1_result2.R")
source("02_utils_result1_result2.R")

suppressPackageStartupMessages({
  library(dplyr); library(purrr); library(data.table); library(writexl)
})

exposure_tbl <- CFG$result2_exposures
outcome_tbl  <- CFG$result2_outcomes

all_mr <- list()
all_ivw <- list()
hetero <- list()
pleio <- list()
loo <- list()
singlesnp <- list()

for (i in seq_len(nrow(exposure_tbl))) {
  ex_id <- exposure_tbl$exposure_id[i]
  ex_lab <- exposure_tbl$exposure[i]
  p1 <- exposure_tbl$instrument_p[i] %||% CFG$instrument_p_default
  pathway_i <- exposure_tbl$pathway[i]
  panel_i <- exposure_tbl$panel[i]
  ord_i <- exposure_tbl$exposure_order[i]

  message(sprintf("Result2 exposure %d/%d: %s (%s)", i, nrow(exposure_tbl), ex_lab, ex_id))

  tmp <- purrr::map(seq_len(nrow(outcome_tbl)), function(j) {
    out_id <- outcome_tbl$outcome_id[j]
    out_lab <- outcome_tbl$outcome_label[j]
    tag <- outcome_tbl$dataset_tag[j]

    ans <- tryCatch(
      run_pair_full(
        exposure_id = ex_id,
        exposure_label = ex_lab,
        outcome_id = out_id,
        outcome_label = out_lab,
        dataset_tag = tag,
        instrument_p = p1,
        save_harmonised = TRUE
      ),
      error = function(e) {
        message("  failed: ", ex_lab, " -> ", out_id, " | ", e$message)
        NULL
      }
    )
    if (is.null(ans)) return(NULL)

    mr_full <- ans$mr %>%
      mutate(
        pathway = pathway_i,
        panel = panel_i,
        exposure_order = ord_i
      )

    ivw <- find_ivw_method(mr_full) %>%
      mutate(
        pathway = pathway_i,
        panel = panel_i,
        exposure_order = ord_i
      )

    list(
      mr = mr_full,
      ivw = ivw,
      heterogeneity = ans$sensitivity$heterogeneity %>% mutate(exposure = ex_lab, exposure_id = ex_id, outcome_id = out_id),
      pleiotropy = ans$sensitivity$pleiotropy %>% mutate(exposure = ex_lab, exposure_id = ex_id, outcome_id = out_id),
      singlesnp = ans$sensitivity$singlesnp %>% mutate(exposure = ex_lab, exposure_id = ex_id, outcome_id = out_id),
      loo = ans$sensitivity$loo %>% mutate(exposure = ex_lab, exposure_id = ex_id, outcome_id = out_id)
    )
  })

  all_mr[[ex_id]] <- bind_rows(purrr::map(tmp, "mr"))
  all_ivw[[ex_id]] <- bind_rows(purrr::map(tmp, "ivw"))
  hetero[[ex_id]] <- bind_rows(purrr::map(tmp, "heterogeneity"))
  pleio[[ex_id]] <- bind_rows(purrr::map(tmp, "pleiotropy"))
  singlesnp[[ex_id]] <- bind_rows(purrr::map(tmp, "singlesnp"))
  loo[[ex_id]] <- bind_rows(purrr::map(tmp, "loo"))
}

mr_all <- bind_rows(all_mr)
ivw_all <- bind_rows(all_ivw) %>%
  left_join(
    outcome_tbl %>% select(outcome_id, outcome_short, outcome_order),
    by = "outcome_id"
  ) %>%
  add_fdr_grouped(group_vars = CFG$fdr_group_vars) %>%
  mutate(notes = NA_character_) %>%
  select(
    exposure, exposure_id, outcome, outcome_id, dataset_tag, method, nsnp, b, se, pval,
    or, or_lci95, or_uci95, qval_fdr, sig_p_lt_0.05, sig_q_lt_0.05,
    pathway, panel, exposure_order, outcome_order, notes
  )

data.table::fwrite(mr_all, file.path(CFG$output_dir, "result2", "result2_all_methods_long.csv"))
data.table::fwrite(ivw_all, file.path(CFG$output_dir, "result2", "result2_ivw_only_master.csv"))
data.table::fwrite(ivw_all %>% filter(sig_p_lt_0.05 == 1),
                   file.path(CFG$output_dir, "result2", "result2_ivw_positive_pairs.csv"))

save_list_to_xlsx(
  list(
    IVW_plot = ivw_all,
    all_methods = mr_all,
    heterogeneity = bind_rows(hetero),
    pleiotropy = bind_rows(pleio),
    singlesnp = bind_rows(singlesnp),
    leave_one_out = bind_rows(loo)
  ),
  file.path(CFG$output_dir, "result2", "Result2_univariable_pathway_MR.xlsx")
)

message("Result2 univariable pathway MR finished.")
