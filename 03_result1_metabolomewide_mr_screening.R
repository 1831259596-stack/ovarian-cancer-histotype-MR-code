# =========================================================
# 02_result1_metabolomewide_mr_screening.R
# Result1: metabolome-wide MR screening against ieu-a-1120 and ieu-b-4963
# =========================================================
source("01_config_result1_result2.R")
source("02_utils_result1_result2.R")

suppressPackageStartupMessages({
  library(dplyr); library(purrr); library(data.table); library(readxl); library(writexl)
})

exposure_manifest <- read_exposure_manifest(CFG$wide_exposure_manifest)

message("Total exposures in manifest: ", nrow(exposure_manifest))

all_results <- list()
sens_hetero <- list()
sens_pleio <- list()
sens_singlesnp <- list()
sens_loo <- list()

for (j in seq_len(nrow(CFG$result1_outcomes))) {
  out_id <- CFG$result1_outcomes$outcome_id[j]
  out_lab <- CFG$result1_outcomes$outcome_label[j]
  tag <- CFG$result1_outcomes$dataset_tag[j]

  message("Running Result1 outcome: ", out_id, " | ", out_lab)

  res_j <- purrr::map(seq_len(nrow(exposure_manifest)), function(i) {
    ex_id <- exposure_manifest$exposure_id[i]
    ex_lab <- exposure_manifest$exposure[i]
    p1 <- exposure_manifest$instrument_p[i] %||% CFG$instrument_p_default

    message(sprintf("[%s] %d/%d: %s (%s)", out_id, i, nrow(exposure_manifest), ex_lab, ex_id))

    ans <- tryCatch(
      run_pair_full(
        exposure_id = ex_id,
        exposure_label = ex_lab,
        outcome_id = out_id,
        outcome_label = out_lab,
        dataset_tag = tag,
        instrument_p = p1,
        save_harmonised = FALSE
      ),
      error = function(e) {
        message("  failed: ", e$message)
        NULL
      }
    )

    if (is.null(ans)) return(NULL)

    ivw_row <- find_ivw_method(ans$mr)

    list(
      mr = ans$mr,
      ivw = ivw_row,
      heterogeneity = ans$sensitivity$heterogeneity,
      pleiotropy = ans$sensitivity$pleiotropy,
      singlesnp = ans$sensitivity$singlesnp,
      loo = ans$sensitivity$loo
    )
  })

  # flatten
  mr_full <- bind_rows(purrr::map(res_j, "mr"))
  ivw_only <- bind_rows(purrr::map(res_j, "ivw"))

  all_results[[paste0(tag, "_", out_id, "_all_methods")]] <- mr_full
  all_results[[paste0(tag, "_", out_id, "_ivw_only")]] <- ivw_only

  sens_hetero[[paste0(tag, "_", out_id)]] <- bind_rows(purrr::map(res_j, "heterogeneity"))
  sens_pleio[[paste0(tag, "_", out_id)]] <- bind_rows(purrr::map(res_j, "pleiotropy"))
  sens_singlesnp[[paste0(tag, "_", out_id)]] <- bind_rows(purrr::map(res_j, "singlesnp"))
  sens_loo[[paste0(tag, "_", out_id)]] <- bind_rows(purrr::map(res_j, "loo"))

  # save per-outcome CSV
  data.table::fwrite(
    mr_full,
    file.path(CFG$output_dir, "result1", paste0("result1_", tag, "_", out_id, "_all_methods.csv"))
  )
  data.table::fwrite(
    ivw_only,
    file.path(CFG$output_dir, "result1", paste0("result1_", tag, "_", out_id, "_ivw_only.csv"))
  )

  # nominal positive only (exploratory)
  ivw_positive <- ivw_only %>% filter(pval < 0.05)
  data.table::fwrite(
    ivw_positive,
    file.path(CFG$output_dir, "result1", paste0("result1_", tag, "_", out_id, "_ivw_positive_nominal.csv"))
  )
}

# save combined workbook
wb <- c(
  all_results,
  lapply(names(sens_hetero), function(nm) sens_hetero[[nm]]) |> stats::setNames(paste0("heterogeneity_", names(sens_hetero))),
  lapply(names(sens_pleio), function(nm) sens_pleio[[nm]]) |> stats::setNames(paste0("pleiotropy_", names(sens_pleio)))
)
save_list_to_xlsx(wb, file.path(CFG$output_dir, "result1", "Result1_metabolomewide_MR_screening.xlsx"))

message("Result1 screening finished.")
