# =========================================================
# 02_utils_result1_result2.R
# Shared helper functions
# =========================================================
source("01_config_result1_result2.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(readxl)
  library(writexl)
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
  library(ggplot2)
  library(scales)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || all(is.na(x))) y else x

read_exposure_manifest <- function(path) {
  stopifnot(file.exists(path))
  xls <- readxl::excel_sheets(path)
  dat <- readxl::read_excel(path, sheet = xls[1])
  nms <- names(dat)

  id_col <- c("exposure_id", "ieu_id", "id", "Exposure ID", "exposureID")
  label_col <- c("exposure", "trait", "name", "Exposure", "metabolite")
  p_col <- c("instrument_p", "p_threshold", "p1")
  source_col <- c("source", "platform", "dataset")

  find_col <- function(cands, nms) {
    hit <- cands[cands %in% nms]
    if (length(hit) == 0) return(NA_character_)
    hit[1]
  }

  id <- find_col(id_col, nms)
  label <- find_col(label_col, nms)
  p1 <- find_col(p_col, nms)
  src <- find_col(source_col, nms)

  if (is.na(id)) stop("Cannot find exposure id column in: ", path)
  if (is.na(label)) stop("Cannot find exposure label column in: ", path)

  out <- dat %>%
    transmute(
      exposure_id = .data[[id]],
      exposure = .data[[label]],
      instrument_p = if (!is.na(p1)) as.numeric(.data[[p1]]) else CFG$instrument_p_default,
      source = if (!is.na(src)) .data[[src]] else NA_character_
    ) %>%
    distinct() %>%
    filter(!is.na(exposure_id), !is.na(exposure))

  out
}

calc_r2_f <- function(dat, trait_type = c("binary", "continuous")) {
  trait_type <- match.arg(trait_type)
  dat <- dat %>% mutate(eaf.exposure = ifelse(is.na(eaf.exposure), 0.5, eaf.exposure))
  if (trait_type == "continuous") {
    dat <- dat %>%
      mutate(
        R2 = 2 * eaf.exposure * (1 - eaf.exposure) * beta.exposure^2,
        F_stat = (R2 * (samplesize.exposure - 2)) / pmax(1e-8, (1 - R2))
      )
  } else {
    dat <- dat %>%
      mutate(
        R2 = 2 * eaf.exposure * (1 - eaf.exposure) * beta.exposure^2,
        F_stat = (R2 * (samplesize.exposure - 2)) / pmax(1e-8, (1 - R2))
      )
  }
  dat
}

safe_extract_instruments <- function(exposure_id, p1 = CFG$instrument_p_default) {
  TwoSampleMR::extract_instruments(
    outcomes = exposure_id,
    p1 = p1,
    clump = TRUE,
    p2 = p1,
    r2 = CFG$clump_r2,
    kb = CFG$clump_kb
  )
}

safe_extract_outcome_data <- function(snps, outcome_id) {
  TwoSampleMR::extract_outcome_data(
    snps = snps,
    outcomes = outcome_id,
    proxies = CFG$proxy,
    rsq = CFG$proxies_rsq,
    align_alleles = CFG$align_alleles,
    palindromes = CFG$palindromes,
    maf_threshold = CFG$maf_threshold
  )
}

run_standard_mr <- function(hdat, method_list = CFG$mr_methods) {
  mr_res <- TwoSampleMR::mr(hdat, method_list = method_list)
  mr_or  <- TwoSampleMR::generate_odds_ratios(mr_res)
  mr_or
}

run_sensitivity_bundle <- function(hdat) {
  out <- list(
    heterogeneity = tryCatch(TwoSampleMR::mr_heterogeneity(hdat), error = function(e) NULL),
    pleiotropy    = tryCatch(TwoSampleMR::mr_pleiotropy_test(hdat), error = function(e) NULL),
    singlesnp     = tryCatch(TwoSampleMR::mr_singlesnp(hdat), error = function(e) NULL),
    loo           = tryCatch(TwoSampleMR::mr_leaveoneout(hdat), error = function(e) NULL)
  )
  out
}

harmonise_pair <- function(exposure_id, exposure_label, outcome_id, outcome_label,
                           dataset_tag = NA_character_, instrument_p = CFG$instrument_p_default) {

  exp_dat <- safe_extract_instruments(exposure_id, p1 = instrument_p)
  if (nrow(exp_dat) == 0) return(NULL)

  out_dat <- safe_extract_outcome_data(exp_dat$SNP, outcome_id)
  if (nrow(out_dat) == 0) return(NULL)

  hdat <- TwoSampleMR::harmonise_data(exp_dat, out_dat, action = 2)
  if (nrow(hdat) == 0) return(NULL)

  hdat <- calc_r2_f(hdat, trait_type = "binary") %>%
    filter(is.finite(F_stat), F_stat > CFG$min_F_stat)

  if (nrow(hdat) == 0) return(NULL)

  hdat <- hdat %>%
    mutate(
      exposure_label = exposure_label,
      exposure_id_custom = exposure_id,
      outcome_label = outcome_label,
      outcome_id_custom = outcome_id,
      dataset_tag = dataset_tag
    )

  hdat
}

run_pair_full <- function(exposure_id, exposure_label, outcome_id, outcome_label,
                          dataset_tag = NA_character_, instrument_p = CFG$instrument_p_default,
                          save_harmonised = TRUE, harm_dir = file.path(CFG$output_dir, "harmonised")) {

  hdat <- harmonise_pair(
    exposure_id = exposure_id,
    exposure_label = exposure_label,
    outcome_id = outcome_id,
    outcome_label = outcome_label,
    dataset_tag = dataset_tag,
    instrument_p = instrument_p
  )
  if (is.null(hdat) || nrow(hdat) == 0) return(NULL)

  if (save_harmonised) {
    fn <- file.path(
      harm_dir,
      paste0(
        str_replace_all(exposure_label, "[^A-Za-z0-9]+", "_"), "__",
        exposure_id, "__",
        outcome_id, ".csv"
      )
    )
    data.table::fwrite(hdat, fn)
  }

  mr_or <- run_standard_mr(hdat)
  sens  <- run_sensitivity_bundle(hdat)

  mr_or <- mr_or %>%
    mutate(
      exposure = exposure_label,
      exposure_id = exposure_id,
      outcome = outcome_label,
      outcome_id = outcome_id,
      dataset_tag = dataset_tag,
      nsnp = dplyr::n_distinct(hdat$SNP)
    ) %>%
    select(exposure, exposure_id, outcome, outcome_id, dataset_tag, method, nsnp,
           b, se, pval, or, or_lci95, or_uci95)

  list(mr = mr_or, hdat = hdat, sensitivity = sens)
}

find_ivw_method <- function(dat) {
  ivw_name <- c("Inverse variance weighted", "Inverse variance weighted (multiplicative random effects)")
  dat %>% filter(method %in% ivw_name) %>% slice(1)
}

add_fdr_grouped <- function(dat, group_vars = CFG$fdr_group_vars) {
  dat %>%
    group_by(across(all_of(group_vars))) %>%
    mutate(
      qval_fdr = p.adjust(pval, method = "BH"),
      sig_p_lt_0.05 = as.integer(pval < 0.05),
      sig_q_lt_0.05 = as.integer(qval_fdr < 0.05)
    ) %>%
    ungroup()
}

make_exposure_display <- function(exposure, exposure_id) {
  paste0(exposure, " (", exposure_id, ")")
}

read_harmonised_csv <- function(exposure_label, exposure_id, outcome_id,
                                harm_dir = file.path(CFG$output_dir, "harmonised")) {
  fn <- file.path(
    harm_dir,
    paste0(
      str_replace_all(exposure_label, "[^A-Za-z0-9]+", "_"), "__",
      exposure_id, "__",
      outcome_id, ".csv"
    )
  )
  if (!file.exists(fn)) return(NULL)
  data.table::fread(fn, data.table = FALSE)
}

# ---------- pathway enrichment with custom mapping ----------
run_pathway_ora <- function(sig_ids, universe_ids, mapping_df) {
  stopifnot(all(c("exposure_id","pathway_id","pathway_name") %in% names(mapping_df)))
  universe_ids <- unique(universe_ids)
  sig_ids <- unique(sig_ids)

  m <- mapping_df %>%
    filter(exposure_id %in% universe_ids) %>%
    distinct(exposure_id, pathway_id, pathway_name)

  pathways <- m %>% distinct(pathway_id, pathway_name)

  res <- purrr::map_dfr(seq_len(nrow(pathways)), function(i) {
    pid <- pathways$pathway_id[i]
    pname <- pathways$pathway_name[i]
    geneset <- unique(m$exposure_id[m$pathway_id == pid])

    a <- sum(sig_ids %in% geneset)
    b <- length(sig_ids) - a
    c <- sum(universe_ids %in% geneset) - a
    d <- length(universe_ids) - a - b - c

    ft <- fisher.test(matrix(c(a,b,c,d), nrow = 2), alternative = "greater")

    tibble(
      pathway_id = pid,
      pathway_name = pname,
      overlap = a,
      pathway_size = length(geneset),
      pval = ft$p.value,
      odds_ratio = unname(ft$estimate)
    )
  }) %>%
    mutate(qval_fdr = p.adjust(pval, method = "BH")) %>%
    arrange(pval)

  res
}

save_list_to_xlsx <- function(lst, path) {
  writexl::write_xlsx(lst, path)
}
