# =========================================================
# Generic online-extraction MVMR template
# Author: OpenAI ChatGPT
# Purpose:
#   A reusable template for pathway-restricted or exposure-set MVMR
#   using mostly online extraction from OpenGWAS.
#
# What this script does:
#   1) Extract instruments for each exposure from OpenGWAS
#   2) Merge into a union SNP set and LD-clump
#   3) Re-extract SNP-exposure associations for all exposures
#   4) Keep common SNPs across exposures
#   5) Extract SNP-outcome associations
#   6) Harmonise exposure/outcome data
#   7) Run IVW-MVMR + conditional F-statistics
#   8) Save results and SNP tables
#
# Notes:
#   - No plotting code is included.
#   - Set your JWT in .Renviron if needed:
#       OPENGWAS_JWT=your_token_here
#   - Restart R after editing .Renviron.
# =========================================================

# -------------------------
# 0) Packages
# -------------------------
pkgs <- c(
  "TwoSampleMR", "ieugwasr", "MVMR",
  "dplyr", "tibble", "tidyr", "purrr", "stringr",
  "readr", "readxl", "writexl", "janitor", "digest"
)
need <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(need) > 0) install.packages(need)
invisible(lapply(pkgs, library, character.only = TRUE))

options(timeout = 300)

# -------------------------
# 1) OpenGWAS API setup
# -------------------------
Sys.setenv(IEUGWASR_API = "https://api.opengwas.io/api/")
options(ieugwasr_api = "https://api.opengwas.io/api/")

message("OpenGWAS API base: ", getOption("ieugwasr_api"))

# Optional sanity check
tryCatch({
  st <- ieugwasr::api_status()
  message("OpenGWAS API OK. Version: ", st[["API__VERSION"]])
}, error = function(e) {
  message("API status check failed. If extraction also fails, check network/JWT/API status.\n", conditionMessage(e))
})

# -------------------------
# 2) USER SETTINGS
# -------------------------
# Edit this section only.

# Example outcome list (replace with your own)
outcome_ids <- c(
  "ieu-b-4963",
  "ieu-a-1120", "ieu-a-1121", "ieu-a-1122", "ieu-a-1123",
  "ieu-a-1124", "ieu-a-1125", "ieu-a-1228", "ieu-a-1229",
  "ieu-a-1230", "ieu-a-1231", "ieu-a-1232", "ieu-a-1233"
)

# Define one or more MVMR models.
# Each model needs:
#   exposure_ids   = OpenGWAS IDs of exposures
#   exposure_names = human-readable names in the SAME order
models <- list(
  Example_model = list(
    exposure_ids = c("met-a-347", "met-a-356", "ebi-a-GCST90026015"),
    exposure_names = c("Arginine", "Citrulline", "Ornithine")
  )
)

# Output directory
out_dir <- "Result3_MVMR_online_out"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cache_dir <- file.path(out_dir, "cache")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

# Instrument selection / extraction parameters
p1_main <- 1e-6          # primary threshold for exposure instruments
p1_fallback <- 1e-5      # fallback threshold if too few SNPs
clump_r2 <- 0.001
clump_kb <- 10000
pop <- "EUR"
min_common_snps <- 10
max_top_snps_per_exposure <- 50  # cap per exposure after extraction (helps API burden)

# Exposure-side association extraction
exposure_proxy_r2 <- 0.8
exposure_use_proxies_if_needed <- TRUE
assocs_per_request <- 32
sleep_between_calls <- 0.2

# Outcome-side extraction (TwoSampleMR is usually more stable for proxies)
outcome_proxies <- TRUE
outcome_rsq <- 0.8
outcome_splitsize <- 2000
outcome_proxy_splitsize <- 200

# 429 handling
auto_wait_429 <- TRUE

# -------------------------
# 3) Helper functions
# -------------------------

wait_if_429 <- function(msg) {
  if (!auto_wait_429) stop(msg)

  ts1 <- stringr::str_match(msg, "(\\d{4}-\\d{2}-\\d{2})[ T](\\d{2}:\\d{2}:\\d{2})")[, 1]
  ts2 <- stringr::str_match(msg, "(\\d{4}-\\d{2}-\\d{2})[ T](\\d{2}:\\d{2})\\s*UTC")[, 1]

  if (!is.na(ts1)) {
    t0 <- as.POSIXct(ts1, tz = "UTC")
  } else if (!is.na(ts2)) {
    t0 <- as.POSIXct(paste0(sub(" UTC", "", ts2), ":00"), tz = "UTC")
  } else {
    stop(msg)
  }

  now <- as.POSIXct(Sys.time(), tz = "UTC")
  wait_sec <- max(0, as.numeric(difftime(t0, now, units = "secs")) + 5)
  message("[429] Sleeping ", round(wait_sec), " sec until reset ...")
  Sys.sleep(wait_sec)
}

pull_num <- function(df, candidates) {
  for (nm in candidates) {
    if (nm %in% names(df)) return(as.numeric(df[[nm]]))
  }
  rep(NA_real_, nrow(df))
}

safe_extract_instruments <- function(id, p1_try = p1_main, p1_fallback = p1_fallback,
                                     r2 = clump_r2, kb = clump_kb, retry = 3) {
  for (k in seq_len(retry)) {
    d <- tryCatch(
      TwoSampleMR::extract_instruments(
        outcomes = id,
        p1 = p1_try,
        clump = TRUE,
        r2 = r2,
        kb = kb
      ),
      error = function(e) e
    )

    if (inherits(d, "error")) {
      msg <- conditionMessage(d)
      if (grepl("429|Too many requests|allowance", msg, ignore.case = TRUE)) {
        wait_if_429(msg)
        next
      }
      if (k < retry) {
        Sys.sleep(1 + k)
        next
      }
    } else if (!is.null(d) && nrow(d) > 0) {
      return(d)
    }
  }

  d2 <- tryCatch(
    TwoSampleMR::extract_instruments(
      outcomes = id,
      p1 = p1_fallback,
      clump = TRUE,
      r2 = r2,
      kb = kb
    ),
    error = function(e) NULL
  )

  if (is.null(d2) || nrow(d2) == 0) {
    stop("No instruments for exposure: ", id,
         " even at fallback p1=", p1_fallback)
  }
  d2
}

call_associations_safe <- function(variants, ids, proxies = 0, proxy_r2 = 0.8,
                                   assocs_per_request = 32, maf_threshold = 0.3) {
  fml <- names(formals(ieugwasr::associations))
  args <- list(variants = variants, id = ids)

  if ("proxies" %in% fml) args$proxies <- proxies
  if ("r2" %in% fml)  args$r2  <- proxy_r2
  if ("rsq" %in% fml) args$rsq <- proxy_r2
  if ("palindromes" %in% fml) args$palindromes <- 1
  if ("maf_threshold" %in% fml) args$maf_threshold <- maf_threshold
  if ("align_alleles" %in% fml) args$align_alleles <- 1
  if ("assocs_per_request" %in% fml) args$assocs_per_request <- assocs_per_request
  if ("max_ids_per_request" %in% fml) args$max_ids_per_request <- length(ids)

  Sys.sleep(sleep_between_calls)
  do.call(ieugwasr::associations, args)
}

std_assoc <- function(df) {
  df <- df %>% janitor::clean_names()
  if (!"rsid" %in% names(df) && "variant" %in% names(df)) df <- dplyr::rename(df, rsid = variant)
  if (!"effect_allele" %in% names(df) && "ea" %in% names(df)) df$effect_allele <- df$ea
  if (!"other_allele" %in% names(df) && "nea" %in% names(df)) df$other_allele <- df$nea
  if (!"pval" %in% names(df) && "p" %in% names(df)) df$pval <- df$p
  df %>% dplyr::mutate(SNP = as.character(rsid), id = as.character(id))
}

fetch_assoc_cached <- function(prefix, variants, ids, proxies, proxy_r2, assocs_per_request, retry = 3) {
  key <- digest::digest(list(prefix = prefix, variants = variants, ids = ids,
                             proxies = proxies, proxy_r2 = proxy_r2,
                             assocs_per_request = assocs_per_request))
  cache_file <- file.path(cache_dir, paste0(prefix, "_", key, ".rds"))
  if (file.exists(cache_file)) return(readRDS(cache_file))

  for (k in seq_len(retry)) {
    df <- tryCatch(
      call_associations_safe(variants, ids, proxies, proxy_r2, assocs_per_request),
      error = function(e) e
    )
    if (inherits(df, "error")) {
      msg <- conditionMessage(df)
      if (grepl("429|Too many requests|allowance", msg, ignore.case = TRUE)) {
        wait_if_429(msg)
        next
      }
      if (k < retry) {
        Sys.sleep(1 + k)
        next
      }
      stop(msg)
    }
    saveRDS(df, cache_file)
    return(df)
  }
  stop("associations failed after retries")
}

make_exposure_code_map <- function(model_name, exposure_ids, exposure_names) {
  tibble::tibble(
    model = model_name,
    exposure_code = paste0("exposure", seq_along(exposure_ids)),
    exposure_id = exposure_ids,
    exposure_name = exposure_names,
    exposure_label = paste0(exposure_names, " (", exposure_ids, ")")
  )
}

apply_exposure_mapping <- function(ivw_df, map_df) {
  ivw_df <- ivw_df %>% dplyr::mutate(exposure_raw = exposure)

  if (all(grepl("^exposure\\d+$", ivw_df$exposure_raw))) {
    idx <- as.integer(stringr::str_replace(ivw_df$exposure_raw, "^exposure", ""))
    ivw_df$exposure_code <- paste0("exposure", idx)
    out <- ivw_df %>% dplyr::left_join(map_df, by = "exposure_code")
  } else {
    ivw_df$exposure_code <- paste0("exposure", seq_len(nrow(ivw_df)))
    out <- ivw_df %>% dplyr::left_join(map_df, by = "exposure_code")
    miss <- is.na(out$exposure_label)
    if (any(miss)) {
      mm <- stringr::str_match(out$exposure_raw[miss], "^(.*)\\s*\\(([^()]*)\\)\\s*$")
      out$exposure_name[miss]  <- ifelse(!is.na(mm[, 2]), mm[, 2], out$exposure_raw[miss])
      out$exposure_id[miss]    <- ifelse(!is.na(mm[, 3]), mm[, 3], NA_character_)
      out$exposure_label[miss] <- ifelse(!is.na(mm[, 2]) & !is.na(mm[, 3]),
                                         paste0(mm[, 2], " (", mm[, 3], ")"),
                                         out$exposure_raw[miss])
    }
  }

  out %>% dplyr::mutate(exposure = exposure_label)
}

# -------------------------
# 4) Model preparation
# -------------------------
prepare_model <- function(model_name, exposure_ids, exposure_names) {
  message("\n==============================")
  message("Prepare model: ", model_name)
  message("==============================")

  map_df <- make_exposure_code_map(model_name, exposure_ids, exposure_names)

  inst_list <- setNames(vector("list", length(exposure_ids)), exposure_ids)
  for (i in seq_along(exposure_ids)) {
    id <- exposure_ids[i]
    d <- safe_extract_instruments(id)
    if (nrow(d) > max_top_snps_per_exposure) {
      d <- d %>% dplyr::arrange(pval.exposure) %>% dplyr::slice_head(n = max_top_snps_per_exposure)
    }
    inst_list[[id]] <- d
  }

  inst_top <- dplyr::bind_rows(inst_list)
  if (nrow(inst_top) == 0) stop("No instruments extracted for model: ", model_name)

  message("Instruments kept (after topN): ", nrow(inst_top),
          " rows across ", length(exposure_ids), " exposures.")

  union_tbl <- inst_top %>%
    dplyr::group_by(SNP) %>%
    dplyr::summarise(
      pval = min(pval.exposure, na.rm = TRUE),
      contributors = paste(sort(unique(id.exposure)), collapse = ";"),
      .groups = "drop"
    ) %>%
    dplyr::mutate(id = model_name) %>%
    dplyr::transmute(rsid = SNP, pval = pval, id = id, contributors = contributors)

  clump_in <- union_tbl %>% dplyr::transmute(rsid = rsid, pval = pval, id = id)
  clumped <- ieugwasr::ld_clump(clump_in, clump_r2 = clump_r2, clump_kb = clump_kb, pop = pop)
  snps_clumped <- if ("rsid" %in% names(clumped)) clumped$rsid else if ("variant" %in% names(clumped)) clumped$variant else clumped[[1]]
  snps_clumped <- unique(as.character(snps_clumped))

  message("Union SNP: ", nrow(union_tbl), " | After clump: ", length(snps_clumped))

  build_exp_dat <- function(bx_df) {
    eaf_vec <- pull_num(bx_df, c("eaf", "effect_allele_freq", "af", "freq"))
    n_vec   <- pull_num(bx_df, c("n", "samplesize", "sample_size", "total_n"))

    bx_df %>%
      dplyr::transmute(
        SNP,
        beta.exposure = beta,
        se.exposure = se,
        effect_allele.exposure = effect_allele,
        other_allele.exposure  = other_allele,
        eaf.exposure = eaf_vec,
        samplesize.exposure = n_vec,
        pval.exposure = pval,
        id.exposure = id,
        exposure = paste0(unname(map_df$exposure_name[match(id, map_df$exposure_id)]), " (", id, ")")
      ) %>%
      dplyr::distinct(id.exposure, SNP, .keep_all = TRUE)
  }

  # exposure associations: proxies=0 first
  bx0 <- std_assoc(fetch_assoc_cached(
    prefix = paste0("EXP_", model_name, "_p0"),
    variants = snps_clumped, ids = exposure_ids,
    proxies = 0, proxy_r2 = exposure_proxy_r2,
    assocs_per_request = assocs_per_request
  ))
  exp_dat0 <- build_exp_dat(bx0)
  snps_common0 <- exp_dat0 %>%
    dplyr::count(SNP) %>%
    dplyr::filter(n == length(exposure_ids)) %>%
    dplyr::pull(SNP)
  message("Exposure proxies used: 0 | Common SNP: ", length(snps_common0))

  proxies_used <- 0
  exp_dat2 <- exp_dat0
  snps_common <- snps_common0

  if (exposure_use_proxies_if_needed && length(snps_common0) < min_common_snps) {
    message("Common SNP < ", min_common_snps, ", retry exposure proxies=1 ...")
    bx1 <- std_assoc(fetch_assoc_cached(
      prefix = paste0("EXP_", model_name, "_p1"),
      variants = snps_clumped, ids = exposure_ids,
      proxies = 1, proxy_r2 = exposure_proxy_r2,
      assocs_per_request = assocs_per_request
    ))
    exp_dat1 <- build_exp_dat(bx1)
    snps_common1 <- exp_dat1 %>%
      dplyr::count(SNP) %>%
      dplyr::filter(n == length(exposure_ids)) %>%
      dplyr::pull(SNP)
    message("Exposure proxies used: 1 | Common SNP: ", length(snps_common1))

    if (length(snps_common1) >= length(snps_common0)) {
      proxies_used <- 1
      exp_dat2 <- exp_dat1
      snps_common <- snps_common1
    }
  }

  if (length(snps_common) < 3) stop("Too few common SNPs for model: ", model_name)
  exp_dat2 <- exp_dat2 %>% dplyr::filter(SNP %in% snps_common)

  list(
    model = model_name,
    exposure_ids = exposure_ids,
    exposure_names = exposure_names,
    exposure_code_map = map_df,
    inst_top = inst_top,
    union_tbl = union_tbl,
    snps_clumped = snps_clumped,
    snps_common = snps_common,
    exp_dat2 = exp_dat2,
    diagnostics = tibble::tibble(
      model = model_name,
      n_union = nrow(union_tbl),
      n_after_clump = length(snps_clumped),
      n_common = length(snps_common),
      exposure_proxies_used = proxies_used
    )
  )
}

# -------------------------
# 5) Outcome-specific MVMR
# -------------------------
run_outcome <- function(prep, outcome_id) {
  model_name  <- prep$model
  exp_dat2    <- prep$exp_dat2
  snps_common <- prep$snps_common
  map_df      <- prep$exposure_code_map

  message("\nOutcome: ", outcome_id)

  out_dat <- TwoSampleMR::extract_outcome_data(
    snps = snps_common,
    outcomes = outcome_id,
    proxies = outcome_proxies,
    rsq = outcome_rsq,
    align_alleles = 1,
    palindromes = 1,
    maf_threshold = 0.3,
    splitsize = outcome_splitsize,
    proxy_splitsize = outcome_proxy_splitsize
  )

  if (is.null(out_dat) || nrow(out_dat) == 0) stop("Outcome extraction returned 0 rows for ", outcome_id)

  out_dat2 <- out_dat %>%
    dplyr::transmute(
      SNP,
      beta.outcome = beta.outcome,
      se.outcome = se.outcome,
      effect_allele.outcome = effect_allele.outcome,
      other_allele.outcome  = other_allele.outcome,
      eaf.outcome = eaf.outcome,
      samplesize.outcome = samplesize.outcome,
      pval.outcome = pval.outcome,
      id.outcome = outcome_id,
      outcome = outcome
    ) %>%
    dplyr::distinct(SNP, .keep_all = TRUE)

  if (all(is.na(out_dat2$beta.outcome)) || all(is.na(out_dat2$se.outcome))) {
    stop("Outcome beta/se all NA for ", outcome_id)
  }

  keep_snps <- intersect(exp_dat2$SNP, out_dat2$SNP)
  if (length(keep_snps) < 3) stop("Too few overlap SNPs for outcome_id=", outcome_id)

  exp_dat3 <- exp_dat2 %>% dplyr::filter(SNP %in% keep_snps)
  out_dat3 <- out_dat2 %>% dplyr::filter(SNP %in% keep_snps)

  mv <- TwoSampleMR::mv_harmonise_data(exp_dat3, out_dat3, harmonise_strictness = 2)
  final_snps <- rownames(mv$exposure_beta)

  r_input <- MVMR::format_mvmr(
    BXGs   = mv$exposure_beta,
    BYG    = mv$outcome_beta,
    seBXGs = mv$exposure_se,
    seBYG  = mv$outcome_se,
    RSID   = final_snps
  )

  Fmat <- MVMR::strength_mvmr(r_input = r_input, gencov = 0)
  ivw  <- MVMR::ivw_mvmr(r_input = r_input, gencov = 0)

  ivw_df <- as.data.frame(ivw) %>%
    tibble::rownames_to_column("exposure") %>%
    janitor::clean_names() %>%
    dplyr::transmute(
      model = model_name,
      outcome_id = outcome_id,
      exposure,
      beta = estimate,
      se = std_error,
      p = pr_t,
      OR = exp(beta),
      OR_lci95 = exp(beta - 1.96 * se),
      OR_uci95 = exp(beta + 1.96 * se)
    )

  Fvec <- as.numeric(Fmat[1, ])
  names(Fvec) <- colnames(Fmat)
  F_df <- tibble::tibble(exposure = names(Fvec), conditional_F = Fvec)

  out0 <- ivw_df %>%
    dplyr::left_join(F_df, by = "exposure") %>%
    dplyr::left_join(prep$diagnostics, by = "model") %>%
    dplyr::mutate(
      n_overlap = length(keep_snps),
      n_final_harmonised = length(final_snps)
    )

  out <- apply_exposure_mapping(out0, map_df) %>% dplyr::arrange(p)

  # Debug / trace tables
  bx_beta <- as.data.frame(mv$exposure_beta)
  bx_se   <- as.data.frame(mv$exposure_se)
  colnames(bx_beta) <- paste0("beta.", colnames(bx_beta))
  colnames(bx_se)   <- paste0("se.", colnames(bx_se))

  input_tbl <- tibble::tibble(
    SNP = final_snps,
    beta.outcome = mv$outcome_beta,
    se.outcome = mv$outcome_se
  ) %>% dplyr::bind_cols(bx_beta) %>% dplyr::bind_cols(bx_se)

  readr::write_csv(input_tbl, file.path(out_dir, paste0(model_name, "_", outcome_id, "_MVMR_input_table.csv")))
  readr::write_csv(tibble::tibble(model = model_name, outcome_id = outcome_id, SNP = keep_snps),
                   file.path(out_dir, paste0(model_name, "_", outcome_id, "_overlap_snps.csv")))
  readr::write_csv(tibble::tibble(model = model_name, outcome_id = outcome_id, SNP = final_snps),
                   file.path(out_dir, paste0(model_name, "_", outcome_id, "_final_harmonised_snps.csv")))

  out
}

# -------------------------
# 6) Run all models and outcomes
# -------------------------
all_res <- list()
all_diag <- list()
all_maps <- list()
all_union <- list()
all_clumped <- list()
all_common <- list()
error_log <- list()

for (m in names(models)) {
  cfg <- models[[m]]
  prep <- tryCatch(
    prepare_model(m, cfg$exposure_ids, cfg$exposure_names),
    error = function(e) e
  )

  if (inherits(prep, "error")) {
    msg <- conditionMessage(prep)
    warning("Prepare model failed: ", m, " | ", msg)
    error_log[[length(error_log) + 1]] <- tibble::tibble(model = m, outcome_id = NA_character_, stage = "prepare_model", msg = msg)
    next
  }

  all_diag[[m]] <- prep$diagnostics
  all_maps[[m]] <- prep$exposure_code_map
  all_union[[m]] <- prep$union_tbl %>% dplyr::rename(SNP = rsid) %>% dplyr::mutate(model = m)
  all_clumped[[m]] <- tibble::tibble(model = m, SNP = prep$snps_clumped)
  all_common[[m]] <- tibble::tibble(model = m, SNP = prep$snps_common)

  for (oid in outcome_ids) {
    one <- tryCatch(run_outcome(prep, oid), error = function(e) e)
    if (inherits(one, "error")) {
      msg <- conditionMessage(one)
      warning("run_outcome failed: ", m, " | ", oid, " | ", msg)
      error_log[[length(error_log) + 1]] <- tibble::tibble(model = m, outcome_id = oid, stage = "run_outcome", msg = msg)
      next
    }
    all_res[[paste(m, oid, sep = "__")]] <- one
  }
}

# -------------------------
# 7) Combine and export
# -------------------------
res_table <- dplyr::bind_rows(all_res)
diag_table <- dplyr::bind_rows(all_diag)
map_table <- dplyr::bind_rows(all_maps)
union_table <- dplyr::bind_rows(all_union)
clumped_table <- dplyr::bind_rows(all_clumped)
common_table <- dplyr::bind_rows(all_common)
err_df <- dplyr::bind_rows(error_log)

if (nrow(res_table) > 0 && all(c("model", "p") %in% names(res_table))) {
  res_table <- res_table %>%
    dplyr::group_by(model) %>% dplyr::mutate(q_by_model = p.adjust(p, method = "BH")) %>% dplyr::ungroup() %>%
    dplyr::mutate(q_all = p.adjust(p, method = "BH"))
}

readr::write_csv(res_table, file.path(out_dir, "MVMR_results_all.csv"))
readr::write_csv(diag_table, file.path(out_dir, "Model_diagnostics.csv"))
readr::write_csv(map_table, file.path(out_dir, "Exposure_code_map.csv"))
readr::write_csv(union_table, file.path(out_dir, "SNP_union.csv"))
readr::write_csv(clumped_table, file.path(out_dir, "SNP_clumped.csv"))
readr::write_csv(common_table, file.path(out_dir, "SNP_common.csv"))
if (nrow(err_df) > 0) readr::write_csv(err_df, file.path(out_dir, "Error_log.csv"))

writexl::write_xlsx(
  list(
    MVMR_results = res_table,
    Model_diagnostics = diag_table,
    Exposure_code_map = map_table,
    SNP_union = union_table,
    SNP_clumped = clumped_table,
    SNP_common = common_table,
    Error_log = err_df
  ),
  path = file.path(out_dir, "MVMR_results_all.xlsx")
)

message("\nDone. Outputs in: ", normalizePath(out_dir))
