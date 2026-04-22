# =========================================================
# 05_result2_bwmr_validation.R
# Result2: BWMR validation for IVW-positive pairs
# =========================================================
source("01_config_result1_result2.R")
source("02_utils_result1_result2.R")

suppressPackageStartupMessages({
  library(dplyr); library(data.table); library(purrr)
})

# ---- helpers to support different BWMR package signatures ----
require_bwmr <- function() {
  if (!requireNamespace("BWMR", quietly = TRUE)) {
    stop("Package 'BWMR' is not installed. Please install it first.\n",
         "Example: remotes::install_github('jiazhao97/BWMR') or the version you used originally.")
  }
}

extract_bwmr_stats <- function(res) {
  nm <- names(res)
  beta_candidates <- c("beta","Beta","b","bhat","beta.hat","estimate")
  se_candidates   <- c("se","SE","sd","beta.se","se_beta")
  p_candidates    <- c("p.value","p","P","pval","P_value")
  beta <- se <- p <- NA_real_

  beta_name <- beta_candidates[beta_candidates %in% nm][1]
  se_name   <- se_candidates[se_candidates %in% nm][1]
  p_name    <- p_candidates[p_candidates %in% nm][1]

  if (!is.na(beta_name)) beta <- as.numeric(res[[beta_name]][1])
  if (!is.na(se_name))   se   <- as.numeric(res[[se_name]][1])
  if (!is.na(p_name))    p    <- as.numeric(res[[p_name]][1])

  if (is.na(p) && !is.na(beta) && !is.na(se) && se > 0) {
    z <- beta / se
    p <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
  }

  tibble::tibble(
    b = beta,
    se = se,
    pval = p,
    or = ifelse(is.na(beta), NA_real_, exp(beta)),
    or_lci95 = ifelse(is.na(beta) | is.na(se), NA_real_, exp(beta - 1.96 * se)),
    or_uci95 = ifelse(is.na(beta) | is.na(se), NA_real_, exp(beta + 1.96 * se))
  )
}

run_bwmr_once <- function(hdat) {
  require_bwmr()

  fn <- get("BWMR", envir = asNamespace("BWMR"))
  formal_names <- names(formals(fn))

  bx <- hdat$beta.exposure
  by <- hdat$beta.outcome
  sx <- hdat$se.exposure
  sy <- hdat$se.outcome

  args <- list()

  # common signatures used in different BWMR implementations
  if ("gammahat" %in% formal_names) args$gammahat <- bx
  if ("Gammahat" %in% formal_names) args$Gammahat <- by
  if ("sigmaX" %in% formal_names)   args$sigmaX   <- sx
  if ("sigmaY" %in% formal_names)   args$sigmaY   <- sy

  if ("bx" %in% formal_names)       args$bx <- bx
  if ("by" %in% formal_names)       args$by <- by
  if ("bxse" %in% formal_names)     args$bxse <- sx
  if ("byse" %in% formal_names)     args$byse <- sy

  if ("R0" %in% formal_names)       args$R0 <- diag(length(bx))
  if ("R" %in% formal_names)        args$R  <- diag(length(bx))
  if ("LD" %in% formal_names)       args$LD <- diag(length(bx))

  res <- do.call(fn, args)
  extract_bwmr_stats(res)
}

# ---- read IVW positive pairs ----
ivw_pos <- data.table::fread(
  file.path(CFG$output_dir, "result2", "result2_ivw_positive_pairs.csv"),
  data.table = FALSE
)

# also keep all-method table for later merge
mr_all <- data.table::fread(
  file.path(CFG$output_dir, "result2", "result2_all_methods_long.csv"),
  data.table = FALSE
)

bwmr_res <- purrr::map_dfr(seq_len(nrow(ivw_pos)), function(i) {
  row <- ivw_pos[i, ]

  hdat <- read_harmonised_csv(
    exposure_label = row$exposure,
    exposure_id = row$exposure_id,
    outcome_id = row$outcome_id
  )
  if (is.null(hdat) || nrow(hdat) == 0) return(NULL)

  out <- tryCatch(run_bwmr_once(hdat), error = function(e) {
    message("BWMR failed for ", row$exposure, " -> ", row$outcome_id, " | ", e$message)
    tibble::tibble(b = NA_real_, se = NA_real_, pval = NA_real_,
                   or = NA_real_, or_lci95 = NA_real_, or_uci95 = NA_real_)
  })

  dplyr::bind_cols(
    tibble::tibble(
      exposure = row$exposure,
      exposure_id = row$exposure_id,
      outcome = row$outcome,
      outcome_id = row$outcome_id,
      dataset_tag = row$dataset_tag,
      method = "BWMR",
      nsnp = row$nsnp
    ),
    out
  )
})

# TSMR long = all methods for IVW positive pairs + BWMR
pair_keys <- ivw_pos %>% distinct(exposure_id, outcome_id)
tsmr_long <- mr_all %>%
  semi_join(pair_keys, by = c("exposure_id", "outcome_id")) %>%
  bind_rows(bwmr_res) %>%
  arrange(exposure_id, outcome_id, method)

data.table::fwrite(bwmr_res, file.path(CFG$output_dir, "result2", "result2_bwmr_results.csv"))
data.table::fwrite(tsmr_long, file.path(CFG$output_dir, "result2", "result2_tsmr_long.csv"))

message("BWMR validation finished.")
