# ============================================================
# 05_drug_target_sensitivity_MR.R
# Sensitivity MR:
#   1) strict LD-independent clumping
#   2) LD-aware correlated MR on relaxed SNP sets
#   3) diagnostics
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(PKGS_REQUIRED)
ensure_jwt(JWT)

manifest <- readxl::read_xlsx(file.path(OUT_PREP, "target_iv_manifest.xlsx"), sheet = "iv_manifest")

make_posdef_corr <- function(R, ridge_eps=1e-6){
  R <- as.matrix(R)
  R <- (R + t(R)) / 2
  diag(R) <- 1
  R[is.na(R)] <- 0
  ok <- TRUE
  tryCatch({ chol(R) }, error=function(e) ok <<- FALSE)
  if(ok){
    R <- R + diag(ridge_eps, nrow(R))
    diag(R) <- 1
    return(R)
  }
  npd <- tryCatch(Matrix::nearPD(R, corr = TRUE), error=function(e) NULL)
  if(!is.null(npd)){
    R2 <- as.matrix(npd$mat)
    R2 <- (R2 + t(R2))/2
    diag(R2) <- 1
    R2[is.na(R2)] <- 0
    R2 <- R2 + diag(ridge_eps, nrow(R2))
    diag(R2) <- 1
    return(R2)
  }
  R2 <- R + diag(max(ridge_eps, 1e-4), nrow(R))
  diag(R2) <- 1
  R2
}

get_ld_aligned <- function(snps, effect_alleles, pop="EUR", jwt){
  if(length(snps) < 2) return(NULL)
  ld_raw <- tryCatch(
    ieugwasr::ld_matrix(snps, with_alleles = TRUE, pop = pop, opengwas_jwt = jwt),
    error=function(e) NULL
  )
  if(is.null(ld_raw)) return(NULL)

  nm <- colnames(ld_raw)
  rsid <- sub("_(.+)$", "", nm)
  allele_ld <- sub("^.+_", "", nm)

  name_map <- vapply(snps, function(s){
    idx <- which(rsid == s)
    if(length(idx) == 0) return(NA_character_)
    nm[idx[1]]
  }, character(1))

  keep <- !is.na(name_map)
  if(sum(keep) < 2) return(NULL)

  snps2 <- snps[keep]
  eff2  <- effect_alleles[keep]
  nm2   <- name_map[keep]

  R0 <- ld_raw[nm2, nm2, drop=FALSE]
  a0 <- allele_ld[match(nm2, nm)]
  flip <- ifelse(toupper(eff2) == toupper(a0), 1, -1)
  D <- diag(flip)
  R <- D %*% R0 %*% D
  rownames(R) <- snps2
  colnames(R) <- snps2
  list(R = as.matrix(R), snps = snps2)
}

run_ld_aware_safe <- function(hdat, R, ridge_eps=1e-6){
  if(is.null(hdat) || nrow(hdat) < 2){
    return(list(success=FALSE, nsnp=0L, error="hdat<2", ivw=NULL))
  }

  h2 <- hdat %>%
    dplyr::arrange(pval.exposure) %>%
    dplyr::distinct(SNP, .keep_all = TRUE) %>%
    dplyr::filter(
      is.finite(beta.exposure), is.finite(se.exposure), se.exposure > 0,
      is.finite(beta.outcome), is.finite(se.outcome), se.outcome > 0
    )

  snps_in <- intersect(h2$SNP, rownames(R))
  h2 <- h2 %>% dplyr::filter(SNP %in% snps_in)
  if(nrow(h2) < 2){
    return(list(success=FALSE, nsnp=nrow(h2), error="after_filter<2", ivw=NULL))
  }

  R2 <- R[h2$SNP, h2$SNP, drop=FALSE]
  R2 <- make_posdef_corr(R2, ridge_eps = ridge_eps)

  mr_in <- MendelianRandomization::mr_input(
    bx = h2$beta.exposure, bxse = h2$se.exposure,
    by = h2$beta.outcome,  byse = h2$se.outcome,
    snps = h2$SNP,
    correlation = R2
  )

  ivw_obj <- tryCatch(
    MendelianRandomization::mr_ivw(mr_in, model = "random", correl = TRUE),
    error=function(e) NULL
  )
  if(is.null(ivw_obj)){
    return(list(success=FALSE, nsnp=nrow(h2), error="mr_ivw_failed", ivw=NULL))
  }
  list(success=TRUE, nsnp=nrow(h2), error=NA_character_, ivw=ivw_obj)
}

tidy_mr_object <- function(obj, method_label, target, source, outcome_id, snp_set){
  if(is.null(obj)) return(NULL)
  sn <- slotNames(obj)
  get_slot <- function(name){
    if(name %in% sn) return(slot(obj, name))
    NA
  }
  b  <- as.numeric(get_slot("Estimate"))
  se <- as.numeric(get_slot("StdError"))
  p  <- as.numeric(get_slot("Pvalue"))
  ns <- get_slot("SNPs")
  nsnp <- if(length(ns) == 1 && is.numeric(ns)) as.numeric(ns) else length(ns)

  data.frame(
    target = target,
    source = source,
    outcome_id = outcome_id,
    outcome_name = OUTCOME_LABELS[outcome_id],
    snp_set = snp_set,
    method = method_label,
    nsnp = nsnp,
    b = b,
    se = se,
    pval = p,
    or = exp(b),
    or_lci95 = exp(b - 1.96 * se),
    or_uci95 = exp(b + 1.96 * se),
    stringsAsFactors = FALSE
  )
}

std_rows <- list()
ld_rows  <- list()
diag_rows <- list()

for(i in seq_len(nrow(manifest))){
  target <- manifest$target[i]
  source <- manifest$source[i]
  file_path <- file.path(OUT_PREP, paste0(target, "__", source, ".xlsx"))
  if(!file.exists(file_path)) next
  exp_raw <- readxl::read_xlsx(file_path, sheet = "exposure")

  exp_relaxed <- safe_clump(exp_raw, r2=CLUMP_RELAXED_R2, kb=CLUMP_RELAXED_KB, pop=POP_REF)
  indep_info  <- pick_indep_set(exp_raw, r2_grid=CLUMP_STRICT_R2_GRID, kb=CLUMP_STRICT_KB, pop=POP_REF)
  exp_indep   <- indep_info$dat

  snps_union <- unique(c(exp_relaxed$SNP, exp_indep$SNP))
  out_union <- extract_outcomes_safe(snps_union, OUTCOME_IDS_ALL, jwt = JWT, proxies = USE_PROXIES, rsq = PROXY_RSQ)
  if(is.null(out_union) || nrow(out_union) == 0) next

  h_relaxed_all <- harmonise_safe(exp_relaxed, out_union %>% dplyr::filter(SNP %in% exp_relaxed$SNP))
  h_indep_all   <- harmonise_safe(exp_indep,   out_union %>% dplyr::filter(SNP %in% exp_indep$SNP))

  ld_info <- NULL
  if(DO_LD_AWARE && nrow(exp_relaxed) >= 2){
    ld_info <- get_ld_aligned(exp_relaxed$SNP, exp_relaxed$effect_allele.exposure, pop=POP_REF, jwt=JWT)
  }

  for(outcome_id in OUTCOME_IDS_ALL){
    h_indep <- if(!is.null(h_indep_all)) h_indep_all %>% dplyr::filter(id.outcome == outcome_id) else NULL
    h_relaxed <- if(!is.null(h_relaxed_all)) h_relaxed_all %>% dplyr::filter(id.outcome == outcome_id) else NULL

    if(!is.null(h_indep) && nrow(h_indep) > 0){
      nsnp <- length(unique(h_indep$SNP))
      method_list <- if(nsnp == 1) c("mr_wald_ratio") else if(nsnp == 2) c("mr_ivw_mre") else c("mr_ivw_mre")
      res <- tryCatch(TwoSampleMR::mr(h_indep, method_list = method_list), error=function(e) NULL)
      if(!is.null(res)){
        res_or <- TwoSampleMR::generate_odds_ratios(res) %>%
          dplyr::mutate(
            target = target,
            source = source,
            outcome_id = outcome_id,
            outcome_name = OUTCOME_LABELS[outcome_id],
            snp_set = paste0("strict_", indep_info$mode, "_r2_", indep_info$picked_r2)
          )
        std_rows[[length(std_rows) + 1]] <- res_or
      }
    }

    ld_attempt <- FALSE
    ld_success <- FALSE
    ld_nsnp <- NA_integer_
    ld_error <- NA_character_

    if(DO_LD_AWARE && !is.null(ld_info) && !is.null(h_relaxed) && nrow(h_relaxed) >= 2){
      ld_attempt <- TRUE
      ldr <- run_ld_aware_safe(h_relaxed, ld_info$R, ridge_eps = LD_RIDGE_EPS)
      ld_success <- isTRUE(ldr$success)
      ld_nsnp <- ldr$nsnp
      ld_error <- ldr$error
      if(ld_success){
        ld_rows[[length(ld_rows) + 1]] <- tidy_mr_object(
          ldr$ivw, "LD-aware IVW", target, source, outcome_id,
          paste0("relaxed_r2_", CLUMP_RELAXED_R2, "_kb_", CLUMP_RELAXED_KB)
        )
      }
    }

    diag_rows[[length(diag_rows) + 1]] <- tibble::tibble(
      target = target,
      source = source,
      outcome_id = outcome_id,
      outcome_name = OUTCOME_LABELS[outcome_id],
      n_exp_raw = nrow(exp_raw),
      n_relaxed = nrow(exp_relaxed),
      n_indep   = nrow(exp_indep),
      n_h_relaxed = if(is.null(h_relaxed)) 0L else nrow(h_relaxed),
      n_h_indep   = if(is.null(h_indep)) 0L else nrow(h_indep),
      ldaware_attempted = ld_attempt,
      ldaware_success   = ld_success,
      ldaware_nsnp_used = ld_nsnp,
      ldaware_error     = ld_error
    )
  }
}

strict_df <- dplyr::bind_rows(std_rows) %>%
  add_fdr_by_group(p_col = "pval", group_cols = c("target","source","method"), out_col = "q_fdr_subtypes", only_subtypes = TRUE)

ld_df <- dplyr::bind_rows(ld_rows) %>%
  add_fdr_by_group(p_col = "pval", group_cols = c("target","source","method"), out_col = "q_fdr_subtypes", only_subtypes = TRUE)

diag_df <- dplyr::bind_rows(diag_rows)

safe_write_xlsx(list(
  strict_indep = strict_df,
  ld_aware = ld_df,
  diagnostics = diag_df
), file.path(OUT_MR_SENS, "drug_target_sensitivity_results.xlsx"))

message("Sensitivity MR complete: ", file.path(OUT_MR_SENS, "drug_target_sensitivity_results.xlsx"))
