# ============================================================
# 08_colocalization_workflow.R
# Region-based coloc analysis for target locus vs outcome / metabolite
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(PKGS_REQUIRED)
ensure_jwt(JWT)

suppressPackageStartupMessages({
  library(coloc)
  library(ieugwasr)
  library(dplyr)
  library(readxl)
})

if(!file.exists(COLOC_PAIR_MANIFEST)){
  stop("Please prepare coloc pair manifest at: ", COLOC_PAIR_MANIFEST)
}

pair_manifest <- readxl::read_xlsx(COLOC_PAIR_MANIFEST)

fetch_region <- function(id, chr, pos, window_bp, jwt){
  region <- sprintf("%s:%s-%s", chr, pos - window_bp, pos + window_bp)
  out <- tryCatch(
    ieugwasr::associations(id = id, variants = NULL, region = region, opengwas_jwt = jwt),
    error = function(e) NULL
  )
  out
}

coloc_rows <- list()

for(i in seq_len(nrow(pair_manifest))){
  target  <- pair_manifest$target[i]
  trait2  <- pair_manifest$trait2_id[i]
  label2  <- pair_manifest$trait2_label[i]
  chr     <- pair_manifest$chr[i]
  pos     <- pair_manifest$pos[i]
  type2   <- pair_manifest$analysis_type[i]

  trait1 <- pair_manifest$trait1_id[i]
  type1g <- pair_manifest$trait1_type[i]
  type2g <- pair_manifest$trait2_type[i]
  s1     <- if("trait1_s" %in% names(pair_manifest)) pair_manifest$trait1_s[i] else NA
  s2     <- if("trait2_s" %in% names(pair_manifest)) pair_manifest$trait2_s[i] else NA

  d1 <- fetch_region(trait1, chr, pos, COLOC_WINDOW_BP, JWT)
  d2 <- fetch_region(trait2, chr, pos, COLOC_WINDOW_BP, JWT)
  if(is.null(d1) || is.null(d2) || nrow(d1) == 0 || nrow(d2) == 0) next

  d <- dplyr::inner_join(
    d1 %>% dplyr::rename(rsid = rsid, beta_1 = beta, se_1 = se, eaf_1 = eaf, p_1 = p),
    d2 %>% dplyr::rename(rsid = rsid, beta_2 = beta, se_2 = se, eaf_2 = eaf, p_2 = p),
    by = "rsid"
  )
  if(nrow(d) < 50) next

  ds1 <- list(
    snp = d$rsid,
    beta = d$beta_1,
    varbeta = d$se_1^2,
    MAF = pmin(d$eaf_1, 1-d$eaf_1),
    pvalues = d$p_1,
    type = type1g
  )
  if(type1g == "cc") ds1$s <- s1

  ds2 <- list(
    snp = d$rsid,
    beta = d$beta_2,
    varbeta = d$se_2^2,
    MAF = pmin(d$eaf_2, 1-d$eaf_2),
    pvalues = d$p_2,
    type = type2g
  )
  if(type2g == "cc") ds2$s <- s2

  coloc_res <- tryCatch(
    coloc::coloc.abf(dataset1 = ds1, dataset2 = ds2,
                     p1 = COLOC_PRIORS$p1, p2 = COLOC_PRIORS$p2, p12 = COLOC_PRIORS$p12),
    error = function(e) NULL
  )
  if(is.null(coloc_res)) next

  coloc_rows[[length(coloc_rows) + 1]] <- tibble::tibble(
    target = target,
    trait2_id = trait2,
    trait2_label = label2,
    analysis_type = type2,
    nsnp_shared = nrow(d),
    PP_H0 = coloc_res$summary["PP.H0.abf"],
    PP_H1 = coloc_res$summary["PP.H1.abf"],
    PP_H2 = coloc_res$summary["PP.H2.abf"],
    PP_H3 = coloc_res$summary["PP.H3.abf"],
    PP_H4 = coloc_res$summary["PP.H4.abf"]
  )
}

coloc_df <- dplyr::bind_rows(coloc_rows)

safe_write_xlsx(list(
  coloc_summary = coloc_df
), file.path(OUT_COLOC, "coloc_summary.xlsx"))

message("Colocalization summary written to: ", file.path(OUT_COLOC, "coloc_summary.xlsx"))
