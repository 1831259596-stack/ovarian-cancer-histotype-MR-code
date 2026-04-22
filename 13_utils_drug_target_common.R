# ============================================================
# 13_utils_drug_target_common.R
# Shared helper functions
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readxl)
  library(openxlsx)
  library(TwoSampleMR)
  library(ieugwasr)
  library(MendelianRandomization)
  library(Matrix)
})

check_packages <- function(pkgs){
  miss <- pkgs[!vapply(pkgs, requireNamespace, FUN.VALUE = logical(1), quietly = TRUE)]
  if(length(miss) > 0){
    stop("Missing packages: ", paste(miss, collapse = ", "))
  }
}

ensure_jwt <- function(jwt){
  if(is.null(jwt) || is.na(jwt) || jwt == "" || nchar(jwt) < 20){
    stop("OpenGWAS JWT is missing or invalid. Please set OPENGWAS_JWT in .Renviron.")
  }
}

find_iv_file <- function(target_dir, target, exts = c("xlsx","txt","csv")){
  if(!dir.exists(target_dir)) return(NA_character_)
  files <- list.files(target_dir, full.names = TRUE)
  if(length(files) == 0) return(NA_character_)
  keep <- files[tolower(tools::file_ext(files)) %in% tolower(exts)]
  if(length(keep) == 0) return(NA_character_)
  base <- tools::file_path_sans_ext(basename(keep))
  idx <- which(tolower(base) == tolower(target))
  if(length(idx) > 0) return(keep[idx[1]])
  keep[1]
}

looks_like_twosample_exposure_csv <- function(df){
  req <- c("SNP","beta.exposure","se.exposure","pval.exposure",
           "effect_allele.exposure","other_allele.exposure","chr.exposure","pos.exposure")
  all(req %in% names(df))
}

standardize_exposure <- function(x, exposure_name){
  cn <- names(x)
  pick <- function(keys){
    hit <- intersect(keys, cn)
    if(length(hit) == 0) return(NA_character_)
    hit[1]
  }

  cSNP <- pick(c("SNP","rsid","RSID","variant","rsID"))
  cCHR <- pick(c("CHR","chr","chrom","chromosome"))
  cBP  <- pick(c("BP","pos","position","bp","base_pair_location"))
  cEA  <- pick(c("Effect_allele","EA","effect_allele","effectAllele","A1","ALT","alt"))
  cOA  <- pick(c("Other_allele","OA","other_allele","otherAllele","A2","REF","ref"))
  cB   <- pick(c("Beta","beta","BETA","effect","b"))
  cSE  <- pick(c("SE","se","SEbeta","stderr","StdErr","standard_error"))
  cP   <- pick(c("P","p","PVAL","pval","p_value","P-value","pvalue"))

  needed <- c(cSNP,cCHR,cBP,cEA,cOA,cB,cSE,cP)
  if(any(is.na(needed))){
    stop("Instrument file missing required columns. Found: ", paste(cn, collapse=", "))
  }

  tibble(
    SNP = as.character(x[[cSNP]]),
    chr.exposure = as.integer(x[[cCHR]]),
    pos.exposure = as.integer(x[[cBP]]),
    effect_allele.exposure = as.character(x[[cEA]]),
    other_allele.exposure  = as.character(x[[cOA]]),
    beta.exposure = as.numeric(x[[cB]]),
    se.exposure   = as.numeric(x[[cSE]]),
    pval.exposure = as.numeric(x[[cP]]),
    eaf.exposure = NA_real_,
    samplesize.exposure = NA_real_,
    exposure = exposure_name,
    id.exposure = exposure_name,
    chr_name = as.integer(x[[cCHR]]),
    chrom_start = as.integer(x[[cBP]])
  ) %>%
    filter(!is.na(SNP), SNP != "") %>%
    arrange(pval.exposure) %>%
    distinct(SNP, .keep_all = TRUE)
}

read_instruments_file <- function(path, exposure_name){
  ext <- tolower(tools::file_ext(path))
  if(ext == "xlsx"){
    x <- readxl::read_xlsx(path)
    return(standardize_exposure(x, exposure_name))
  }
  if(ext == "txt"){
    x <- read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    return(standardize_exposure(x, exposure_name))
  }
  if(ext == "csv"){
    x <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    if(looks_like_twosample_exposure_csv(x)){
      out <- x %>%
        transmute(
          SNP = .data$SNP,
          beta.exposure = as.numeric(.data$beta.exposure),
          se.exposure   = as.numeric(.data$se.exposure),
          pval.exposure = as.numeric(.data$pval.exposure),
          effect_allele.exposure = as.character(.data$effect_allele.exposure),
          other_allele.exposure  = as.character(.data$other_allele.exposure),
          eaf.exposure = if("eaf.exposure" %in% names(x)) as.numeric(.data$eaf.exposure) else NA_real_,
          chr.exposure = as.integer(.data$chr.exposure),
          pos.exposure = as.integer(.data$pos.exposure),
          samplesize.exposure = if("samplesize.exposure" %in% names(x)) as.numeric(.data$samplesize.exposure) else NA_real_,
          exposure = exposure_name,
          id.exposure = exposure_name,
          chr_name = as.integer(.data$chr.exposure),
          chrom_start = as.integer(.data$pos.exposure)
        ) %>%
        arrange(pval.exposure) %>%
        distinct(SNP, .keep_all = TRUE)
      return(out)
    } else {
      return(standardize_exposure(x, exposure_name))
    }
  }
  stop("Unsupported IV file type: ", path)
}

safe_clump <- function(exposure_dat, r2, kb, pop="EUR"){
  dat <- exposure_dat %>%
    filter(!is.na(pval.exposure), !is.na(chr.exposure), !is.na(pos.exposure)) %>%
    mutate(pval.exposure = as.numeric(pval.exposure))
  if(nrow(dat) <= 1) return(dat)
  out <- tryCatch(
    TwoSampleMR::clump_data(dat, clump_r2 = r2, clump_kb = kb, pop = pop),
    error = function(e){
      message("clump_data failed, returning unclumped set: ", e$message)
      dat
    }
  )
  out %>% arrange(pval.exposure) %>% distinct(SNP, .keep_all = TRUE)
}

pick_indep_set <- function(exposure_dat, r2_grid=c(0.001,0.01,0.05,0.1), kb=10000, pop="EUR"){
  for(r2 in r2_grid){
    cl <- safe_clump(exposure_dat, r2=r2, kb=kb, pop=pop)
    if(nrow(cl) >= 2){
      return(list(dat=cl, picked_r2=r2, picked_kb=kb, mode="clumped"))
    }
  }
  lead <- exposure_dat %>% arrange(pval.exposure) %>% slice(1)
  list(dat=lead, picked_r2=NA_real_, picked_kb=kb, mode="lead_only")
}

extract_outcomes_safe <- function(snps, outcomes, jwt, proxies=FALSE, rsq=0.8){
  req <- c("SNP","id.outcome","outcome","beta.outcome","se.outcome",
           "effect_allele.outcome","other_allele.outcome")
  out <- tryCatch(
    TwoSampleMR::extract_outcome_data(snps = snps, outcomes = outcomes, proxies = proxies, rsq = rsq, opengwas_jwt = jwt),
    error = function(e) NULL
  )
  if(is.null(out)) return(NULL)
  if(!all(req %in% names(out))) return(NULL)
  out
}

harmonise_safe <- function(exp_dat, out_dat){
  tryCatch(TwoSampleMR::harmonise_data(exp_dat, out_dat, action = 2), error=function(e) NULL)
}

calc_F_stat <- function(beta, se){
  (beta / se)^2
}

add_fdr_by_group <- function(df, p_col = "pval", group_cols = c("target","source","method"), out_col = "q_fdr_subtypes", only_subtypes = TRUE){
  p_col <- rlang::sym(p_col)
  df %>%
    group_by(across(all_of(group_cols))) %>%
    group_modify(~{
      d <- .x
      d[[out_col]] <- NA_real_
      idx <- if(only_subtypes) !(d$outcome_id %in% c("ieu-a-1120","ieu-b-4963")) else rep(TRUE, nrow(d))
      if(sum(idx) > 0){
        d[[out_col]][idx] <- p.adjust(d[[rlang::as_string(p_col)]][idx], method = "fdr")
      }
      d
    }) %>%
    ungroup()
}

safe_write_xlsx <- function(named_list, path){
  wb <- openxlsx::createWorkbook()
  for(nm in names(named_list)){
    openxlsx::addWorksheet(wb, nm)
    openxlsx::writeData(wb, nm, named_list[[nm]])
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}
