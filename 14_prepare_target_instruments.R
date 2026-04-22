# ============================================================
# 14_prepare_target_instruments.R
# Standardize merged/article/online target IV files
# ============================================================

source("12_config_drug_target.R")
source("13_utils_drug_target_common.R")

check_packages(PKGS_REQUIRED)
ensure_jwt(JWT)

get_instrument_paths <- function(target){
  tibble::tibble(
    target = target,
    merged  = find_iv_file(file.path(TARGET_IV_DIR_MERGED, target),  target),
    article = find_iv_file(file.path(TARGET_IV_DIR_ARTICLE, target), target),
    online  = find_iv_file(file.path(TARGET_IV_DIR_ONLINE, target),  target)
  )
}

all_paths <- dplyr::bind_rows(lapply(TARGETS_ALL, get_instrument_paths))

manifest_rows <- list()
prepared <- list()

for(i in seq_len(nrow(all_paths))){
  target <- all_paths$target[i]
  for(source in c("merged","article","online")){
    path <- all_paths[[source]][i]
    if(is.na(path) || path == "") next

    exp_dat <- tryCatch(read_instruments_file(path, exposure_name = target), error=function(e) NULL)
    if(is.null(exp_dat)) next

    manifest_rows[[length(manifest_rows) + 1]] <- tibble::tibble(
      target = target,
      source = source,
      path = path,
      file_ext = tolower(tools::file_ext(path)),
      n_snps = nrow(exp_dat)
    )
    prepared[[paste(target, source, sep="__")]] <- exp_dat
  }
}

manifest <- dplyr::bind_rows(manifest_rows)

dir.create(OUT_PREP, recursive = TRUE, showWarnings = FALSE)
safe_write_xlsx(list(
  iv_manifest = manifest
), file.path(OUT_PREP, "target_iv_manifest.xlsx"))

for(nm in names(prepared)){
  out_path <- file.path(OUT_PREP, paste0(nm, ".xlsx"))
  safe_write_xlsx(list(exposure = prepared[[nm]]), out_path)
}

message("Prepared target IVs saved to: ", OUT_PREP)
