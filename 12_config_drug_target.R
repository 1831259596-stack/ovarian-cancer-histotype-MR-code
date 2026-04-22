# ============================================================
# 12_config_drug_target.R
# Central configuration for the drug-target MR chapter
# ============================================================

PROJECT_ROOT <- "PATH/TO/YOUR/PROJECT"
DIR_DATA     <- file.path(PROJECT_ROOT, "data")
DIR_OUTPUT   <- file.path(PROJECT_ROOT, "outputs")
dir.create(DIR_OUTPUT, recursive = TRUE, showWarnings = FALSE)

# Put OPENGWAS_JWT in .Renviron for safety
JWT <- Sys.getenv("OPENGWAS_JWT")

PKGS_REQUIRED <- c(
  "dplyr","tibble","tidyr","stringr","purrr","readxl","openxlsx",
  "TwoSampleMR","ieugwasr","MendelianRandomization","Matrix","coloc",
  "ggplot2","scales","data.table"
)

TARGETS_ALL  <- c("PPARG","DPP4","GLP1R","INSR","SLC5A2","ABCC8+KCNJ11","ETFDH","GPD2","PRKAB1")
TARGETS_MAIN <- c("PPARG","DPP4","ABCC8+KCNJ11")

OUTCOME_IDS_OVERALL <- c("ieu-a-1120", "ieu-b-4963")
OUTCOME_IDS_SUBTYPE <- c(
  "ieu-a-1121","ieu-a-1122","ieu-a-1123","ieu-a-1124","ieu-a-1125",
  "ieu-a-1228","ieu-a-1229","ieu-a-1230","ieu-a-1231","ieu-a-1232","ieu-a-1233"
)
OUTCOME_IDS_ALL <- c(OUTCOME_IDS_OVERALL, OUTCOME_IDS_SUBTYPE)

OUTCOME_LABELS <- c(
  "ieu-a-1120" = "Ovarian cancer",
  "ieu-b-4963" = "Ovarian cancer (OCAC)",
  "ieu-a-1121" = "High-grade serous ovarian cancer",
  "ieu-a-1122" = "Low-grade serous ovarian cancer",
  "ieu-a-1123" = "Invasive mucinous ovarian cancer",
  "ieu-a-1124" = "Clear cell ovarian cancer",
  "ieu-a-1125" = "Endometrioid ovarian cancer",
  "ieu-a-1228" = "Serous ovarian cancer: HG+LG",
  "ieu-a-1229" = "Serous ovarian cancer: LG+LMP",
  "ieu-a-1230" = "Serous ovarian cancer: LMP",
  "ieu-a-1231" = "Mucinous ovarian cancer: invasive+LMP",
  "ieu-a-1232" = "Low malignant potential mucinous ovarian cancer",
  "ieu-a-1233" = "Low malignant potential ovarian cancer"
)

TARGET_IV_DIR_MERGED  <- file.path(DIR_DATA, "target_iv", "merged")
TARGET_IV_DIR_ARTICLE <- file.path(DIR_DATA, "target_iv", "article")
TARGET_IV_DIR_ONLINE  <- file.path(DIR_DATA, "target_iv", "online")

POP_REF <- "EUR"
USE_PROXIES <- FALSE
PROXY_RSQ   <- 0.8

# relaxed main analysis
CLUMP_RELAXED_R2 <- 0.3
CLUMP_RELAXED_KB <- 100

# strict sensitivity analysis
CLUMP_STRICT_R2_GRID <- c(0.001, 0.01, 0.05, 0.1)
CLUMP_STRICT_KB      <- 10000

# LD-aware sensitivity
DO_LD_AWARE    <- TRUE
LD_RIDGE_EPS   <- 1e-6

# Metabolite screening
METABOLITE_MANIFEST_PATH <- file.path(DIR_DATA, "metabolite_manifest", "metabolite_manifest.xlsx")

# Colocalization
COLOC_PAIR_MANIFEST <- file.path(DIR_DATA, "coloc", "coloc_pair_manifest.xlsx")
COLOC_WINDOW_BP <- 500000
COLOC_PRIORS <- list(p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)

# Output directories
OUT_PREP      <- file.path(DIR_OUTPUT, "01_prepared_inputs")
OUT_MR_MAIN   <- file.path(DIR_OUTPUT, "02_drug_target_main_mr")
OUT_MR_SENS   <- file.path(DIR_OUTPUT, "03_drug_target_sensitivity")
OUT_TM_SCREEN <- file.path(DIR_OUTPUT, "04_target_metabolite_screen")
OUT_TRIANGLE  <- file.path(DIR_OUTPUT, "05_target_metabolite_outcome")
OUT_COLOC     <- file.path(DIR_OUTPUT, "06_coloc")
OUT_PLOTS     <- file.path(DIR_OUTPUT, "07_plots")

dir.create(OUT_PREP, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_MR_MAIN, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_MR_SENS, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TM_SCREEN, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TRIANGLE, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_COLOC, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PLOTS, recursive = TRUE, showWarnings = FALSE)
