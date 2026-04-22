# =========================================================
# 01_config_result1_result2.R
# Result1 + Result2 configuration
# =========================================================

suppressPackageStartupMessages({
  pkgs <- c(
    "dplyr","tidyr","purrr","stringr","readxl","writexl","data.table",
    "ggplot2","scales","tibble","jsonlite","TwoSampleMR","ieugwasr"
  )
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss) > 0) {
    message("Please install missing packages: ", paste(miss, collapse = ", "))
  }
})

# ---------- API ----------
Sys.setenv(IEUGWASR_API = "https://api.opengwas.io/api/")
options(ieugwasr_api = "https://api.opengwas.io/api/")

# ---------- Paths ----------
CFG <- list()

# Base directory: modify to your own path
CFG$base_dir <- getwd()
CFG$input_dir <- file.path(CFG$base_dir, "input")
CFG$output_dir <- file.path(CFG$base_dir, "output_result1_result2")

# exposure manifest for Result1 metabolome-wide screen
# expected columns (flexible names allowed): exposure_id / id / ieu_id ; exposure / trait / name
CFG$wide_exposure_manifest <- file.path(CFG$input_dir, "TableS2_1400_sources.xlsx")

# optional pathway mapping for enrichment
# expected columns: exposure_id, exposure, pathway_id, pathway_name
CFG$pathway_mapping_file <- file.path(CFG$input_dir, "metabolite_pathway_mapping.xlsx")

# optional local outcome label file
CFG$outcome_lookup_file <- NULL

# ---------- Result1 ----------
CFG$result1_outcomes <- tibble::tribble(
  ~dataset_tag, ~outcome_id,    ~outcome_label,
  "ieu-a",      "ieu-a-1120",   "Overall ovarian cancer (OCAC)",
  "ieu-b",      "ieu-b-4963",   "Overall ovarian cancer (UK Biobank)"
)

# ---------- Result2 ----------
# You can reorder the mechanism axis here.
# Old order: B -> C -> D -> E
# New order (nitrogen-first): B -> E -> C -> D
CFG$result2_panel_sequence <- c("B","E","C","D")

CFG$result2_outcomes <- tibble::tribble(
  ~dataset_tag, ~outcome_id,    ~outcome_label,                          ~outcome_short,        ~outcome_order,
  "ieu-a",      "ieu-a-1121",   "High grade serous ovarian cancer",      "HGSOC",                        1,
  "ieu-a",      "ieu-a-1125",   "Endometrioid ovarian cancer",           "EndoOC",                       2,
  "ieu-a",      "ieu-a-1124",   "Clear cell ovarian cancer",             "CCOC",                         3,
  "ieu-a",      "ieu-a-1123",   "Invasive mucinous ovarian cancer",      "IMOC",                         4,
  "ieu-a",      "ieu-a-1228",   "Serous (HG+LG)",                        "Serous(HG+LG)",               5,
  "ieu-a",      "ieu-a-1229",   "Serous (LG+LMP)",                       "Serous(LG+LMP)",              6,
  "ieu-a",      "ieu-a-1230",   "Serous (LMP)",                          "Serous(LMP)",                 7,
  "ieu-a",      "ieu-a-1231",   "Mucinous (invasive+LMP)",               "Mucin(inv+LMP)",              8,
  "ieu-a",      "ieu-a-1232",   "Mucinous (LMP)",                        "Mucin(LMP)",                  9,
  "ieu-a",      "ieu-a-1122",   "Low grade serous ovarian cancer",       "LGSOC",                      10,
  "ieu-a",      "ieu-a-1233",   "LMP ovarian cancer 2",                  "LMP-OC2",                    11
)

# Selected pathway nodes for Result2
# exposure_order is used for plotting order inside each panel
CFG$result2_exposures <- tibble::tribble(
  ~exposure,                 ~exposure_id,           ~pathway,         ~panel, ~exposure_order, ~instrument_p,
  "Glutamine",               "met-a-303",            "Amino_acid",     "B",    1,                1e-5,
  "Glutamate",               "ebi-a-GCST90026169",   "Amino_acid",     "B",    2,                1e-5,
  "Alanine",                 "met-d-Ala",            "Amino_acid",     "B",    101,              1e-5,
  "Aspartate",               "met-a-388",            "Amino_acid",     "B",    102,              1e-5,
  "Glycine",                 "met-d-Gly",            "Amino_acid",     "B",    105,              1e-5,
  "Histidine",               "met-d-His",            "Amino_acid",     "B",    106,              1e-5,
  "Isoleucine",              "met-d-Ile",            "Amino_acid",     "B",    107,              1e-5,
  "Phenylalanine",           "met-c-919",            "Amino_acid",     "B",    108,              1e-5,
  "Serine",                  "met-a-464",            "Amino_acid",     "B",    109,              1e-5,
  "Tryptophan",              "met-a-304",            "Amino_acid",     "B",    110,              1e-5,
  "Tyrosine",                "met-d-Tyr",            "Amino_acid",     "B",    111,              1e-5,
  "lysine",                  "met-a-326",            "Amino_acid",     "B",    112,              1e-5,

  "Citrate",                 "met-c-849",            "TCA",            "C",    3,                1e-5,
  "Citrate",                 "met-d-Citrate",        "TCA",            "C",    3,                1e-5,
  "Isocitrate",              "ebi-a-GCST90026188",   "TCA",            "C",    4,                1e-5,
  "a-KG",                    "ebi-a-GCST90026027",   "TCA",            "C",    5,                1e-5,
  "Citrate levels",          "ebi-a-GCST90092813",   "TCA",            "C",    202,              1e-5,
  "malate",                  "ebi-a-GCST90026034",   "TCA",            "C",    205,              1e-5,

  "Pyruvate",                "met-a-315",            "Glycolysis_end", "D",    7,                1e-5,
  "Lactate",                 "met-d-Lactate",        "Glycolysis_end", "D",    8,                1e-5,
  "Pyruvate dehydrogenase",  "prot-a-2235",          "Glycolysis_end", "D",    9,                1e-5,
  "Pyruvate kinase",         "prot-a-2282",          "Glycolysis_end", "D",    10,               1e-5,
  "Lactate dehydrogenase",   "bbj-a-30",             "Glycolysis_end", "D",    11,               1e-5,
  "Lactate levels",          "ebi-a-GCST90092882",   "Glycolysis_end", "D",    303,              1e-5,

  "Citrulline",              "met-a-356",            "Urea_cycle",     "E",    12,               1e-5,
  "Argininosuccinate levels","ebi-a-GCST90026125",   "Urea_cycle",     "E",    13,               1e-5,
  "Arginine",                "met-a-347",            "Urea_cycle",     "E",    14,               1e-5,
  "Ornithine",               "ebi-a-GCST90026015",   "Urea_cycle",     "E",    15,               1e-5,
  "ARG1",                    "ebi-a-GCST90010286",   "Urea_cycle",     "E",    16,               1e-5,
  "ASL",                     "prot-a-188",           "Urea_cycle",     "E",    17,               1e-5,
  "Ornithine decarboxylase", "prot-a-2142",          "Urea_cycle",     "E",    18,               1e-5,
  "Serum urea levels",       "ebi-a-GCST90025991",   "Urea_cycle",     "E",    19,               1e-5,
  "Spermidine",              "ebi-a-GCST90026265",   "Urea_cycle",     "E",    20,               1e-5
)

# Nodes to show in main-figure forest plots (Result2)
CFG$result2_main_nodes <- list(
  B = c("Glutamine (met-a-303)",
        "Glutamate (ebi-a-GCST90026169)",
        "Alanine (met-d-Ala)",
        "Phenylalanine (met-c-919)",
        "Tryptophan (met-a-304)"),
  C = c("Citrate levels (ebi-a-GCST90092813)",
        "Citrate (met-c-849)",
        "Citrate (met-d-Citrate)",
        "Isocitrate (ebi-a-GCST90026188)",
        "a-KG (ebi-a-GCST90026027)",
        "malate (ebi-a-GCST90026034)"),
  D = c("Pyruvate (met-a-315)",
        "Pyruvate kinase (prot-a-2282)",
        "Pyruvate dehydrogenase (prot-a-2235)",
        "Lactate levels (ebi-a-GCST90092882)",
        "Lactate (met-d-Lactate)",
        "Lactate dehydrogenase (bbj-a-30)"),
  E = c("Arginine (met-a-347)",
        "Citrulline (met-a-356)",
        "Ornithine (ebi-a-GCST90026015)",
        "Argininosuccinate levels (ebi-a-GCST90026125)",
        "Ornithine decarboxylase (prot-a-2142)",
        "Spermidine (ebi-a-GCST90026265)")
)

# ---------- Instrument settings ----------
CFG$instrument_p_default <- 1e-5
CFG$clump_r2 <- 0.001
CFG$clump_kb <- 10000
CFG$clump_pop <- "EUR"
CFG$min_F_stat <- 10
CFG$proxy <- TRUE
CFG$proxies_rsq <- 0.8
CFG$align_alleles <- 1
CFG$palindromes <- 1
CFG$maf_threshold <- 0.3

# ---------- MR methods ----------
CFG$mr_methods <- c(
  "mr_ivw",
  "mr_egger_regression",
  "mr_weighted_median",
  "mr_simple_mode",
  "mr_weighted_mode"
)

# ---------- FDR setting ----------
# Grouped by dataset_tag + outcome, as used in your current tables
CFG$fdr_group_vars <- c("dataset_tag", "outcome_id")

# ---------- BWMR ----------
CFG$bwmr_only_for_ivw_positive <- TRUE
CFG$ivw_positive_p <- 0.05

# ---------- Plot settings ----------
CFG$plot_palette <- list(
  ci = "#4D4D4D",
  point = "#6A3D9A",
  ref = "#9E9E9E",
  heat_low = "#3B4CC0",
  heat_mid = "white",
  heat_high = "#B40426"
)

CFG$heatmap_vlim <- 0.9
CFG$heatmap_alpha_ns <- 0.25
CFG$heatmap_alpha_p  <- 0.55
CFG$heatmap_alpha_q  <- 0.85

# ---------- Outputs ----------
dir.create(CFG$output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(CFG$output_dir, "harmonised"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(CFG$output_dir, "result1"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(CFG$output_dir, "result2"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(CFG$output_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
