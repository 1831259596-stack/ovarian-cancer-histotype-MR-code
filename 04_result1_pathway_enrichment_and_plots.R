# =========================================================
# 03_result1_pathway_enrichment_and_plots.R
# Result1: pathway enrichment + exploratory overview plots
# =========================================================
source("01_config_result1_result2.R")
source("02_utils_result1_result2.R")

suppressPackageStartupMessages({
  library(dplyr); library(readxl); library(ggplot2); library(scales); library(data.table)
})

# ---------- read Result1 outputs ----------
ivw_1120 <- data.table::fread(file.path(CFG$output_dir, "result1", "result1_ieu-a_ieu-a-1120_ivw_only.csv"), data.table = FALSE)
ivw_4963 <- data.table::fread(file.path(CFG$output_dir, "result1", "result1_ieu-b_ieu-b-4963_ivw_only.csv"), data.table = FALSE)

# exploratory positives only
sig_1120 <- ivw_1120 %>% filter(pval < 0.05)
sig_4963 <- ivw_4963 %>% filter(pval < 0.05)

# overlap summary
overlap_ids <- intersect(sig_1120$exposure_id, sig_4963$exposure_id)
overlap_tbl <- tibble(
  exposure_id = overlap_ids,
  exposure = sig_1120$exposure[match(overlap_ids, sig_1120$exposure_id)]
)
data.table::fwrite(overlap_tbl, file.path(CFG$output_dir, "result1", "result1_overlap_nominal_hits.csv"))

# ---------- optional custom ORA ----------
if (file.exists(CFG$pathway_mapping_file)) {
  map_df <- readxl::read_excel(CFG$pathway_mapping_file)

  # ORA per outcome
  ora_1120 <- run_pathway_ora(sig_ids = sig_1120$exposure_id, universe_ids = ivw_1120$exposure_id, mapping_df = map_df)
  ora_4963 <- run_pathway_ora(sig_ids = sig_4963$exposure_id, universe_ids = ivw_4963$exposure_id, mapping_df = map_df)
  ora_overlap <- run_pathway_ora(sig_ids = overlap_ids, universe_ids = union(ivw_1120$exposure_id, ivw_4963$exposure_id), mapping_df = map_df)

  save_list_to_xlsx(
    list(
      ora_ieu_a_1120 = ora_1120,
      ora_ieu_b_4963 = ora_4963,
      ora_overlap = ora_overlap
    ),
    file.path(CFG$output_dir, "result1", "Result1_pathway_enrichment.xlsx")
  )

  # bubble plot function
  bubble_plot <- function(dat, ttl, file_stub) {
    if (nrow(dat) == 0) return(invisible(NULL))
    topn <- dat %>% arrange(pval) %>% slice_head(n = 20) %>%
      mutate(pathway_name = factor(pathway_name, levels = rev(unique(pathway_name))))
    p <- ggplot(topn, aes(x = -log10(pval), y = pathway_name)) +
      geom_point(aes(size = overlap, fill = odds_ratio), shape = 21, color = "black") +
      scale_fill_gradient(low = "lightblue", high = "firebrick") +
      theme_bw(base_size = 12) +
      labs(title = ttl, x = "-log10(P)", y = NULL, fill = "OR", size = "Overlap")
    ggsave(file.path(CFG$output_dir, "figures", paste0(file_stub, ".pdf")), p, width = 8, height = 6, device = "pdf")
    ggsave(file.path(CFG$output_dir, "figures", paste0(file_stub, ".png")), p, width = 8, height = 6, dpi = 300)
  }

  bubble_plot(ora_1120, "Pathway enrichment: ieu-a-1120 nominal IVW hits", "Result1_pathway_ora_1120")
  bubble_plot(ora_4963, "Pathway enrichment: ieu-b-4963 nominal IVW hits", "Result1_pathway_ora_4963")
}

# ---------- overview plots ----------
plot_wide_overview <- function(dat, ttl, file_stub) {
  dd <- dat %>%
    mutate(logOR = log(or),
           sig = pval < 0.05)
  p <- ggplot(dd, aes(x = logOR, y = -log10(pval))) +
    geom_point(aes(color = sig), alpha = 0.7, size = 1.4) +
    scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "#B40426")) +
    theme_bw(base_size = 12) +
    labs(title = ttl, x = "log(OR)", y = "-log10(P)", color = "P < 0.05")
  ggsave(file.path(CFG$output_dir, "figures", paste0(file_stub, ".pdf")), p, width = 7, height = 5, device = "pdf")
  ggsave(file.path(CFG$output_dir, "figures", paste0(file_stub, ".png")), p, width = 7, height = 5, dpi = 300)
}

plot_wide_overview(ivw_1120, "Result1 overview: ieu-a-1120", "Result1_overview_1120")
plot_wide_overview(ivw_4963, "Result1 overview: ieu-b-4963", "Result1_overview_4963")

message("Result1 enrichment / plots finished.")
