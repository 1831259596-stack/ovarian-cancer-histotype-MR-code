# =========================================================
# 07_result2_plot_overview_heatmap.R
# Result2 overview heatmap
# =========================================================
source("01_config_result1_result2.R")
source("02_utils_result1_result2.R")

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(scales); library(readxl)
})

infile <- file.path(CFG$output_dir, "result2", "IVW_forestplot_example_filled_UPDATED2_rebuilt.xlsx")
df <- readxl::read_excel(infile, sheet = "IVW_plot")

# Apply new/old mechanism order using panel sequence from config
panel_rank <- stats::setNames(seq_along(CFG$result2_panel_sequence), CFG$result2_panel_sequence)

df <- df %>%
  filter(dataset_tag == "ieu-a") %>%
  mutate(
    exposure_label = make_exposure_display(exposure, exposure_id),
    logOR = log(as.numeric(or))
  )

exp_levels <- df %>%
  distinct(exposure_label, panel, exposure_order) %>%
  mutate(panel_rank = panel_rank[panel]) %>%
  arrange(panel_rank, exposure_order, exposure_label) %>%
  pull(exposure_label)

out_levels <- CFG$result2_outcomes %>%
  arrange(outcome_order) %>%
  pull(outcome_short)

# map outcome short
out_map <- CFG$result2_outcomes %>% select(outcome_id, outcome_short)
df <- df %>% left_join(out_map, by = "outcome_id") %>%
  mutate(
    exposure_label = factor(exposure_label, levels = exp_levels),
    outcome_short = factor(outcome_short, levels = out_levels),
    alpha_val = case_when(
      is.na(logOR) ~ 0,
      !is.na(qval_fdr) & qval_fdr < 0.05 ~ CFG$heatmap_alpha_q,
      pval < 0.05 ~ CFG$heatmap_alpha_p,
      TRUE ~ CFG$heatmap_alpha_ns
    )
  )

# panel separator lines
exp_panel <- df %>%
  distinct(exposure_label, panel) %>%
  arrange(as.integer(exposure_label)) %>%
  mutate(idx = as.integer(exposure_label),
         prev_panel = lag(panel)) %>%
  filter(!is.na(prev_panel) & panel != prev_panel)

vlines <- exp_panel$idx - 0.5

vlim <- CFG$heatmap_vlim

p <- ggplot(df, aes(x = exposure_label, y = outcome_short)) +
  geom_tile(aes(fill = logOR, alpha = alpha_val), color = "white", linewidth = 0.25) +
  coord_fixed() +
  scale_y_discrete(limits = rev(out_levels)) +
  scale_fill_gradient2(
    low = CFG$plot_palette$heat_low,
    mid = CFG$plot_palette$heat_mid,
    high = CFG$plot_palette$heat_high,
    midpoint = 0,
    limits = c(-vlim, vlim),
    oob = scales::squish
  ) +
  scale_alpha_identity(guide = "none") +
  geom_vline(xintercept = vlines, color = "black", linewidth = 0.6) +
  labs(
    title = "Overview heatmap (IVW): color = log(OR); saturation = significance",
    x = paste0("Exposures (ordered by ", paste(CFG$result2_panel_sequence, collapse = "→"), " mechanistic axis)"),
    y = "OC subtype",
    fill = paste0("log(OR)\n[clipped ±", vlim, "]")
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6.5),
    axis.text.y = element_text(size = 11),
    plot.margin = margin(10, 20, 90, 10, unit = "pt"),
    legend.key.width = unit(0.18, "cm")
  ) +
  guides(
    fill = guide_colorbar(
      barwidth = unit(0.18, "cm"),
      barheight = unit(6, "cm")
    )
  )

ncols <- length(exp_levels)
nrows <- length(out_levels)
cell_in <- 0.34
width_in  <- cell_in * ncols + 2.5
height_in <- cell_in * nrows + 3.0

ggsave(file.path(CFG$output_dir, "figures", "Fig_Overview_HeatmapSquares_Result2.pdf"),
       p, width = width_in, height = height_in, units = "in", device = "pdf")
ggsave(file.path(CFG$output_dir, "figures", "Fig_Overview_HeatmapSquares_Result2.png"),
       p, width = width_in, height = height_in, units = "in", dpi = 300)

message("Overview heatmap saved.")
