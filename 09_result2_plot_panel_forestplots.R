# =========================================================
# 08_result2_plot_panel_forestplots.R
# Result2: panel forest plots (B/C/D/E) with BWMR ring
# =========================================================
source("01_config_result1_result2.R")
source("02_utils_result1_result2.R")

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(readxl)
})

infile <- file.path(CFG$output_dir, "result2", "IVW_forestplot_example_filled_UPDATED2_rebuilt.xlsx")
ivw_plot <- readxl::read_excel(infile, sheet = "IVW_plot")
tsmr_wide <- readxl::read_excel(infile, sheet = "TSMR_wide")

out_map <- CFG$result2_outcomes %>% select(outcome_id, outcome_short, outcome_order)

df <- ivw_plot %>%
  filter(dataset_tag == "ieu-a") %>%
  left_join(out_map, by = "outcome_id", suffix = c("", ".new")) %>%
  mutate(
    outcome_short = dplyr::coalesce(outcome_short, outcome_short.new),
    exposure_label = make_exposure_display(exposure, exposure_id)
  ) %>%
  select(-ends_with(".new"))

# merge BWMR support
bwmr_df <- tsmr_wide %>%
  select(exposure_id, outcome_id, b_bwmr, pval_bwmr) %>%
  rename(b_bwmr = b_bwmr, pval_bwmr = pval_bwmr)

df <- df %>%
  left_join(bwmr_df, by = c("exposure_id", "outcome_id")) %>%
  mutate(
    bwmr_support = ifelse(is.na(pval_bwmr), FALSE, pval_bwmr < 0.05 & sign(b) == sign(b_bwmr))
  )

panel_titles <- c(
  B = "Panel B: Amino acid-related nodes",
  C = "Panel C: TCA-related nodes",
  D = "Panel D: Glycolysis end-products / enzymes",
  E = "Panel E: Urea cycle / polyamine-related nodes"
)

# marker shape map
shape_pool <- c(16, 15, 18, 17, 25, 8, 7, 3, 4, 6)

plot_one_panel <- function(panel_code, xlim = NULL, row_spacing = 1.35, fig_h = 9.2) {
  nodes <- CFG$result2_main_nodes[[panel_code]]
  dat <- df %>%
    filter(exposure_label %in% nodes) %>%
    mutate(
      exposure_label = factor(exposure_label, levels = nodes),
      outcome_short = factor(outcome_short, levels = CFG$result2_outcomes %>% arrange(outcome_order) %>% pull(outcome_short))
    )

  # manual y positions
  exp_levels <- levels(dat$exposure_label)
  out_levels <- levels(dat$outcome_short)
  offsets <- seq(-0.28, 0.28, length.out = length(exp_levels)) * row_spacing
  names(offsets) <- exp_levels
  shape_map <- setNames(shape_pool[seq_along(exp_levels)], exp_levels)

  if (is.null(xlim)) {
    xmin <- min(dat$or_lci95, na.rm = TRUE)
    xmax <- max(dat$or_uci95, na.rm = TRUE)
    xlim <- c(max(0.05, xmin / 1.15), xmax * 1.15)
  }

  dat <- dat %>%
    mutate(
      ybase = (as.integer(outcome_short) - 1) * row_spacing,
      y = ybase + offsets[as.character(exposure_label)]
    )

  p <- ggplot() +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35, color = CFG$plot_palette$ref)

  # CI
  p <- p + geom_segment(
    data = dat,
    aes(x = pmax(or_lci95, xlim[1] * 0 + xlim[1] / xlim[2] * xlim[1]), # placeholder; overridden below by coord limits
        xend = pmin(or_uci95, xlim[2]),
        y = y, yend = y),
    linewidth = 0.35,
    color = CFG$plot_palette$ci
  )

  # BWMR support ring
  p <- p + geom_point(
    data = dat %>% filter(bwmr_support),
    aes(x = or, y = y, shape = exposure_label),
    size = 3.4, stroke = 1.0, color = CFG$plot_palette$point, fill = NA
  )

  # IVW points
  p <- p + geom_point(
    data = dat %>% filter(sig_p_lt_0.05 == 1),
    aes(x = or, y = y, shape = exposure_label),
    size = 1.9, stroke = 0.8,
    color = CFG$plot_palette$point, fill = CFG$plot_palette$point
  ) +
    geom_point(
      data = dat %>% filter(sig_p_lt_0.05 == 0),
      aes(x = or, y = y, shape = exposure_label),
      size = 1.9, stroke = 0.8,
      color = CFG$plot_palette$point, fill = NA
    ) +
    scale_shape_manual(values = shape_map) +
    scale_x_log10(limits = xlim, labels = scales::label_number()) +
    scale_y_continuous(
      breaks = ((seq_along(out_levels) - 1) * row_spacing),
      labels = out_levels,
      trans = "reverse"
    ) +
    labs(
      title = panel_titles[[panel_code]],
      subtitle = "Filled: IVW P<0.05; Hollow: P≥0.05; Outer ring: BWMR-supported",
      x = "Odds ratio (IVW, log scale)",
      y = NULL,
      shape = "Exposure"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(color = "grey90"),
      legend.position = "right",
      plot.margin = margin(6, 6, 6, 6)
    )

  out_stub <- paste0("Fig_Result2_Panel_", panel_code)
  ggsave(file.path(CFG$output_dir, "figures", paste0(out_stub, ".pdf")),
         p, width = 11, height = fig_h, units = "in", device = "pdf")
  ggsave(file.path(CFG$output_dir, "figures", paste0(out_stub, ".png")),
         p, width = 11, height = fig_h, units = "in", dpi = 300)
}

# panel-specific x limits (adjust if needed)
plot_one_panel("B", xlim = c(0.1, 50), fig_h = 9.2)
plot_one_panel("C", xlim = c(0.3, 3.5), fig_h = 9.2)
plot_one_panel("D", xlim = c(0.05, 20), fig_h = 10.5)  # taller for overlap-heavy panel
plot_one_panel("E", xlim = c(0.1, 10), fig_h = 9.2)

message("Panel forest plots saved.")
