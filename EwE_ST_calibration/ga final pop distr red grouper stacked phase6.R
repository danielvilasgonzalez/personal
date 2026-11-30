# ga final pop distr red grouper stacked phase6.R
# Stacked figure of the final-generation distributions of the calibrated RED GROUPER parameters (same layout as the gag figure
# 'ga_final_pop_distributions_gag_opt2_stacked.png'): vulnerability histograms first, then response curves and dispersal, key in the first empty cell.
# Runs on its own: it loads only what it needs (functions, final and initial population, response catalog, group names) and skips that
# step when the main run script was already sourced in the same R session. Nothing is recomputed.
#   source(file.path(Sys.getenv("EWE_REPO", "~/Documents/GitHub/personal/EwE_ST_calibration"), "ga final pop distr red grouper stacked phase6.R"))
# Output: <PLOTS>/ts/ga_final_pop_distributions_redgrouper_opt2_stacked.png
# ---- minimal setup (skipped when the main run script was already sourced in this session) ----------------------------------------------
if (!exists("gapop_final") || !exists("catalog")) {
  RUN <- "/Users/daniel/Work/ST_calibration/phase6_ga01"; LABEL <- "ga01"; REPO_DIR <- "/Users/daniel/Documents/GitHub/personal/EwE_ST_calibration"
  SENS_XLSX <- file.path(RUN, "sens1", "LL_rescored.xlsx"); PARVEC <- file.path(RUN, "results", "parvec_ga01.csv"); PLOTS <- file.path(RUN, "plots_R")
  DATA_DIR <- file.path(RUN, "output/gen30_small")
  library(data.table); library(ggplot2); library(patchwork); library(scales); if (requireNamespace("RColorBrewer", quietly = TRUE)) library(RColorBrewer)
  source(file.path(REPO_DIR, "st_calibration_functions.R"))
  ga_runs <- resolve_run_dirs(read_ga_runs(file.path(RUN, "results", paste0("final_ga_runs_", LABEL, ".csv"))), gen_dir = DATA_DIR)
  best_dir <- ga_runs[ga_runs$exists, ][which.min(ga_runs[ga_runs$exists, ]$fitness), ]$run_dir
  catalog <- read_sensitivity_response_catalog(SENS_XLSX)
  gapop_final <- read_ga_pop(file.path(RUN, "results", paste0("final_ga_pop", LABEL, ".csv")))
  gapop_init  <- read_ga_pop(file.path(RUN, "results", paste0("init_ga_pop",  LABEL, ".csv")))
  group_names <- get_region_output(0L, "Biomass", best_dir, new.env(parent = emptyenv()))$group_names
}
SP <- "red grouper"
vul_rg <- plot_ga_final_pop_distributions(
  gapop_final = gapop_final, gapop_init = gapop_init, ga_runs = ga_runs, catalog = catalog, group_names = group_names,
  species_patterns = SP, parvec = PARVEC, types = "vul", facet_ncol = 5, base_size = 12, max_title_chars = 7, title_style = "names",
  title_scale = 0.76, line_scale = 0.5, x_axis_all = TRUE, save_plot = FALSE, plots_dir = file.path(PLOTS, "ts"), width = 6 * 3.2, height = 3.2 * 4)
envrt_rg <- plot_ga_final_pop_distributions(
  gapop_final = gapop_final, gapop_init = gapop_init, ga_runs = ga_runs, catalog = catalog, group_names = group_names,
  species_patterns = SP, parvec = PARVEC, types = c("env", "redtide", "disp"), facet_ncol = 5, base_size = 12, max_title_chars = 7,
  title_scale = 0.76, line_scale = 0.5, x_axis_all = TRUE, save_plot = FALSE, plots_dir = file.path(PLOTS, "ts"), width = 6 * 3.2, height = 3.2 * 3)
pad_to_row <- function(pl, ncol = 5) c(pl, rep(list(patchwork::plot_spacer()), (-length(pl)) %% ncol))
key_df <- data.frame(y = 4:1, lab = c("Final population", "Baseline model", "Best model", "Search bounds"), col = c("grey45", "black", "#0072B2", "red"),
                     lt = c("solid", "22", "solid", "22"), lw = c(2.2, 0.7, 0.7, 0.7), stringsAsFactors = FALSE)
legend_panel <- ggplot2::ggplot(key_df) +
  ggplot2::geom_segment(ggplot2::aes(x = 0.0, xend = 0.2, y = y, yend = y, colour = col, linetype = lt, linewidth = lw)) +
  ggplot2::geom_text(ggplot2::aes(x = 0.25, y = y, label = lab), hjust = 0, size = 3.6) +
  ggplot2::scale_colour_identity() + ggplot2::scale_linetype_identity() + ggplot2::scale_linewidth_identity() +
  ggplot2::scale_x_continuous(limits = c(-0.14, 1.8), expand = c(0, 0)) + ggplot2::scale_y_continuous(limits = c(0.4, 4.6), expand = c(0, 0)) +
  ggplot2::coord_cartesian(clip = "off") + ggplot2::theme_void()
pv_ <- pad_to_row(attr(vul_rg, "panels")); pe_ <- pad_to_row(attr(envrt_rg, "panels")); allp <- c(pv_, pe_)
fe <- length(pv_) + length(attr(envrt_rg, "panels")) + 1
if (fe <= length(allp)) allp[[fe]] <- legend_panel else allp <- c(allp, list(legend_panel), rep(list(patchwork::plot_spacer()), 4))
fig <- patchwork::wrap_plots(allp, ncol = 5, byrow = TRUE)
h <- ceiling(length(allp) / 5) * 1.37
ggplot2::ggsave(file.path(PLOTS, "ts", "ga_final_pop_distributions_redgrouper_opt2_stacked.png"), plot = fig, width = 7, height = h, dpi = 300, units = "in", limitsize = FALSE)
message("red grouper: ", length(attr(vul_rg, "panels")), " vulnerability and ", length(attr(envrt_rg, "panels")), " response/dispersal panels; ", round(h, 1), " in tall")
