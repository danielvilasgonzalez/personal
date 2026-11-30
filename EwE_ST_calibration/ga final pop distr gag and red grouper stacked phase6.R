# ga final pop distr gag and red grouper stacked phase6.R
# Stacked figure of the final-generation distributions of the calibrated GAG and RED GROUPER parameters together (same layout as the gag figure
# 'ga_final_pop_distributions_gag_opt2_stacked.png'): vulnerability histograms first, then response curves and dispersal, key in the first empty cell.
# Runs on its own: it loads only what it needs (functions, final and initial population, response catalog, group names) and skips that
# step when the main run script was already sourced in the same R session. Nothing is recomputed.
#   source(file.path(Sys.getenv("EWE_REPO", "~/Documents/GitHub/personal/EwE_ST_calibration"), "ga final pop distr gag and red grouper stacked phase6.R"))
# Output: <PLOTS>/ts/Fig_S_ga_final_pop_gag_and_red_grouper_stacked.png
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
SP <- c("gag", "red grouper")
NCOL <- 6; PAGE_W <- 8.27                                # six columns on an A4 portrait page (8.27 x 11.69 in)

vul_both <- plot_ga_final_pop_distributions(
  gapop_final = gapop_final, gapop_init = gapop_init, ga_runs = ga_runs, catalog = catalog, group_names = group_names,
  species_patterns = SP, parvec = PARVEC, types = "vul", facet_ncol = NCOL, base_size = 10, max_title_chars = 7, title_style = "names",
  title_scale = 0.76, line_scale = 0.5, x_axis_all = TRUE, save_plot = FALSE, plots_dir = file.path(PLOTS, "ts"), width = 6 * 3.2, height = 3.2 * 8)
envrt_both <- plot_ga_final_pop_distributions(
  gapop_final = gapop_final, gapop_init = gapop_init, ga_runs = ga_runs, catalog = catalog, group_names = group_names,
  species_patterns = SP, parvec = PARVEC, types = c("env", "redtide", "disp"), facet_ncol = NCOL, base_size = 10, max_title_chars = 7,
  title_scale = 0.76, line_scale = 0.5, x_axis_all = TRUE, save_plot = FALSE, plots_dir = file.path(PLOTS, "ts"), width = 6 * 3.2, height = 3.2 * 6)
# ---- make the final population more visible (edit these four values to taste) ----------------------------------------------------------------
BARS_FILL <- "#8A8A8A"; BARS_BINS_LOG <- 36; BARS_BINS_LIN <- 30; CURVE_ALPHA <- 0.22      # was grey35, 50/40 bins, curves grey60 at alpha 0.12
style_final_pop <- function(pl) lapply(pl, function(g) {
  for (i in seq_along(g$layers)) { l <- g$layers[[i]]
    if (inherits(l$geom, "GeomBar")) { sc <- g$scales$get_scales("x"); tn <- if (is.null(sc)) NULL else { n <- tryCatch(sc$trans$name, error = function(e) NULL); if (is.null(n)) n <- tryCatch(sc$transformation$name, error = function(e) NULL); n }; onlog <- identical(tn, "log-10")
      l$stat_params$bins <- if (onlog) BARS_BINS_LOG else BARS_BINS_LIN; l$aes_params$fill <- BARS_FILL; l$aes_params$colour <- "white"; l$aes_params$linewidth <- 0.15 }
    if (inherits(l$geom, "GeomLine") && identical(l$aes_params$colour, "grey60")) { l$aes_params$colour <- "grey35"; l$aes_params$alpha <- CURVE_ALPHA; l$aes_params$linewidth <- l$aes_params$linewidth * 1.3 }
    g$layers[[i]] <- l }
  g })
# order the panels: gag first, then red grouper (the species is the first name inside the brackets of the panel title, e.g. V(redgr2-smallpe), depth(gag0))
sort_by_species <- function(pl) { ti <- vapply(pl, function(g) { t <- g$labels$title; if (is.null(t)) "" else as.character(t) }, ""); inner <- sub("^[^(]*\\(", "", ti)
  red <- startsWith(inner, "redgr"); pl[c(which(!red), which(red))] }
attr_vul <- style_final_pop(sort_by_species(attr(vul_both, "panels"))); attr_env <- style_final_pop(sort_by_species(attr(envrt_both, "panels")))
pad_to_row <- function(pl, ncol = NCOL) c(pl, rep(list(patchwork::plot_spacer()), (-length(pl)) %% ncol))
key_df <- data.frame(y = 4:1, lab = c("Final population", "Baseline model", "Best model", "Search bounds"), col = c(BARS_FILL, "black", "#0072B2", "red"),
                     lt = c("solid", "22", "solid", "22"), lw = c(2.2, 0.7, 0.7, 0.7), stringsAsFactors = FALSE)
legend_panel <- ggplot2::ggplot(key_df) +
  ggplot2::geom_segment(ggplot2::aes(x = 0.0, xend = 0.2, y = y, yend = y, colour = col, linetype = lt, linewidth = lw)) +
  ggplot2::geom_text(ggplot2::aes(x = 0.25, y = y, label = lab), hjust = 0, size = 3) +
  ggplot2::scale_colour_identity() + ggplot2::scale_linetype_identity() + ggplot2::scale_linewidth_identity() +
  ggplot2::scale_x_continuous(limits = c(-0.14, 1.8), expand = c(0, 0)) + ggplot2::scale_y_continuous(limits = c(0.4, 4.6), expand = c(0, 0)) +
  ggplot2::coord_cartesian(clip = "off") + ggplot2::theme_void()
pv_ <- pad_to_row(attr_vul); pe_ <- pad_to_row(attr_env); allp <- c(pv_, pe_)
fe <- length(pv_) + length(attr_env) + 1
if (fe <= length(allp)) allp[[fe]] <- legend_panel else allp <- c(allp, list(legend_panel), rep(list(patchwork::plot_spacer()), NCOL - 1))
fig <- patchwork::wrap_plots(allp, ncol = NCOL, byrow = TRUE)
h <- ceiling(length(allp) / NCOL) * (PAGE_W / NCOL) * 1.2
ggplot2::ggsave(file.path(PLOTS, "ts", "Fig_S_ga_final_pop_gag_and_red_grouper_stacked.png"), plot = fig, width = PAGE_W, height = h, dpi = 300, units = "in", limitsize = FALSE)
message("gag and red grouper: ", length(attr(vul_both, "panels")), " vulnerability and ", length(attr(envrt_both, "panels")), " response/dispersal panels; ", round(h, 1), " in tall")
