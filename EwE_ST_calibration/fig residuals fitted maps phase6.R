#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# fig residuals fitted maps phase6.R -- ONLY the spatial residual figure of the four maps the GA fitted
# (gag 2-4, gag 5+, red grouper 3-4, red grouper 5+) in one 2 x 2 figure, ensemble = best ENS_PROP of the final population.
# Standalone and quick (reads the saved maps, no re-scoring). From R:
#   source("~/Documents/GitHub/personal/EwE_ST_calibration/fig residuals fitted maps phase6.R")
# Writes <RUN>/plots_R/residuals/residuals_fitted_maps_gag_red_grouper.png and a .csv with the residual summary per map.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
RUN      <- Sys.getenv("EWE_RUN",  file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))
LABEL    <- "ga01"
REPO_DIR <- Sys.getenv("EWE_REPO", file.path(path.expand("~"), "Documents/GitHub/personal/EwE_ST_calibration"))
OLD_BASE <- Sys.getenv("EWE_BASE", file.path(path.expand("~"), "Work/ST_calibration"))
MAXN_DIR <- Sys.getenv("EWE_MAXN", file.path(OLD_BASE, "maxn"))
ENS_PROP <- 0.80
library(data.table); library(ggplot2); library(patchwork); library(scales)
source(file.path(REPO_DIR, "st_calibration_functions.R"))
ga_runs   <- read_ga_runs(file.path(RUN, "results", paste0("final_ga_runs_", LABEL, ".csv")))
ga_runs   <- resolve_run_dirs(ga_runs, gen_dir = file.path(RUN, "output/gen30_small"))
land_mask <- read_esri_ascii(file.path(REPO_DIR, "combined_regions_5min.asc"))
resid_fitted_maps <- plot_spatial_residuals_fitted_maps(
  raster_dir = MAXN_DIR, ga_runs = ga_runs, keep_fitness_quantile = ENS_PROP, land_mask = land_mask,
  lon_breaks = seq(-86, -82, by = 2), lat_breaks = seq(26, 30, by = 2), max_folders = sum(ga_runs$exists),
  plots_dir = file.path(RUN, "plots_R", "residuals"))
