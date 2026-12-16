# run residuals only phase6.R -- spatial residual maps only (loads the run, picks the ensemble, makes the residual figures). Copy of the setup + residual parts of "st calibration run phase6.R".
MAKE_MAPS <- TRUE
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# st_calibration_run_phase6.R -- config + execution for the PHASE 6 GA run ("ga01").
#
# What changed vs. the July run (phase3_20260724_084924):
#   * 370 candidates per generation (not 910), 30 generations (not 27 usable), spatial weight 15
#   * file names carry the label "ga01" instead of a timestamp, and live in one archive folder
#   * baseline = output/run_base (phase 5 model, scenario 8), NOT sp03_5min_phase3_init
#   * sensitivity workbook = phase6/sens1/LL_rescored.xlsx
#   * 98 parameters (41 vul, 16 env, 32 red tide, 3 disp, 6 fleet) -> panel counts are computed
#
# EDIT ONLY THE "PATHS" BLOCK. Everything else follows from it.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## ---- PATHS ---------------------------------------------------------------------------------
RUN       <- Sys.getenv("EWE_RUN",  file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))       # ONE folder: inputs/, output/, results/, sens1/, plots_R/
LABEL     <- "ga01"
REPO_DIR  <- Sys.getenv("EWE_REPO", file.path(path.expand("~"), "Documents/GitHub/personal/EwE_ST_calibration"))   # functions + masks
OLD_BASE  <- Sys.getenv("EWE_BASE", file.path(path.expand("~"), "Work/ST_calibration"))                   # only for maxn/ rasters (shared, top level)
SENS_XLSX <- file.path(RUN, "sens1", "LL_rescored.xlsx")
PARVEC    <- file.path(RUN, "results", "parvec_ga01.csv")           # per-parameter GA bounds

FUNCTIONS_PATH <- file.path(REPO_DIR, "st_calibration_functions.R")
DATA_DIR  <- file.path(RUN, "output/gen30_small")                  # the 370 candidate folders
BASE_RUN  <- file.path(RUN, "output/run_base")                     # baseline model output
SDM_DIR   <- Sys.getenv("EWE_SDM",  file.path(path.expand("~"), "Documents/GitHub/GFISHER/output/maps/GFISHER/5min/maxn_sdmTMB/mice"))   # sdmTMB maps the GA was fitted to
MAXN_DIR  <- Sys.getenv("EWE_MAXN", file.path(OLD_BASE, "maxn"))                           # observed gag / red grouper rasters
PLOTS     <- file.path(RUN, "plots_R")                             # new folder: old figures untouched
for(d in file.path(PLOTS, c("ts", "spatial", "residuals", "response")))
  if(!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## ---- SETTINGS THAT DEPEND ON THIS RUN ----------------------------------------------------------
LAST_GEN <- 30      # last generation in ga_results (the old run used 27)
# ensemble = the final-generation models with NLL at or below the ENS_PROP quantile of the final-generation NLL distribution
# (0.8 -> 296 of 370 models), equal weights. Every ensemble figure below uses this cut (1 = all final-generation models).
ENS_PROP <- 1       # all 370 final-generation models (was 0.80 = 296)

# FALSE = only the figures used in the manuscript and its supplement. TRUE = also the extra
# diagnostics (obs vs predicted for baseline and best, all-models time series, best-vs-mean figure,
# generation-by-generation best, per-group red tide mortality, response functions by driver, RRMSE).
EXTRA_PLOTS <- FALSE
# FALSE = skip the slow spatial figures (paired ensemble maps and the residual maps); everything else is made. Set before sourcing: MAKE_MAPS <- FALSE
MAKE_MAPS <- if(exists("MAKE_MAPS")) MAKE_MAPS else TRUE

# cores used for the parallel steps (reading the 296 to 370 model folders). Fewer cores = slower but cooler laptop. Change here or set EWE_CORES.
N_CORES <- if(exists("N_CORES")) N_CORES else as.integer(Sys.getenv("EWE_CORES", "3"))

library(data.table); library(ggplot2); library(patchwork); library(scales)
if(requireNamespace("RColorBrewer", quietly = TRUE)) library(RColorBrewer)
source(FUNCTIONS_PATH)

## ---- 1. LOAD THE RUN ---------------------------------------------------------------------------
ga_runs <- read_ga_runs(file.path(RUN, "results", paste0("final_ga_runs_", LABEL, ".csv")))
ga_runs <- resolve_run_dirs(ga_runs, gen_dir = DATA_DIR)
N_CAND  <- sum(ga_runs$exists)
message("Candidates on disk: ", N_CAND, " (expected 370)")

best_row <- ga_runs[ga_runs$exists, ][which.min(ga_runs[ga_runs$exists, ]$fitness), ]
message("Best-fit candidate: ", best_row$run_folder, " (fitness = ", signif(best_row$fitness, 6), ")")
best_dir <- best_row$run_dir

obs <- read_ewe_timeseries(file.path(RUN, "inputs/ts_mice_v5_discards_ecospace_regions_sedar105.csv"))

region_attrs <- read.csv(file.path(REPO_DIR, "combined_regions_5min_attributes.csv"), stringsAsFactors = FALSE)
age0_regions <- read_esri_ascii(file.path(REPO_DIR, "age0_survey_regions_5min_mod.asc"))
land_mask    <- read_esri_ascii(file.path(REPO_DIR, "combined_regions_5min.asc"))

catalog <- read_sensitivity_response_catalog(SENS_XLSX)

## ---- 5. SPATIAL MAPS, RED TIDE MORTALITY, RESIDUALS --------------------------------------------
# models of the maps and residuals = the same ensemble as the time-series figures: the filtered models listed in ensemble_members.csv
# (written by 'fig fits by data series phase6.R'); all final-generation models if ENS_RULE_OVERRIDE is "all" or the file does not exist
ga_runs_ens <- ga_runs
.mf <- file.path(PLOTS, "ts", "ensemble_members.csv")
if(!(exists("ENS_RULE_OVERRIDE") && identical(ENS_RULE_OVERRIDE, "all")) && file.exists(.mf)){
  .mem <- read.csv(.mf); ga_runs_ens <- ga_runs[round(ga_runs$fitness, 6) %in% round(.mem$NLL, 6), , drop = FALSE]
  message("maps and residuals: ", sum(ga_runs_ens$exists), " filtered ensemble models (ensemble_members.csv)")
} else message("maps and residuals: all ", sum(ga_runs$exists), " final-generation models")
map_root_dir <- DATA_DIR
all_folders  <- list.dirs(map_root_dir, recursive = FALSE, full.names = TRUE)   # run_base is NOT in here
message(length(all_folders), " candidate folders")
n_cores_available <- if(.Platform$OS.type == "unix" && requireNamespace("parallel", quietly = TRUE))
  N_CORES else 1
lon_breaks <- seq(-86, -82, by = 2); lat_breaks <- seq(26, 30, by = 2)

if(MAKE_MAPS) {
resid_faceted_aic <- plot_spatial_residuals_batch(
  raster_dir = MAXN_DIR, ga_runs = ga_runs_ens, ens_mode = "quantile",
  keep_fitness_quantile = ENS_PROP, species_patterns = c("gag", "red grouper"),
  land_mask = land_mask, lon_breaks = lon_breaks, lat_breaks = lat_breaks,
  barheight = 2.8, barwidth = 0.45, facet_ncol = 3, plots_dir = file.path(PLOTS, "residuals"))
print(resid_faceted_aic)

resid_faceted_older_aic <- plot_spatial_residuals_older_stanzas(
  raster_dir = MAXN_DIR, ga_runs = ga_runs_ens, ens_mode = "quantile",
  keep_fitness_quantile = ENS_PROP, land_mask = land_mask,
  lon_breaks = lon_breaks, lat_breaks = lat_breaks, barheight = 2.8, barwidth = 0.45,
  facet_ncol = 3, plots_dir = file.path(PLOTS, "residuals"))
print(resid_faceted_older_aic)

# the four maps the GA fitted (gag 2-4, gag 5+, red grouper 3-4, red grouper 5+): one 2 x 2 figure with large text, ensemble mean predictions
resid_fitted_maps <- plot_spatial_residuals_fitted_maps(      # manuscript figure: relative residual (error in units of the mean predicted density)
  raster_dir = MAXN_DIR, sdm_dir = SDM_DIR, ga_runs = ga_runs_ens, keep_fitness_quantile = ENS_PROP, land_mask = land_mask,
  lon_breaks = lon_breaks, lat_breaks = lat_breaks, max_folders = N_CAND, plots_dir = file.path(PLOTS, "residuals"),
  value_col = "residual_rel", color_limit = 3)
resid_fitted_maps_std <- plot_spatial_residuals_fitted_maps(  # supplement: standardised residual (divided by the SD of each map)
  raster_dir = MAXN_DIR, sdm_dir = SDM_DIR, ga_runs = ga_runs_ens, keep_fitness_quantile = ENS_PROP, land_mask = land_mask,
  lon_breaks = lon_breaks, lat_breaks = lat_breaks, max_folders = N_CAND, plots_dir = file.path(PLOTS, "residuals"),
  value_col = "residual_std", color_limit = 3, png_file = "residuals_fitted_maps_standardised.png")
resid_fitted_maps_7 <- plot_spatial_residuals_fitted_maps(      # same, one facet per stanza with fitted spatial data (gag 2, 3, 4, 5+; red grouper 3, 4, 5+)
  raster_dir = MAXN_DIR, sdm_dir = SDM_DIR, ga_runs = ga_runs_ens, keep_fitness_quantile = ENS_PROP, land_mask = land_mask,
  lon_breaks = lon_breaks, lat_breaks = lat_breaks, max_folders = N_CAND, plots_dir = file.path(PLOTS, "residuals"),
  by_stanza = TRUE, ncol = 4, width = 15, height = 8, base_size = 13, title_size = 17, barheight = 3, barwidth = 0.55, png_file = "residuals_fitted_maps_by_stanza.png")
# the same four maps with measures that keep the size of the error (not divided by each map's own SD):
#   log2 ratio = log2(observed / prediction), symmetric over- and underprediction, like the cross-entropy of the objective
resid_fitted_maps_log <- plot_spatial_residuals_fitted_maps(
  raster_dir = MAXN_DIR, sdm_dir = SDM_DIR, ga_runs = ga_runs_ens, keep_fitness_quantile = ENS_PROP, land_mask = land_mask,
  lon_breaks = lon_breaks, lat_breaks = lat_breaks, max_folders = N_CAND, plots_dir = file.path(PLOTS, "residuals"),
  value_col = "log_ratio", color_limit = 3, png_file = "residuals_fitted_maps_log_ratio.png")
}
