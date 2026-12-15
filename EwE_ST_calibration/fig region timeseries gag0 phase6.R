#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# fig region timeseries gag0 phase6.R -- age-0 gag by survey region: map (region colours) + one time series panel per region + whole-domain panel.
# Lines = the selected final-generation models, coloured by total NLL (plasma, same scale as the other time series figures); dashed black =
# baseline, dashed teal = best model; dots = observations. The map keeps the region colours (the panel titles carry the same colour).
# Standalone: reads the saved model output only. Run:
#   source("/Users/daniel/Documents/GitHub/personal/EwE_ST_calibration/fig region timeseries gag0 phase6.R")
# Output: <RUN>/plots_R/ts/region_timeseries_gag_0.png
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
RUN      <- Sys.getenv("EWE_RUN",  file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))
LABEL    <- "ga01"
REPO_DIR <- Sys.getenv("EWE_REPO", file.path(path.expand("~"), "Documents/GitHub/personal/EwE_ST_calibration"))
# which models are drawn: "baseline" = the models that fit better than the baseline (NLL < baseline NLL), "all", or "improvement" = the models that recover at least (1 - ENS_FRAC) of the NLL improvement of the best model over
# the baseline (same rule as 'fig fits by data series phase6.R'; the number of models of each rule is printed there)
ENS_RULE <- if(exists("ENS_RULE_OVERRIDE")) ENS_RULE_OVERRIDE else "hm"; GAG0_SUF <- if(ENS_RULE == "all") "_all_models" else "_filtered_models"; ENS_FRAC <- 0.10; ENS_Q <- 0.50; ENS_WEIGHT_MODE <- "tempered"; ENS_ESS_FRAC <- 0.5   # "hm" = the models chosen by the series-level screen of 'fig fits by data series phase6.R' (run it first: it writes ensemble_members.csv); "baseline"/"quantile"/"all" work without it

library(data.table); library(ggplot2); library(patchwork); library(scales)
source(file.path(REPO_DIR, "st_calibration_functions.R"))
BASE_RUN <- file.path(RUN, "output/run_base"); DATA_DIR <- file.path(RUN, "output/gen30_small"); PLOTS <- file.path(RUN, "plots_R")
ga_runs <- read_ga_runs(file.path(RUN, "results", paste0("final_ga_runs_", LABEL, ".csv")))
ga_runs <- resolve_run_dirs(ga_runs, gen_dir = DATA_DIR)
obs          <- read_ewe_timeseries(file.path(RUN, "inputs/ts_mice_v5_discards_ecospace_regions_sedar105.csv"))
region_attrs <- read.csv(file.path(REPO_DIR, "combined_regions_5min_attributes.csv"), stringsAsFactors = FALSE)
age0_regions <- read_esri_ascii(file.path(REPO_DIR, "age0_survey_regions_5min_mod.asc"))

fit <- ga_runs$fitness[ga_runs$exists]; best <- min(fit)
base_nll <- tryCatch({ pp <- read.csv(file.path(PLOTS, "nll_partition_temporal_vs_spatial.csv")); pp$total_NLL[pp$model == "baseline"] }, error = function(e) NA_real_)
if(!is.finite(base_nll)) { gar <- read.csv(file.path(RUN, "results", paste0("ga_results_", LABEL, ".csv")), skip = 6, header = TRUE, check.names = FALSE); base_nll <- gar$min_LL[gar$gen == -1][1] }
if(ENS_RULE == "hm") {   # same members as the by-series figures: keep only the runs listed in ensemble_members.csv
  mf <- file.path(PLOTS, "ts", "ensemble_members.csv")
  if(file.exists(mf)) { mem <- read.csv(mf); ga_runs <- ga_runs[round(ga_runs$fitness, 6) %in% round(mem$NLL, 6), , drop = FALSE]; fit <- ga_runs$fitness[ga_runs$exists]
  } else { message("ensemble_members.csv not found (run 'fig fits by data series phase6.R' first): using the models better than the baseline instead"); ENS_RULE <- "baseline" }
}
q_keep <- if(ENS_RULE == "hm") 1 else if(ENS_RULE == "quantile") ENS_Q else if(ENS_RULE == "baseline" && is.finite(base_nll)) mean(fit < base_nll) else if(ENS_RULE == "improvement" && is.finite(base_nll)) mean(fit <= best + ENS_FRAC * (base_nll - best)) else 1
temper_T <- function(nll, frac) uniroot(function(T) { w <- exp(-(nll - min(nll)) / T); sum(w)^2 / sum(w^2) - frac * length(nll) }, c(1e-3, 1e7))$root
ga_runs$ens_weight <- 1; if(FALSE) ga_runs$ens_weight <- if(ENS_WEIGHT_MODE == "tempered") exp(-(ga_runs$fitness - best) / temper_T(fit[fit <= stats::quantile(fit, q_keep)], ENS_ESS_FRAC)) else if(is.finite(base_nll)) pmax(base_nll - ga_runs$fitness, 0) else 1   # weight of each model in the ensemble mean (see the by-series script)
message("models drawn: ", round(q_keep * length(fit)), " of ", length(fit), " (rule '", ENS_RULE, "')")

region_ts <- plot_region_timeseries_grid(
  ga_runs = ga_runs, species_pattern = "gag 0", init_run_dir = BASE_RUN,
  region_mask = age0_regions, region_attributes = region_attrs, obs = obs,
  domain_obs_pattern = "FWCNMFS", map_show_land = TRUE,
  extent_csv = file.path(BASE_RUN, "EcospaceMapBiomass-gag 0.csv"),
  show_ensemble = TRUE, ensemble_style = "lines", palette = "plasma",     # every selected model as a thin line coloured by its NLL
  ens_mode = "quantile", keep_fitness_quantile = q_keep,
  ensemble_max_folders = sum(ga_runs$exists), plots_dir = file.path(PLOTS, if(ENS_RULE == "all") "ts_all_models" else "ts"),
  png_file = paste0("region_timeseries_gag_0", GAG0_SUF, ".png"))

# compact version for an A4 page (printed size, about 8 pt text): map + 6 panels in 3 columns, legend in the free cell, NLL bar on the right
PRINT_WIDTH <- 6.3      # inches: 7.5 = page width with small margins, 6.3 = A4 portrait with 2.5 cm margins
region_ts_print <- plot_region_timeseries_grid(
  ga_runs = ga_runs, species_pattern = "gag 0", init_run_dir = BASE_RUN,
  region_mask = age0_regions, region_attributes = region_attrs, obs = obs,
  domain_obs_pattern = "FWCNMFS", map_show_land = TRUE,
  extent_csv = file.path(BASE_RUN, "EcospaceMapBiomass-gag 0.csv"),
  show_ensemble = TRUE, ensemble_style = "lines", palette = "plasma",
  ens_mode = "quantile", keep_fitness_quantile = q_keep,
  ensemble_max_folders = sum(ga_runs$exists), plots_dir = file.path(PLOTS, if(ENS_RULE == "all") "ts_all_models" else "ts"),
  base_size = 9, print_width = PRINT_WIDTH, dpi = 300, png_file = paste0("region_timeseries_gag_0_A4", GAG0_SUF, ".png"))
