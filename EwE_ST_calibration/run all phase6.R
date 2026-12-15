#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# run all phase6.R -- regenerates every manuscript and supplementary figure and table of the phase6 ga01 run with
# all 370 final-generation models (ENS_PROP = 1 in the scripts below) and all 58 fitted series. One call:
#   source("/Users/daniel/Documents/GitHub/personal/EwE_ST_calibration/run all phase6.R")
# Order matters: the results script writes the csv files (NLL by series, rRMSE of the fitted series, cut-off assessment,
# model predictions cache) that the run script reads for the contribution, four-panel, rRMSE and cut-off figures.
# Set EXTRA_PLOTS <- TRUE in 'st calibration run phase6.R' to also get the diagnostic figures that are not in the manuscript.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
REPO <- Sys.getenv("EWE_REPO", file.path(path.expand("~"), "Documents/GitHub/personal/EwE_ST_calibration"))
N_CORES <- 3L                                        # parallel cores; lower = cooler laptop, slower
PRED_ONLY <- FALSE                                   # TRUE would skip the NLL re-scoring that the contribution figure needs
source(file.path(REPO, "check setup phase6.R"))           # lists missing folders/files/packages; stops here if something required is missing
if(.phase6_missing > 0) stop(.phase6_missing, " required item(s) missing: fix them (see the table above) and call this again.")
t0 <- Sys.time()
# on a new computer plots_R/ts/parameters_calibrated_vs_not.csv does not exist yet: the run script writes it and the results script reads it.
RUN_ <- Sys.getenv("EWE_RUN", file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))
if(!file.exists(file.path(RUN_, "plots_R", "ts", "parameters_calibrated_vs_not.csv"))){
  message("[0/3] first run on this computer: st calibration run phase6.R once to write the tables that the results script reads")
  source(file.path(REPO, "st calibration run phase6.R")) }
message("[1/3] st results phase6.R (NLL re-scoring, rRMSE of the 58 fitted series, cut-off assessment)")
source(file.path(REPO, "st results phase6.R"))
message("[2/3] fig fits by data series phase6.R (fits by data series, regional adult figure with map, all-group supplement; writes the ensemble members used by the gag-0 figure)")
ENS_RULE_OVERRIDE <- "all"; source(file.path(REPO, "fig fits by data series phase6.R"))    # approach 1: all final-generation models (plots_R/ts_all_models)
ENS_RULE_OVERRIDE <- "hm"; source(file.path(REPO, "fig fits by data series phase6.R"))     # approach 2: filtered models (better than the baseline, outliers removed; plots_R/ts)
message("[3/3] st calibration run phase6.R (all other figures and tables, gag-0 figure with the same ensemble)")
source(file.path(REPO, "st calibration run phase6.R"))
ENS_RULE_OVERRIDE <- "all"; source(file.path(REPO, "fig region timeseries gag0 phase6.R"))    # gag-0 figures with all models too (plots_R/ts_all_models)
message("Finished in ", round(difftime(Sys.time(), t0, units = "mins")), " min. Figures are in <RUN>/plots_R.")
