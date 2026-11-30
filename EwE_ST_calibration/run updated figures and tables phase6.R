# run updated figures and tables phase6.R
# ONE line to regenerate the supplementary tables, the supplementary figures and the updated figures, WITHOUT the maps, the GA or the Ecospace runs.
# Everything reads files that already exist in <RUN>/plots_R, <RUN>/results and <RUN>/inputs.
# Run:  source("/Users/daniel/Documents/GitHub/personal/EwE_ST_calibration/run updated figures and tables phase6.R")
# Each step is wrapped so that one error does not stop the others; the summary at the end lists what worked.
REPO <- Sys.getenv("EWE_REPO", "~/Documents/GitHub/personal/EwE_ST_calibration")
STEPS <- c(
  # tables and checks (seconds)
  "supplement tables and checks phase6.R",          # S0-S6 tables, ensemble and noise, verification_report.txt
  "cutoff table with baseline check phase6.R",      # ensemble cutoff table (80th percentile justification)
  "table ensemble structured phase6.R",             # minimal ensemble and noise table
  "tables manuscript phase6.R",                     # short NLL composition and parameter-type tables
  "tables full coverage phase6.R",                  # Table SA (all 58 series and 11 maps) and Table SB (all 98 parameters)
  # figures (about a minute each)
  "fig cutoff small phase6.R",                      # small cutoff figure
  "fig response curves all phase6.R",               # response curves of all 24 environmental and red tide functions
  # "fig contribution and parameters phase6.R",    # Figure 2C and 2D (random forest, a few minutes): remove the # to refresh it
  "ga final pop distr red grouper stacked phase6.R",# red grouper stacked distributions (loads its own inputs)
  "ga final pop distr gag and red grouper stacked phase6.R", # gag and red grouper together, one stacked figure
  # copies everything into one folder with the final supplementary names
  "collect supplement files phase6.R")
res <- data.frame(step = STEPS, status = NA_character_, stringsAsFactors = FALSE)
for (i in seq_along(STEPS)) {
  f <- file.path(path.expand(REPO), STEPS[i]); message("\n==== ", STEPS[i], " ====")
  res$status[i] <- tryCatch({ if (!file.exists(f)) stop("file not found in the repo"); source(f, local = new.env(parent = globalenv())); "ok" }, error = function(e) paste("ERROR:", conditionMessage(e)))
}
cat("\n\nSummary\n"); print(res, row.names = FALSE)
cat("\nOutputs: <RUN>/plots_R/supplement/ (tables and figures), <RUN>/plots_R/supplement/final/ (renamed copies), <RUN>/plots_R/ts/ (stacked distributions)\n")
