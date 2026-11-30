# tables full coverage phase6.R
# Two supplementary tables that cover ALL the data and ALL the parameters of the calibration. Nothing is re-run.
#  Table A  NLL of every component: total objective, temporal and spatial parts, all 58 time series, all 11 maps (baseline vs best model).
#  Table B  All 98 calibrated parameters with readable names, grouped by parameter type (type summary line first).
# Reads: plots_R/nll_temporal_by_series.csv, nll_spatial_by_map.csv, ts/Table_S_nll_composition.csv, ts/Table_S_parameter_changes_all.csv,
#        ts/Table_parameter_types.csv and the three input files (vulnerabilities, fleet dynamics, response-function table) used for the labels.
# Run:   source(file.path(Sys.getenv("EWE_REPO", "~/Documents/GitHub/personal/EwE_ST_calibration"), "tables full coverage phase6.R"))
# Output: plots_R/supplement/Table_full_NLL_all_components.csv and Table_full_parameters_all.csv
RUN <- Sys.getenv("EWE_RUN", file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))
PR <- file.path(RUN, "plots_R"); TS <- file.path(PR, "ts"); IN <- file.path(RUN, "inputs"); OUT <- file.path(PR, "supplement"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
fin <- function(pat) list.files(IN, pattern = pat, full.names = TRUE)[1]
r1  <- function(x) round(x, 1)

# ---- group and fleet names (EwE group number = Poolcode) ------------------------------------------------------------------------------------
vm <- read.csv(fin("Vulnerabilities\\.csv$"), check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
gname <- setNames(trimws(vm[[2]]), vm[[1]])                                  # 1..26 (24-26 are macroalgae, phytoplankton, sediment detritus)
fl <- read.csv(fin("Fleet dynamics\\.csv$"), check.names = FALSE, stringsAsFactors = FALSE); fname <- setNames(trimws(fl[["Fleet name"]]), fl[[1]])
cap1 <- function(s) paste0(toupper(substring(s, 1, 1)), substring(s, 2))

# ======================================== TABLE A ================================================================================================
ts <- read.csv(file.path(PR, "nll_temporal_by_series.csv"), stringsAsFactors = FALSE)
sp <- read.csv(file.path(PR, "nll_spatial_by_map.csv"), stringsAsFactors = FALSE)
nc <- read.csv(file.path(TS, "Table_S_nll_composition.csv"), stringsAsFactors = FALSE)
TOT <- nc[nc$item == "Total", c("NLL_baseline", "NLL_best")]; TMP <- nc[nc$item == "Temporal NLL", c("NLL_baseline", "NLL_best")]; SPA <- nc[nc$item == "Spatial NLL", c("NLL_baseline", "NLL_best")]
ts$species <- ifelse(grepl("^GAG_", ts$Title), "Gag", ifelse(grepl("^REDGRP_", ts$Title), "Red grouper", "Other groups"))
ts$group   <- gname[as.character(ts$Poolcode)]
dtype <- c(BiomassRel = "Relative biomass index", Catches = "Catch", CatchesRel = "Relative catch", FishingMortalityRef = "Fishing mortality (reference)")
ts$dtype <- dtype[ts$Type.name]
cat("check temporal sums (baseline, best):", round(sum(ts$loglik.baseline), 1), round(sum(ts$loglik.best), 1), " expected", TMP$NLL_baseline, TMP$NLL_best, "\n")
cat("check spatial sums (baseline, best by diff expected):", round(sum(sp$baseline), 1), " expected", SPA$NLL_baseline, "\n")

row <- function(level, comp, grp, dt, n, b, s, parent, pb, ps)
  data.frame(Level = level, Component = comp, Group = grp, `Data type` = dt, `Observations (n)` = n, `Baseline NLL` = r1(b), `Baseline share (%)` = r1(100 * b / pb),
             `Best-model NLL` = ifelse(is.na(s), NA, r1(s)), `Best-model share (%)` = ifelse(is.na(s), NA, r1(100 * s / ps)),
             `Change in NLL (%)` = ifelse(is.na(s), NA, r1(100 * (s - b) / b)), `Share of` = parent, check.names = FALSE)
A <- list()
A[[1]] <- row(0, "Total objective", "", "", NA, TOT$NLL_baseline, TOT$NLL_best, "Total objective", TOT$NLL_baseline, TOT$NLL_best)
A[[2]] <- row(1, "Temporal NLL (58 time series)", "", "", sum(ts$n), TMP$NLL_baseline, TMP$NLL_best, "Total objective", TOT$NLL_baseline, TOT$NLL_best)
for (spc in c("Gag", "Red grouper", "Other groups")) {
  d <- ts[ts$species == spc, ]; d <- d[order(-d$loglik.best), ]
  A[[length(A) + 1]] <- row(2, paste0(spc, ifelse(spc == "Other groups", " (catch series of three groups)", "")), "", "", sum(d$n), sum(d$loglik.baseline), sum(d$loglik.best), "Temporal NLL", TMP$NLL_baseline, TMP$NLL_best)
  for (i in seq_len(nrow(d))) A[[length(A) + 1]] <- row(3, d$Title[i], d$group[i], d$dtype[i], d$n[i], d$loglik.baseline[i], d$loglik.best[i], "Temporal NLL", TMP$NLL_baseline, TMP$NLL_best)
}
A[[length(A) + 1]] <- row(1, "Spatial NLL (11 maps)", "", "", NA, SPA$NLL_baseline, SPA$NLL_best, "Total objective", TOT$NLL_baseline, TOT$NLL_best)
foc <- c("gag 2-4", "gag 5+", "red grouper 3-4", "red grouper 5+"); F <- sp[sp$map %in% foc, ]; O <- sp[!sp$map %in% foc, ]
FB <- sum(F$baseline); FS <- sum(F$best); dt <- "Predicted vs. survey-based distribution"
A[[length(A) + 1]] <- row(2, "Four focal maps (gag and red grouper stanzas)", "", dt, NA, FB, FS, "Spatial NLL", SPA$NLL_baseline, SPA$NLL_best)
for (spc in c("Gag", "Red grouper")) {
  Fs <- F[grepl(ifelse(spc == "Gag", "^gag", "^red"), F$map), ]; sb <- sum(Fs$baseline); ss <- sum(Fs$best)
  A[[length(A) + 1]] <- row(3, paste(spc, "maps"), "", dt, NA, sb, ss, "Four focal maps", FB, FS)
  for (i in seq_len(nrow(Fs))) A[[length(A) + 1]] <- row(4, paste("Map,", Fs$map[i]), Fs$map[i], dt, NA, Fs$baseline[i], Fs$best[i], paste(spc, "maps"), sb, ss)
}
oth_b <- sum(O$baseline); oth_s <- SPA$NLL_best - FS                                              # best of the other seven maps by difference
A[[length(A) + 1]] <- row(2, "Seven other maps combined (best model by difference)", "", dt, NA, oth_b, oth_s, "Spatial NLL", SPA$NLL_baseline, SPA$NLL_best)
for (i in seq_len(nrow(O))) A[[length(A) + 1]] <- row(3, paste("Map,", O$map[i]), O$map[i], dt, NA, O$baseline[i], NA, "Spatial NLL (seven other maps)", oth_b, NA)
A <- do.call(rbind, A); write.csv(A, file.path(OUT, "Table_full_NLL_all_components.csv"), row.names = FALSE, na = "")
cat("\nTable A rows:", nrow(A), "\n"); print(head(A[, c(2, 6:11)], 12), row.names = FALSE)

# ======================================== TABLE B ================================================================================================
P  <- read.csv(file.path(TS, "Table_S_parameter_changes_all.csv"), stringsAsFactors = FALSE)
PT <- read.csv(file.path(TS, "Table_parameter_types.csv"), stringsAsFactors = FALSE)
rs <- read.csv(fin("response shape pars\\.csv$"), stringsAsFactors = FALSE, check.names = FALSE)
vcol <- function(prey, pred) suppressWarnings(as.numeric(vm[as.character(vm[[1]]) == as.character(prey), as.character(pred)]))
fx <- function(num) {                                                                          # response-function name -> group and driver
  nm <- rs[["Function name"]][rs$fxn_num == num]; nm <- trimws(sub("^[0-9]+_", "", nm))
  m <- regmatches(nm, regexec("^(.*?)_(depth|DO|temp|salinity|red_tide_M0|red_tide_foraging)(_.*)?$", nm))[[1]]
  drv <- c(depth = "depth", DO = "dissolved oxygen", temp = "temperature", salinity = "salinity", red_tide_M0 = "red tide mortality", red_tide_foraging = "red tide foraging")[m[3]]
  list(group = trimws(m[2]), driver = drv) }
term <- c(slope = "slope", inflection = "inflection point", xmid = "midpoint", mid = "midpoint", width = "width", mean = "mean")
lab <- function(p) {
  if (grepl("^disp_", p)) { g <- sub("disp_", "", p); return(paste0("Dispersal rate, ", gname[g])) }
  if (grepl("^flt_", p))  { k <- strsplit(p, "_")[[1]]; return(paste0(cap1(fname[k[2]]), ", ", c(mult = "total effort multiplier", pow = "effective power")[k[3]])) }
  if (grepl("^vul_", p))  { k <- strsplit(p, "_")[[1]]; return(paste0(cap1(gname[k[2]]), " (predator) on ", gname[k[3]], " (prey)")) }
  m <- regmatches(p, regexec("^(env|rt)([0-9]+)_type([0-9]+)_([a-z]+)\\.adj$", p))[[1]]; f <- fx(as.integer(m[3]))
  if (m[2] == "env") paste0(cap1(f$driver), " response, ", f$group, ", ", term[m[5]], " (multiplier)")
  else paste0(cap1(f$driver), " response, ", f$group, ", ", term[m[5]], " (multiplier)") }
P$Description <- vapply(P$parameter, lab, "")
# importance (share of the NLL variation across GA evaluations, grouped random forest) and ensemble-median position come from the contribution-figure files
IMP <- read.csv(file.path(TS, "Fig_parameter_type_F_all_parameters.csv"), stringsAsFactors = FALSE); P$importance_pct <- IMP$share[match(P$parameter, IMP$par)]
# ensemble-median position in the search range (296-model ensemble, outer 5%, log scale when the range spans more than a factor of 20), as in the contribution figure
pv  <- read.csv(file.path(RUN, "results", "parvec_ga01.csv"), check.names = FALSE); names(pv)[1] <- "par"
pop <- read.csv(file.path(RUN, "results", "final_ga_popga01.csv"), check.names = FALSE); rn <- read.csv(file.path(RUN, "results", "final_ga_runs_ga01.csv"))
N_ENS <- sum(rn$fitness <= quantile(rn$fitness, 0.8)); Xe <- as.matrix(pop[rn$gapop_row[order(rn$fitness)][seq_len(N_ENS)], pv$par]); Lb <- pv$L.bounds; Ub <- pv$U.bounds; lgb <- Ub / Lb > 20
posb <- sapply(seq_along(pv$par), function(j) if (lgb[j]) (log(Xe[, j]) - log(Lb[j])) / (log(Ub[j]) - log(Lb[j])) else (Xe[, j] - Lb[j]) / (Ub[j] - Lb[j]))
BD <- data.frame(par = pv$par, median_position = apply(posb, 2, median)); cat("ensemble size", N_ENS, " parameters at a bound:", sum(BD$median_position < 0.05 | BD$median_position > 0.95), "\n")
P$median_pos <- 100 * BD$median_position[match(P$parameter, BD$par)]
# check of the vulnerability direction against the baseline value in the vulnerability matrix (row = prey, column = predator)
vv <- P[grepl("^vul_", P$parameter), ]; vb <- mapply(function(p) { k <- strsplit(p, "_")[[1]]; vcol(k[3], k[2]) }, vv$parameter)
cat("\nVulnerability baseline equals the matrix value (prey row, predator column) for", sum(abs(vb - vv$baseline) < 1e-6, na.rm = TRUE), "of", nrow(vv), "parameters\n")
P$type <- factor(P$type, levels = PT$type); P <- P[order(P$type, -P$importance_pct), ]
pdfmt <- function(x) ifelse(abs(x) >= 100, round(x, 1), ifelse(abs(x) >= 10, round(x, 2), signif(x, 3)))
rows <- list()
for (ty in PT$type) {
  s <- PT[PT$type == ty, ]; d <- P[P$type == ty, ]
  rows[[length(rows) + 1]] <- data.frame(`Parameter type` = ty, Parameter = "", Description = paste0("All ", s$n_parameters, " parameters of the type"), Baseline = "", Best = "", `Lower bound` = "", `Upper bound` = "",
    `Best-model position in range (%)` = "", `Ensemble-median position in range (%)` = "", `At a search bound (ensemble median)` = paste0(s$at_bound, " of ", s$n_parameters), `Importance (%)` = s$importance_share_pct,
    `Effect of fitting the type on NLL, best model (%)` = s$effect_best_pct, `Effect of fitting the type on NLL, median across models (%)` = s$effect_median_pct, check.names = FALSE)
  rows[[length(rows) + 1]] <- data.frame(`Parameter type` = ty, Parameter = d$parameter, Description = d$Description, Baseline = pdfmt(d$baseline), Best = pdfmt(d$best), `Lower bound` = pdfmt(d$lower_bound), `Upper bound` = pdfmt(d$upper_bound),
    `Best-model position in range (%)` = round(d$position_best_pct, 1), `Ensemble-median position in range (%)` = round(d$median_pos, 1), `At a search bound (ensemble median)` = ifelse(d$median_pos < 5 | d$median_pos > 95, "yes", "no"), `Importance (%)` = round(d$importance_pct, 1), `Effect of fitting the type on NLL, best model (%)` = "", `Effect of fitting the type on NLL, median across models (%)` = "", check.names = FALSE)
}
B <- do.call(rbind, rows); write.csv(B, file.path(OUT, "Table_full_parameters_all.csv"), row.names = FALSE)
cat("Table B rows:", nrow(B), " parameters:", sum(B$Parameter != ""), " at bound (type counts):", sum(PT$at_bound), " importance sum:", round(sum(P$importance_pct), 1), "\n")
print(B[B$Parameter != "", c("Parameter", "Description")][c(1:6, 20:24, 60:64, 90:98), ], row.names = FALSE)
