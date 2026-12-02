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
A <- do.call(rbind, A)
# extra columns: NLL per observation and the 80% ensemble (mean NLL of the 296 members, as in the regional age-0 results)
MS <- read.csv(file.path(PR, "discussion_checks", "06_member_series_nll.csv"), stringsAsFactors = FALSE); MS$Title <- sub("\\|.*", "", MS$series)
spc_of <- function(t) ifelse(grepl("^GAG_", t), "Gag", ifelse(grepl("^REDGRP_", t), "Red grouper", "Other groups"))
mm <- setNames(MS$member_mean, MS$Title); msp <- spc_of(MS$Title)
A$`Baseline NLL per observation` <- NA_real_; A$`Best-model NLL per observation` <- NA_real_; A$`Ensemble members, mean NLL` <- NA_real_; A$`Change in NLL, ensemble members (%)` <- NA_real_
for (i in seq_len(nrow(A))) { cmp <- A$Component[i]; n <- A$`Observations (n)`[i]; bs <- A$`Baseline NLL`[i]
  v <- if (cmp %in% names(mm)) mm[[cmp]] else if (grepl("^Temporal NLL", cmp)) sum(mm) else if (A$Level[i] == 2 && any(sapply(c("Gag", "Red grouper", "Other groups"), function(k) startsWith(cmp, k)))) sum(mm[msp == c("Gag", "Red grouper", "Other groups")[sapply(c("Gag", "Red grouper", "Other groups"), function(k) startsWith(cmp, k))]]) else NA_real_
  if (!is.na(n) && n > 0) { A$`Baseline NLL per observation`[i] <- r1(bs / n); if (!is.na(A$`Best-model NLL`[i])) A$`Best-model NLL per observation`[i] <- r1(A$`Best-model NLL`[i] / n) }
  if (!is.na(v)) { A$`Ensemble members, mean NLL`[i] <- r1(v); A$`Change in NLL, ensemble members (%)`[i] <- r1(100 * (v - bs) / bs) } }
# contribution to the fit: decrease in NLL of each row (best minus baseline) in percentage points of the baseline NLL of the FULL objective (same denominator as Fig. 2C and 2D)
BASE_GR <- TOT$NLL_baseline
CN <- "Contribution to the fit (points of total decrease)"
A[[CN]] <- r1(100 * (A$`Best-model NLL` - A$`Baseline NLL`) / BASE_GR)
A[["Share of the total decrease in NLL (%)"]] <- r1(100 * (A$`Best-model NLL` - A$`Baseline NLL`) / (TOT$NLL_best - TOT$NLL_baseline))   # 100 = the whole decrease; components add up to 100, negative = worsened
# summary rows by species and data type
tsr <- A[A$Level == 3 & A$`Share of` == "Temporal NLL" & grepl("^(GAG_|REDGRP_)", A$Component), ]
tsr$sp <- ifelse(grepl("^GAG_", tsr$Component), "Gag", "Red grouper")
tsr$dt <- ifelse(tsr$`Data type` == "Relative biomass index", "biomass indices", ifelse(tsr$`Data type` %in% c("Catch", "Relative catch"), "catch (C)", "fishing mortality (F)"))
S <- list()
for (sp in c("Gag", "Red grouper")) for (dd in c("biomass indices", "catch (C)", "fishing mortality (F)")) { z <- tsr[tsr$sp == sp & tsr$dt == dd, ]
  b <- sum(z$`Baseline NLL`); e <- sum(z$`Best-model NLL`)
  S[[length(S) + 1]] <- data.frame(Level = 2, Component = paste0("Summary: ", sp, " ", dd), Group = "", `Data type` = dd, `Observations (n)` = sum(z$`Observations (n)`), `Baseline NLL` = r1(b), `Baseline share (%)` = NA, `Best-model NLL` = r1(e), `Best-model share (%)` = NA, `Change in NLL (%)` = r1(100 * (e - b) / b), `Share of` = "Summary by species and data type", check.names = FALSE) }
S <- do.call(rbind, S)
for (cc in setdiff(names(A), names(S))) S[[cc]] <- NA
S[[CN]] <- r1(100 * (S$`Best-model NLL` - S$`Baseline NLL`) / BASE_GR)
S[["Share of the total decrease in NLL (%)"]] <- r1(100 * (S$`Best-model NLL` - S$`Baseline NLL`) / (TOT$NLL_best - TOT$NLL_baseline))
A <- rbind(A, S[, names(A)])
# ensemble members (296): mean and range of the contribution, for the rows plotted in Fig. 2C (species x data type) and their parents
SM <- read.csv(file.path(PR, "discussion_checks", "06_member_series_matrix.csv"), check.names = FALSE, stringsAsFactors = FALSE); SM$member <- NULL
SMT <- sub("\\|.*", "", names(SM)); MT <- read.csv(file.path(PR, "discussion_checks", "06_member_totals_and_maps.csv"), check.names = FALSE)
ENS <- "Contribution to the fit, ensemble members: mean (min to max)"; A[[ENS]] <- NA_character_
fmtr <- function(v) sprintf("%.1f (%.1f to %.1f)", mean(v), min(v), max(v))
memc <- function(titles) rowSums(SM[, SMT %in% titles, drop = FALSE])
setens <- function(idx, mem, base) A[[ENS]][idx] <<- fmtr(100 * (mem - base) / BASE_GR)
for (sp in c("Gag", "Red grouper")) { for (dd in c("biomass indices", "catch (C)", "fishing mortality (F)")) { z <- tsr[tsr$sp == sp & tsr$dt == dd, ]
    setens(which(A$Component == paste0("Summary: ", sp, " ", dd)), memc(z$Component), sum(z$`Baseline NLL`)) }
  z <- tsr[tsr$sp == sp, ]; setens(which(A$Component == sp & A$Level == 2), memc(z$Component), sum(z$`Baseline NLL`)) }
mp <- list(`Gag maps` = c("gag 2-4", "gag 5+"), `Red grouper maps` = c("red grouper 3-4", "red grouper 5+"))
for (nm in names(mp)) setens(which(A$Component == nm), rowSums(MT[, mp[[nm]]]), A$`Baseline NLL`[A$Component == nm])
setens(which(A$Component == "Four focal maps (gag and red grouper stanzas)"), rowSums(MT[, unlist(mp)]), A$`Baseline NLL`[A$Component == "Four focal maps (gag and red grouper stanzas)"])
for (m in unlist(mp)) setens(which(A$Component == paste("Map,", m)), MT[[m]], A$`Baseline NLL`[A$Component == paste("Map,", m)])
cat("check ensemble contribution (Summary rows):\n"); print(A[grepl("^Summary", A$Component), c("Component", CN, ENS)], row.names = FALSE)
cat("check: baseline", BASE_GR, " sum of contributions of temporal groups + spatial groups:", sum(A[[CN]][A$Level == 2 & A$`Share of` %in% c("Temporal NLL", "Spatial NLL")], na.rm = TRUE), "\n")
write.csv(A, file.path(OUT, "Table_full_NLL_all_components.csv"), row.names = FALSE, na = "")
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
# ensemble-median position in the search range (all final-generation models, within 1% of a bound, log scale when the range spans more than a factor of 20), as in the contribution figure
pv  <- read.csv(file.path(RUN, "results", "parvec_ga01.csv"), check.names = FALSE); names(pv)[1] <- "par"
pop <- read.csv(file.path(RUN, "results", "final_ga_popga01.csv"), check.names = FALSE); rn <- read.csv(file.path(RUN, "results", "final_ga_runs_ga01.csv"))
N_ENS <- sum(rn$fitness <= quantile(rn$fitness, 1)); Xe <- as.matrix(pop[rn$gapop_row[order(rn$fitness)][seq_len(N_ENS)], pv$par]); Lb <- pv$L.bounds; Ub <- pv$U.bounds; lgb <- Ub / Lb > 20
posb <- sapply(seq_along(pv$par), function(j) if (lgb[j]) (log(Xe[, j]) - log(Lb[j])) / (log(Ub[j]) - log(Lb[j])) else (Xe[, j] - Lb[j]) / (Ub[j] - Lb[j]))
BD <- data.frame(par = pv$par, median_position = apply(posb, 2, median)); cat("ensemble size", N_ENS, " parameters at a bound:", sum(BD$median_position < 0.01 | BD$median_position > 0.99), "\n")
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
    `Best-model position in range (%)` = "", `Median-of-final-population position in range (%)` = "", `At a search bound (median of final population, within 1% of the range)` = paste0(s$at_bound, " of ", s$n_parameters), `Importance (%)` = s$importance_share_pct,
    `Effect of fitting the type on NLL, best model (%)` = s$effect_best_pct, `Effect of fitting the type on NLL, median across models (%)` = s$effect_median_pct, `Effect, 10th to 90th percentile across models (%)` = paste0(s$effect_q10_pct, " to ", s$effect_q90_pct), check.names = FALSE)
  rows[[length(rows) + 1]] <- data.frame(`Parameter type` = ty, Parameter = d$parameter, Description = d$Description, Baseline = pdfmt(d$baseline), Best = pdfmt(d$best), `Lower bound` = pdfmt(d$lower_bound), `Upper bound` = pdfmt(d$upper_bound),
    `Best-model position in range (%)` = round(d$position_best_pct, 1), `Median-of-final-population position in range (%)` = round(d$median_pos, 1), `At a search bound (median of final population, within 1% of the range)` = ifelse(d$median_pos < 1 | d$median_pos > 99, "yes", "no"), `Importance (%)` = round(d$importance_pct, 1), `Effect of fitting the type on NLL, best model (%)` = "", `Effect of fitting the type on NLL, median across models (%)` = "", `Effect, 10th to 90th percentile across models (%)` = "", check.names = FALSE)
}
B <- do.call(rbind, rows); write.csv(B, file.path(OUT, "Table_full_parameters_all.csv"), row.names = FALSE)
cat("Table B rows:", nrow(B), " parameters:", sum(B$Parameter != ""), " at bound (type counts):", sum(PT$at_bound), " importance sum:", round(sum(P$importance_pct), 1), "\n")
print(B[B$Parameter != "", c("Parameter", "Description")][c(1:6, 20:24, 60:64, 90:98), ], row.names = FALSE)
