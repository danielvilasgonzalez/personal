#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# fig fits by data series phase6.R -- time series fits drawn by DATA SERIES (not by functional group)
#
#   1. one figure per species (gag, red grouper, other groups) and variable (biomass indices, catch, F): one panel per fitted data series.
#      Panel title = series name, the stanza(s) it was matched to and the region(s) of the model it covers. The prediction of a series is the
#      one used in the objective (pool codes summed, regions area-weighted, relative series rescaled by q = mean(pred) / mean(obs)).
#      Dots = observations, coloured lines = the 370 final-generation models (colour = total NLL), dashed black = baseline, blue = best.
#   2. Fig_fits_by_series_gag_biomass_adults.png : the same for the adult gag series (all gag biomass series except the six age-0 regional
#      indices, which have their own figure with the map); no map, because the regions of the adult series are basically shelf-wide.
#   3. Fig_S_all_group_biomass_by_NLL.png : supplement, biomass of ALL 26 groups (domain-wide, annual mean), all 370 models coloured by
#      total NLL + baseline + best, WITHOUT observations.
#
# Reads only files that already exist: plots_R/discussion_checks/06_pred_all_cache.rds (written by 'st results phase6.R' section 3.6),
# results/final_ga_runs_ga01.csv, inputs/ and the Ecospace_Annual_Average_Region_0_Biomass.csv of each run folder (supplement figure only).
# Run:  source("/Users/daniel/Documents/GitHub/personal/EwE_ST_calibration/fig fits by data series phase6.R")
# Output: <RUN>/plots_R/ts/
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#USER INPUT------------------------------------------------------------------------------------
if(!exists("RUN"))      RUN      <- Sys.getenv("EWE_RUN",  file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))
if(!exists("LABEL"))    LABEL    <- "ga01"
if(!exists("REPO_DIR")) REPO_DIR <- Sys.getenv("EWE_REPO", file.path(path.expand("~"), "Documents/GitHub/personal/EwE_ST_calibration"))
if(!exists("R4_DIR"))   R4_DIR   <- Sys.getenv("EWE_R4",   file.path(path.expand("~"), "Documents/GitHub/R4EwE"))
NCOL_PANELS <- 3          # panels per row in the by-series figures (3, as in the biomass figures by stanza)
NLL_COL_QUANTILE <- 0.95  # colour scale of the NLL is capped at this quantile of the final-generation NLL
# which of the 370 final-generation models are drawn (see the printed table / ensemble_filter_rules.csv for the number each rule keeps):
#   "all"         every final-generation model
#   "baseline"    models that fit better than the baseline model (NLL < baseline NLL)
#   "noise"       NLL within ENS_Z x sqrt(2) x NOISE_SD of the best model: not distinguishable from the best given the evaluation noise
#   "quantile"    best ENS_Q fraction of the final population (ABC-style tolerance defined as a quantile of the distances)
#   "improvement" models that recover at least (1 - ENS_FRAC) of the NLL improvement of the best model over the baseline (NLL <= best + ENS_FRAC x (baseline - best))
ENS_HM_CUT <- "tukey"; ENS_RULE <- if(exists("ENS_RULE_OVERRIDE")) ENS_RULE_OVERRIDE else "hm";   # "hm" = filtered models (better than the baseline, outliers removed); "all" = all final-generation models
   ENS_FRAC <- 0.10; ENS_Q <- 0.50; ENS_WEIGHT_MODE <- "improvement"; ENS_ESS_FRAC <- 0.5   # best 50% of the 370 final-generation models by NLL (all better than the baseline), averaged with tempered NLL weights (effective number = 50% of the kept models); "quantile"/"baseline"/"improvement" cut-offs are still available; keep the same values in the gag-0 script
    ENS_Z <- 3; NOISE_SD <- 20   # NOISE_SD = pooled SD of repeated evaluations of the same parameter set
MAKE_REGIONS_SEPARATE <- FALSE   # supplement: each region and each survey footprint on its own map (not needed with the factorised region map)
MAKE_STANZA_FACETS <- TRUE   # supplement: observed and predicted biomass (and catch, F) by stanza / functional group, same ensemble as the by-series figures
DISPLAY_CAP <- FALSE   # TRUE = drop predictions above 1.5 x the largest observation (reference) of a panel when drawing; FALSE = draw everything (the models drawn are already filtered)
MAKE_SUPPLEMENT_ALL_GROUPS <- TRUE   # reads 371 small csv files (about a minute)
ENS_WEIGHTS <- TRUE                  # weight the ensemble mean by the improvement over the baseline (FALSE = equal weights)
MAKE_STANZA_VARIANT <- FALSE         # TRUE also makes a version with one prediction-only panel per stanza (no observations; reads the regional biomass of every run)
MAKE_REGIONAL_ADULTS_MAP <- TRUE     # regional adult series + map of the regions (fast)
MAKE_REGION_ADULTS <- TRUE           # adult gag, one facet per region (17 x 371 small csv files, a few minutes)

suppressPackageStartupMessages(library(ggplot2))
ENS_SUF <- if(ENS_RULE == "all") "_all_models" else "_filtered_models"   # added to the file names of the ensemble figures
OUT <- file.path(RUN, "plots_R", if(ENS_RULE == "all") "ts_all_models" else "ts"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
COL_BEST <- "#0072B2"

#plotting functions (same look as the faceted biomass figures: dashed grey grid, bold titles, plasma NLL colour bar on the right,
#baseline / best model / median legend at the bottom)------------------------------------------
COL_BEST <- "#20B2AA"   # best model, as in the other ensemble figures
nll_scale <- function(nll, bar_height) {
  lims <- c(min(nll, na.rm = TRUE), as.numeric(quantile(nll, NLL_COL_QUANTILE, na.rm = TRUE)))
  scale_colour_viridis_c(option = "plasma", direction = -1, limits = lims, oob = scales::squish, name = "NLL",
                         breaks = seq(lims[1], lims[2], length.out = 4), labels = function(x) format(round(x), big.mark = ""),
                         guide = guide_colourbar(barheight = grid::unit(bar_height, "in"), barwidth = grid::unit(0.55, "cm"),
                                                 ticks.colour = "black", frame.colour = "black", frame.linewidth = 0.6, title.theme = element_text(size = 12, face = "bold"),
                                                 label.theme = element_text(size = 9)))
}
ref_legend <- function(median_label = MED_LABEL, sc = 1, nrow = 1) {   # (the grey line is the MEAN of the drawn models)
  df <- expand.grid(x = c(1, 2), line = c("Baseline model", "Best model", median_label), stringsAsFactors = FALSE); df$y <- 1
  cols <- c("Baseline model" = "black", "Best model" = COL_BEST); cols[median_label] <- "grey30"
  lts <- c("Baseline model" = "22", "Best model" = "22"); lts[median_label] <- "solid"
  th_leg <- theme_void() + theme(legend.position = "bottom", legend.text = element_text(size = 10 * sc * (if(sc != 1) 0.85 else 1)), legend.margin = margin(0, 0, 0, 0),
                                 legend.key.width = grid::unit(if(sc != 1) max(0.72 * sc, 1.0) else 1.6, "cm"))
  if(utils::packageVersion("ggplot2") >= "3.5.0") th_leg <- th_leg + theme(legend.key.spacing.x = grid::unit(if(sc != 1) 0.35 else 0.8, "cm"))
  if(nrow > 1) th_leg <- th_leg + theme(legend.key.height = grid::unit(0.4, "cm"), legend.key.spacing.y = grid::unit(0, "cm"))   # rows of line types close together
  src <- ggplot(df, aes(x, y, colour = line, linetype = line)) + geom_line(linewidth = 0.85 * sc) +
    scale_colour_manual(values = cols, name = NULL, breaks = names(cols)) + scale_linetype_manual(values = lts, name = NULL, breaks = names(cols)) +
    th_leg + guides(colour = guide_legend(nrow = nrow, override.aes = list(linewidth = 1.5 * sc)), linetype = guide_legend(nrow = nrow))
  g <- ggplotGrob(src); gi <- which(vapply(g$grobs, function(x) inherits(x, "gtable") && x$name == "guide-box", logical(1)))
  patchwork::wrap_elements(full = g$grobs[[gi[1]]], clip = FALSE)
}

# d: long data frame with columns panel, year, model ("base", "m1" = best, "m2", ...), pred, nll ; obs: panel, year, obs (or NULL)
.sci_label <- function(x){ out <- formatC(x, format = "E", digits = 1); out[!is.finite(x)] <- NA_character_; out }   # y labels in scientific notation, same width on every tick (1.5E+05)
plot_by_panel <- function(d, obs = NULL, nll, ncol = 3, ylab = "", fig_height = 8, median_line = TRUE, label_size = 2.6, colour_scale = NULL, sc = 1, square_key = FALSE) {   # sc != 1 scales lines, points and text (sc = 3.6 matches the age-0 region figure)
  d <- d[order(-d$nll), ]                                  # worst first, so the best models are drawn on top
  mem <- d[d$model != "base", ]
  mem$pm <- if("pred_all" %in% names(mem)) mem$pred_all else mem$pred          # the mean uses every model, also those drawn off-scale
  mem$w <- if(exists("WTS", inherits = TRUE) && !is.null(WTS)) unname(WTS[as.character(mem$model)]) else 1   # ensemble weights (see WTS)
  mem$w[is.na(mem$w)] <- 0; mem <- mem[is.finite(mem$pm), ]; mem$wp <- mem$pm * mem$w
  med <- merge(aggregate(wp ~ panel + year, data = mem, FUN = sum), aggregate(w ~ panel + year, data = mem, FUN = sum), by = c("panel", "year"))
  med$pred <- med$wp / med$w                                                   # weighted mean of the drawn models
  p <- ggplot() +
    geom_line(data = mem[mem$model != "m1", ], aes(year, pred, group = model, colour = nll), linewidth = 0.3 * sc, alpha = 0.7)
  if(median_line) p <- p + geom_line(data = med, aes(year, pred), colour = "grey30", linewidth = 0.85 * sc)
  p <- p + geom_line(data = d[d$model == "base", ], aes(year, pred), colour = "black", linewidth = 0.85 * sc, linetype = "22") +
    geom_line(data = d[d$model == "m1", ], aes(year, pred), colour = COL_BEST, linewidth = 0.85 * sc, linetype = "22")
  if(!is.null(obs)) p <- p + (if(sc != 1) geom_point(data = obs, aes(year, obs), shape = 0, colour = "black", size = (if(sc < 2) 1.3 else 1.8) * sc, stroke = (if(sc < 2) 0.5 else 1)) else geom_point(data = obs, aes(year, obs), shape = 21, fill = "white", colour = "black", size = 2.0, stroke = 0.8))
  lab <- data.frame(panel = levels(d$panel), label = ifelse(grepl("^\\.pad", levels(d$panel)), "", levels(d$panel)), stringsAsFactors = FALSE); lab$panel <- factor(lab$panel, levels = levels(d$panel))
  if(square_key) {   # open-square key = observations: a larger square drawn over the first line, the label (same indent on every line) sits on a translucent white box
    sym <- lab[lab$label != "", ]; sym$label <- " \u25A1"
    lab$label <- ifelse(lab$label == "", "", paste0("        ", gsub("\n", "\n        ", lab$label)))
    p <- p + geom_label(data = lab[lab$label != "", ], aes(x = -Inf, y = Inf, label = label), hjust = 0, vjust = 1, size = label_size, fontface = "plain", lineheight = 0.95,
                        fill = scales::alpha("white", 0.8), label.size = 0, label.r = grid::unit(0, "pt"), label.padding = grid::unit(2, "pt")) +
         geom_text(data = sym, aes(x = -Inf, y = Inf, label = label), hjust = 0, vjust = 0.95, size = label_size * 1.7, fontface = "plain")
  }
  p <- p + (if(square_key) NULL else geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), hjust = -0.03, vjust = 1.2, size = label_size, fontface = if(sc != 1) "plain" else "bold", lineheight = 0.95)) +
    facet_wrap(~ panel, ncol = ncol, scales = "free_y", drop = FALSE) + (if(is.null(colour_scale)) nll_scale(nll, bar_height = 0.8 * fig_height) else colour_scale) +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.25)), labels = .sci_label) +
    labs(x = "Year", y = ylab) +
    theme_bw(base_size = 10 * sc) +
    (if(sc != 1) theme(panel.border = element_rect(colour = "grey20", fill = NA, linewidth = 0.55), panel.grid.minor = element_blank(), strip.background = element_blank(), strip.text = element_blank(),
                      axis.title = element_text(size = 10 * sc, face = "bold"), axis.text = element_text(size = 9 * sc, colour = "black"), legend.position = "right")
     else theme(panel.grid.major = element_line(colour = scales::alpha("grey25", 0.35), linetype = "dashed", linewidth = 0.2),
          panel.grid.minor = element_blank(), strip.background = element_blank(), strip.text = element_blank(),
          axis.title = element_text(size = 11), axis.text = element_text(size = 9), legend.position = "right"))
  if(!median_line) return(p)
  p
}
assemble <- function(p, file, width, height, sc = 1, dpi = 200, extra = NULL) {   # extra: a second legend (e.g. the regions) placed below the line legend
  full <- if(is.null(extra)) p / ref_legend(sc = sc) + patchwork::plot_layout(heights = c(1, if(sc != 1) 0.06 else 0.045))
          else p / ref_legend(sc = sc) / extra + patchwork::plot_layout(heights = c(1, 0.035, 0.035))
  ggsave(file.path(OUT, file), full, width = width, height = height, dpi = dpi, limitsize = FALSE)
}

#data-------------------------------------------------------------------------------------------
cache <- file.path(RUN, "plots_R", "discussion_checks", "06_pred_all_cache.rds")
if(!file.exists(cache)) stop("missing ", cache, ": run 'st results phase6.R' (section 3.6) once so that the predictions of every model are cached.")
PA <- readRDS(cache)                                                   # list: base, m1 (= best), m2 ... ; each years x fitted series
runs <- read.csv(file.path(RUN, "results", paste0("final_ga_runs_", LABEL, ".csv")))
runs <- runs[order(runs$fitness), ]
nll_of <- c(base = NA_real_, setNames(runs$fitness, paste0("m", seq_len(nrow(runs)))))
stopifnot(identical(names(PA), names(nll_of)))
base_nll <- NA_real_
bt <- file.path(RUN, "plots_R", "nll_partition_temporal_vs_spatial.csv")
if(file.exists(bt)) { pp <- read.csv(bt); base_nll <- pp$total_NLL[pp$model == "baseline"] }
if(!is.finite(base_nll)) {   # no partition file yet (results script not run on this computer): baseline NLL = generation -1 of the GA results
  gar <- tryCatch(read.csv(file.path(RUN, "results", paste0("ga_results_", LABEL, ".csv")), skip = 6, header = TRUE, check.names = FALSE), error = function(e) NULL)
  if(!is.null(gar)) base_nll <- gar$min_LL[gar$gen == -1][1] }
nll_of["base"] <- if(is.finite(base_nll)) base_nll else NA_real_

# ensemble filter----------------------------------------------------------------------------------
fin <- nll_of[-1]; best_nll <- min(fin); gap <- nll_of[["base"]] - best_nll
rules <- list(all = names(fin),
              baseline = if(is.finite(gap)) names(fin)[fin < nll_of[["base"]]] else names(fin),
              noise = names(fin)[fin - best_nll <= ENS_Z * sqrt(2) * NOISE_SD],
              quantile = names(fin)[fin <= quantile(fin, ENS_Q)],
              improvement = if(is.finite(gap)) names(fin)[fin - best_nll <= ENS_FRAC * gap] else names(fin))
rule_tab <- data.frame(rule = names(rules), n_models = lengths(rules),
                       max_NLL = vapply(rules, function(r) max(fin[r]), 1), delta_to_best = vapply(rules, function(r) max(fin[r]) - best_nll, 1))
print(rule_tab, row.names = FALSE); write.csv(rule_tab, file.path(OUT, "ensemble_filter_rules.csv"), row.names = FALSE)

# observed series (same set-up as 'st results phase6.R')
if (requireNamespace("R4EwE", quietly = TRUE)) { suppressMessages(library(R4EwE)) } else {
  system.file <- function(..., package = "") if (package == "R4EwE") file.path(R4_DIR, "inst", ...) else base::system.file(..., package = package)
  for (f in c("globals.R", "utils.R", "input_output.R", "Ecospace_objective_functions.R", "Spatial_likelihood.R", "fn.ecospace_gif.R"))
    suppressMessages(source(file.path(R4_DIR, "R", f)))
}
inp <- file.path(RUN, "inputs")
vuls <- read.csv(file.path(inp, "WFS-MICE EwE 2.13 v67020-Vulnerabilities.csv"), row.names = 1)
group.names <- gsub(" ", "_", vuls[, 1]); group_lab <- gsub("_", " ", group.names)
obs.ts <- fn.read_ecosim_timeseries(file.path(inp, "ts_mice_v5_discards_ecospace_regions_sedar105.csv"))
th <- obs.ts$ts.head; obs_yrs <- as.numeric(rownames(obs.ts$ts))
fit_rows <- which(th$Type %in% c(0, 1, 6, 61, 104) & !is.na(th$Weight) & th$Weight > 0)
stopifnot(ncol(PA[[1]]) == length(fit_rows), nrow(PA[[1]]) == length(obs_yrs))
OBS <- obs.ts$ts[, fit_rows, drop = FALSE]; OBS[OBS <= 0] <- NA
# "hm": history-matching style screen on the single series (Vernon et al. 2010: a model is implausible if ANY output is far from the data). For each model and each fitted series
# the relative RMSE (RMSE / mean observation) is standardised across the final population ((e - median) / MAD, per series); the implausibility of a model is its WORST series
# (max over series). Among the models better than the baseline, the ENS_Q fraction of the final population (0.5 = 185 of 370) with the lowest implausibility is kept, which removes
# the models that fit the total NLL but spike in one series.
if(ENS_RULE == "hm") {
  ms <- names(fin)
  E <- sapply(seq_len(ncol(OBS)), function(k) vapply(ms, function(m) { o <- OBS[, k]; p <- PA[[m]][, k]; ok <- !is.na(o) & is.finite(p)
                                                                         if(sum(ok) < 5) NA_real_ else sqrt(mean((p[ok] - o[ok])^2)) / mean(o[ok]) }, 1))
  Z <- apply(E, 2, function(e) { sdv <- stats::mad(e, na.rm = TRUE); if(!is.finite(sdv) || sdv == 0) sdv <- stats::sd(e, na.rm = TRUE); (e - stats::median(e, na.rm = TRUE)) / sdv })
  Z[!is.finite(Z)] <- NA
  Imp <- apply(Z, 1, function(z) if(all(is.na(z))) Inf else max(z, na.rm = TRUE)); names(Imp) <- ms
  cand <- ms[fin < nll_of[["base"]]]
  if(ENS_HM_CUT == "tukey") {   # no chosen percentage: drop the outliers among the better-than-baseline models with Tukey's fence (Q3 + 1.5 IQR of the worst-series score)
    qq <- stats::quantile(Imp[cand], c(0.25, 0.75), na.rm = TRUE); fence <- qq[[2]] + 1.5 * (qq[[2]] - qq[[1]])
    rules$hm <- cand[Imp[cand] <= fence]; message("Tukey fence on worst-series score = ", round(fence, 2), ": ", length(rules$hm), " of ", length(cand), " better-than-baseline models kept")
  } else rules$hm <- cand[order(Imp[cand])][seq_len(min(length(cand), round(ENS_Q * length(ms))))]
  write.csv(data.frame(model = ms, NLL = unname(fin), implausibility = unname(Imp), kept = ms %in% rules$hm), file.path(OUT, "ensemble_implausibility_by_model.csv"), row.names = FALSE)
}
stopifnot(ENS_RULE %in% names(rules))
keep_m <- c("base", rules[[ENS_RULE]]); PA <- PA[keep_m]; nll_of <- nll_of[keep_m]
# ensemble weights: improvement over the baseline, w_i = NLL_baseline - NLL_i (GLUE-style: weight proportional to the gain over a benchmark; Akaike weights
# would put all the weight on the best model because the NLL differences are hundreds of units). ENS_WEIGHTS <- FALSE gives equal weights.
# Ensemble weights. "tempered": w_i ~ exp(-(NLL_i - NLL_min) / T), with the temperature T set so that the effective number of models (sum w)^2 / sum w^2 is ENS_ESS_FRAC of the models
# (0.5 = half of them); a tempered likelihood weight, so that good models count much more than poor ones without all the weight collapsing onto the best one (Akaike weights do).
# "improvement": w_i = NLL_baseline - NLL_i (GLUE-style, nearly equal weights). Weights are 0 for models worse than the baseline in that mode only.
temper_T <- function(nll, frac) uniroot(function(T) { w <- exp(-(nll - min(nll)) / T); sum(w)^2 / sum(w^2) - frac * length(nll) }, c(1e-3, 1e7))$root
WTS <- if(ENS_WEIGHTS && is.finite(nll_of[["base"]])) { nn <- nll_of[-1]
         w <- if(ENS_WEIGHT_MODE == "tempered") exp(-(nn - min(nn)) / temper_T(nn, ENS_ESS_FRAC)) else pmax(nll_of[["base"]] - nn, 0)
         message("weights '", ENS_WEIGHT_MODE, "': effective number of models = ", round(sum(w)^2 / sum(w^2), 1), " of ", length(w), if(ENS_WEIGHT_MODE == "tempered") paste0(" (T = ", round(temper_T(nn, ENS_ESS_FRAC), 1), ")") else "")
         w / sum(w) } else NULL
if(!is.null(WTS)) message("weighted mean: effective number of models = ", round(sum(WTS)^2 / sum(WTS^2), 1), " of ", length(WTS))
MED_LABEL <- if(!is.null(WTS)) "Ensemble mean" else if(ENS_RULE == "all") "Ensemble mean" else "Ensemble mean"
message("ensemble rule '", ENS_RULE, "': ", length(keep_m) - 1, " of ", nrow(runs), " final-generation models drawn")
write.csv(data.frame(model = names(nll_of)[-1], NLL = unname(nll_of[-1]), weight = if(is.null(WTS)) NA_real_ else unname(WTS)), file.path(OUT, "ensemble_members.csv"), row.names = FALSE)   # read by the gag-0 figure script

# panel label: series name, stanza(s) and region(s)
stanza_txt <- function(pcs) {
  pcs <- sort(unique(as.integer(pcs[!is.na(pcs)]))); if(length(pcs) == 0) return("")
  if(length(pcs) == 1) group_lab[pcs] else if(all(diff(pcs) == 1)) paste(group_lab[min(pcs)], "to", group_lab[max(pcs)]) else paste(group_lab[pcs], collapse = ", ")
}
region_txt <- function(j) {
  rg <- if("Regions" %in% names(th)) th$Regions[[j]] else integer(0)
  if(length(rg) == 0 && !is.na(th$Region[j])) rg <- as.integer(th$Region[j])
  if(length(rg) == 0 || all(is.na(rg)) || any(rg == 0L)) "WFS" else paste("region", paste(rg, collapse = ", "))
}
meta <- do.call(rbind, lapply(seq_along(fit_rows), function(k) {
  j <- fit_rows[k]
  pcs <- if("Poolcodes" %in% names(th)) th$Poolcodes[[j]] else integer(0); if(length(pcs) == 0) pcs <- as.integer(th$Poolcode[j])
  data.frame(k = k, series = th$Title[j], type = as.integer(th$Type[j]), stanza = stanza_txt(pcs), first_pool = min(pcs, na.rm = TRUE), n_pool = length(unique(pcs)),
             region = region_txt(j), stringsAsFactors = FALSE)
}))
meta$panel <- paste0(meta$series, "\n", meta$stanza, "\n", meta$region)
meta$species <- ifelse(grepl("^GAG", meta$series), "gag", ifelse(grepl("^RED", meta$series), "red grouper", "other groups"))
meta$var <- ifelse(meta$type %in% c(0, 1), "biomass", ifelse(meta$type %in% c(6, 61), "catch", "F"))

# long table of predictions for the series k
long_for <- function(ks) {
  do.call(rbind, lapply(ks, function(k) {
    pn <- meta$panel[meta$k == k]
    do.call(rbind, lapply(names(PA), function(m) data.frame(panel = pn, year = obs_yrs, model = m, pred = PA[[m]][, k], nll = nll_of[[m]], stringsAsFactors = FALSE)))
  }))
}
obs_for <- function(ks) do.call(rbind, lapply(ks, function(k) data.frame(panel = meta$panel[meta$k == k], year = obs_yrs, obs = OBS[, k])))[!is.na(unlist(lapply(ks, function(k) OBS[, k]))), ]

has_obs <- function(ks) ks[vapply(ks, function(k) any(!is.na(OBS[, k])), logical(1))]   # only series with observed data get a facet
make_fig <- function(ks, file, ylab, ncol = NCOL_PANELS, pw = 3.4, ph = 2.6, compact = FALSE) {   # compact: smaller text and tighter panels (A4 landscape figure)
  ks <- has_obs(ks)
  if(length(ks) == 0) return(invisible(NULL))
  ks <- ks[order(meta$first_pool[match(ks, meta$k)], meta$series[match(ks, meta$k)])]
  d <- long_for(ks); o <- obs_for(ks)
  # keep the axis readable: cap every prediction at 1.5 x the largest observation of its panel (the worst models can be far off scale)
  ymax <- tapply(o$obs, o$panel, max, na.rm = TRUE); cap <- ymax[d$panel] * 1.5; d$pred_all <- d$pred; d$pred[DISPLAY_CAP & is.finite(cap) & d$pred > cap] <- NA   # off-scale values are dropped (not clipped, which would draw flat segments)
  d$panel <- factor(d$panel, levels = meta$panel[match(ks, meta$k)]); o$panel <- factor(o$panel, levels = levels(d$panel))
  nr <- ceiling(length(ks) / ncol); H <- ph * nr + (if(compact) 0.9 else 1.0); W <- pw * ncol + (if(compact) 1.1 else 1.2)
  pp <- plot_by_panel(d, o, nll_of[-1], ncol = ncol, ylab = ylab, fig_height = H, label_size = if(compact) 2.1 else 2.6)
  if(compact) pp <- pp + theme(axis.text = element_text(size = 6.5, colour = "black"), axis.title = element_text(size = 8), panel.spacing = unit(3, "pt"), plot.margin = margin(2, 2, 0, 2))
  assemble(pp, file, W, H)
  message("saved ", file, " (", length(ks), " series)")
}

#1. fits by data series: species x variable-----------------------------------------------------
ylabs <- c(biomass = "Biomass (scale of the data series)", catch = "Catch (scale of the data series)", F = "Fishing mortality (1/year)")
for(sp in unique(meta$species)) for(v in c("biomass", "catch", "F")) {
  ks <- meta$k[meta$species == sp & meta$var == v]
  make_fig(ks, paste0("Fig_fits_by_series_", gsub(" ", "_", sp), "_", v, ENS_SUF, ".png"), ylabs[[v]])
}

#1b. gag and red grouper together: one facet per fitted biomass series (all species in one figure)
make_fig(meta$k[meta$var == "biomass" & meta$species %in% c("gag", "red grouper")], paste0("Fig_fits_by_series_gag_and_red_grouper_biomass", ENS_SUF, ".png"), ylabs[["biomass"]], ncol = 6, pw = 1.75, ph = 1.45, compact = TRUE)   # 6 columns, fits an A4 landscape page

#2. adult gag series, no map---------------------------------------------------------------------
ks_ad <- meta$k[meta$species == "gag" & meta$var == "biomass" & !grepl("AGE0", meta$series)]
make_fig(ks_ad, paste0("Fig_fits_by_series_gag_biomass_adults", ENS_SUF, ".png"), ylabs[["biomass"]])

#shared helpers for the model-output folders (baseline + the 370 members)-------------------------
member_dir <- function(cmd) {
  key <- sub("^(run_g[0-9]+_i[0-9]+).*", "\\1", basename(dirname(gsub("\\\\", "/", cmd))))
  list.files(file.path(RUN, "output/gen30_small"), pattern = paste0("^", key), full.names = TRUE)[1]
}
dirs <- c(base = file.path(RUN, "output/run_base"), setNames(vapply(runs$cmd_file, member_dir, character(1)), paste0("m", seq_len(nrow(runs)))))
read_bio <- function(d, region = 0) {   # annual mean biomass of every group in one region of the model output (Year 1 = 1985)
  L <- readLines(file.path(d, paste0("Ecospace_Annual_Average_Region_", region, "_Biomass.csv"))); k <- grep("^Year,", L)[1]
  x <- read.csv(text = L[k:length(L)], check.names = FALSE)
  data.frame(year = 1984 + x$Year, stack(x[, -1, drop = FALSE]), stringsAsFactors = FALSE)
}

#3. supplement: biomass of ALL groups, coloured by NLL, no observations--------------------------
if(MAKE_SUPPLEMENT_ALL_GROUPS) {
  B <- do.call(rbind, lapply(names(PA), function(m) { b <- tryCatch(read_bio(dirs[[m]]), error = function(e) NULL); if(is.null(b)) return(NULL); b$model <- m; b }))
  names(B)[names(B) == "values"] <- "pred"; B$panel <- as.character(B$ind); B$nll <- nll_of[B$model]
  B$panel <- factor(B$panel, levels = unique(as.character(B$ind)))
  # cap each panel at 1.5 x the largest value of the baseline and the best model so that the worst models do not set the scale
  ref <- tapply(B$pred[B$model %in% c("base", "m1")], B$panel[B$model %in% c("base", "m1")], max, na.rm = TRUE)
  B$pred_all <- B$pred; cap <- 1.5 * ref[as.character(B$panel)]; B$pred[DISPLAY_CAP & is.finite(cap) & B$pred > cap] <- NA   # dropped, not clipped
  nr <- ceiling(nlevels(B$panel) / 5); H <- 2.1 * nr + 1.0
  assemble(plot_by_panel(B, NULL, nll_of[-1], ncol = 5, ylab = "Biomass (t/km\u00b2)", fig_height = H, label_size = 3.1), paste0("Fig_S_all_group_biomass_by_NLL", ENS_SUF, ".png"), 15, H)
  message("saved Fig_S_all_group_biomass_by_NLL.png (", nlevels(B$panel), " groups)")
}

#4. adult gag by region: one facet per region of the model output, no map, no observations-----------------
# (the observed adult series are relative indices rescaled by q, so they are not drawn on the absolute regional biomass; the title of a
#  region lists the adult series that are matched to it. Region 0 = the whole modelled domain.)
if(MAKE_REGION_ADULTS) {
  regs <- 0:16; GRP <- "gag 5+"
  series_in <- function(r) {            # adult series matched to region r (Region 0 series are matched to the domain total)
    ks <- ks_ad[vapply(ks_ad, function(k) { rg <- if("Regions" %in% names(th)) th$Regions[[fit_rows[k]]] else integer(0)
                                             if(length(rg) == 0 && !is.na(th$Region[fit_rows[k]])) rg <- as.integer(th$Region[fit_rows[k]])
                                             if(r == 0) (length(rg) == 0 || any(rg == 0L) || all(is.na(rg))) else r %in% rg }, logical(1))]
    if(length(ks) == 0) "" else paste0("\n", paste(meta$series[match(ks, meta$k)], collapse = "\n"))
  }
  R <- do.call(rbind, lapply(regs, function(r) do.call(rbind, lapply(names(PA), function(m) {
    b <- tryCatch(read_bio(dirs[[m]], r), error = function(e) NULL); if(is.null(b)) return(NULL)
    b <- b[b$ind == GRP, ]; data.frame(panel = paste0(if(r == 0) "WFS" else paste("Region", r), series_in(r)),
                                       year = b$year, model = m, pred = b$values, nll = nll_of[[m]], reg = r, stringsAsFactors = FALSE) }))))
  R$panel <- factor(R$panel, levels = unique(R$panel[order(R$reg)]))
  ref <- tapply(R$pred[R$model %in% c("base", "m1")], R$panel[R$model %in% c("base", "m1")], max, na.rm = TRUE)
  R$pred_all <- R$pred; cap <- 1.5 * ref[as.character(R$panel)]; R$pred[DISPLAY_CAP & is.finite(cap) & R$pred > cap] <- NA
  NC <- 5; nr <- ceiling(nlevels(R$panel) / NC); H <- 2.3 * nr + 1.0
  assemble(plot_by_panel(R, NULL, nll_of[-1], ncol = NC, ylab = "Adult gag biomass (t/km\u00b2)", fig_height = H, label_size = 2.9),
           paste0("Fig_fits_gag_adults_by_region", ENS_SUF, ".png"), 15, H)
  message("saved Fig_fits_gag_adults_by_region.png (", nlevels(R$panel), " regions)")
}

#5. adult gag series by REGION: map (same style as the age-0 region figure) + one facet per observed data series----------------------------------
# Regional series (not Region 0, not the age-0 indices) and the whole-domain GAG_age*_biomass series (gag 1 to 5+), each as a facet with its observations
# (all stanzas of the series summed, as in the objective). Lines = selected models coloured by NLL (plasma, as in the age-0 figure), dashed black = baseline,
# dashed teal = best, solid grey = weighted mean of the selected models. Predictions above 2 x the largest observation are dropped (not clipped).
# A second version, ..._by_stanza.png, has one prediction-only panel per stanza after each series (same regions, same rescaling of each model).
if(MAKE_REGIONAL_ADULTS_MAP) {
  suppressMessages({ library(data.table); library(patchwork) }); source(file.path(REPO_DIR, "st_calibration_functions.R"))
  ks_reg <- meta$k[meta$var == "biomass" & meta$region != "WFS" & !grepl("AGE0", meta$series)]
  ks_dom <- meta$k[meta$var == "biomass" & grepl("^GAG_age[0-9]+_biomass$", meta$series) & meta$first_pool >= 5]
  ks_reg <- ks_reg[order(meta$first_pool[match(ks_reg, meta$k)], meta$series[match(ks_reg, meta$k)])]
  ks_dom <- ks_dom[order(meta$first_pool[match(ks_dom, meta$k)])]
  if(length(ks_reg) > 0) {
    reg_of <- function(k) { j <- fit_rows[k]; r <- if("Regions" %in% names(th)) th$Regions[[j]] else integer(0)
                            if(length(r) == 0) r <- as.integer(th$Region[j]); as.integer(r[!is.na(r)]) }
    pool_of <- function(k) { j <- fit_rows[k]; pcs <- if("Poolcodes" %in% names(th)) th$Poolcodes[[j]] else integer(0)
                             if(length(pcs) == 0) pcs <- as.integer(th$Poolcode[j]); sort(unique(as.integer(pcs[!is.na(pcs)]))) }
    ks_reg <- has_obs(ks_reg); ks_dom <- has_obs(ks_dom); all_k <- c(ks_reg, ks_dom)
    fit_lim <- .nll_limits(nll_of[-1], NLL_COL_QUANTILE); csc <- .nll_scale(fit_lim, "plasma")      # same colour scale as the age-0 region figure
    FIG_W <- 6.3; BS <- 9; SC <- BS / 10   # figure drawn at its printed size (width in inches, text about 8 to 9 pt), so it can be placed at 100% in an A4 document (usable width about 6.3 in portrait: use FIG_W <- 6.3)
    bar <- .nll_bar_plot(fit_lim, "plasma", base_size = BS, title_size = BS * 1.05, axis_title_size = BS, axis_text_size = BS * 0.8, border_colour = "grey20")
    D <- long_for(all_k); O <- obs_for(all_k)
    ymx <- tapply(O$obs, O$panel, max, na.rm = TRUE); D$pred_all <- D$pred   # no display cap here: the models drawn are those better than the baseline
    panel_plot <- function(d, o, pn, ylab, xlab) {
      dd <- d[d$panel == pn, ]; dd$panel <- factor(dd$panel, levels = pn)
      oo <- NULL; if(!is.null(o)) { oo <- o[o$panel == pn, ]; if(nrow(oo) == 0) oo <- NULL else oo$panel <- factor(oo$panel, levels = pn) }
      pt <- strsplit(pn, "\n")[[1]]
      rtxt <- if(grepl("^region", pt[3])) paste(lab_of[as.character(as.integer(strsplit(sub("^region ", "", pt[3]), ", ")[[1]]))], collapse = ", ") else "WFS"   # region names, not numbers; whole domain = WFS
      kk <- meta$k[match(pn, meta$panel)]; stz <- group_lab[pool_of(kk)]; stz <- paste(c(stz[1], sub("^gag ", "", stz[-1])), collapse = ", ")   # stanzas of the series: "gag 1, 2, 3, 4, 5+"
      wrap_us <- function(x, w = 21) { pr <- strsplit(x, "_")[[1]]; ln <- character(); cur <- ""; for(q in pr) { cd <- if(cur == "") q else paste0(cur, "_", q); if(nchar(cd) > w && cur != "") { ln <- c(ln, paste0(cur, "_")); cur <- q } else cur <- cd }; paste(c(ln, cur), collapse = "\n") }
      nm <- pt[1]; if(grepl("^GAG_age[0-9]+_biomass$", nm)) { a <- as.integer(gsub("\\D", "", nm)); nm <- paste0("GAG_age", if(a >= 6) "5+" else a - 1, "_biomass") }   # age labels of the model: age 2 = gag 1, ..., age 6 = 5+
      new_pn <- paste(wrap_us(nm), paste(strwrap(rtxt, 25), collapse = "\n"), sep = "\n")          # inside the panel: series name + regions (wrapped); on top: the stanzas
      dd$panel <- factor(new_pn, levels = new_pn); if(!is.null(oo)) oo$panel <- factor(new_pn, levels = new_pn)
      plot_by_panel(dd, oo, nll_of[-1], ncol = 1, ylab = ylab, fig_height = 4, label_size = 0.7 * BS / 2.845, colour_scale = csc, sc = SC, square_key = TRUE) +
        scale_x_continuous(breaks = c(1990, 2005, 2020), expand = c(0, 0)) + (if(ADULT_UNITS == "t") scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.25)), labels = .sci_label) else NULL) + labs(x = xlab, title = stz) + theme(panel.grid.minor = element_line(colour = "grey80", linetype = "dashed", linewidth = 0.25), legend.position = "none", aspect.ratio = 1, plot.title = element_text(face = "bold", size = BS * 1.05, colour = "black", margin = margin(0, 0, 1, 0)),
              plot.margin = margin(1, 3, 1, 1), axis.title.y = if(ylab == "") element_blank() else element_text(size = BS, face = "bold", margin = margin(0, 2, 0, 0)),
              axis.title.x = if(xlab == "") element_blank() else element_text(size = BS, face = "bold", margin = margin(2, 0, 0, 0)))   # minimal space around each panel
    }
    # map in the style of the age-0 region figure (region colours, land, regions of the series only)
    areas <- read.csv(file.path(REPO_DIR, "combined_regions_5min_attributes.csv"), stringsAsFactors = FALSE)
    rmask <- read_esri_ascii(file.path(REPO_DIR, "combined_regions_5min.asc"))
    used <- sort(unique(unlist(lapply(ks_reg, reg_of)))); used <- used[used > 0]
    rmask$value[!is.na(rmask$value) & rmask$value > 0 & !(rmask$value %in% used)] <- 0   # regions that are not used are drawn as unsampled water
    lab_of <- setNames(as.character(areas$NAME), as.character(areas$ID))
    # units of the adult figure: "t" = tonnes (density x area of the regions of the series; whole-domain series x all water cells, as in the age-0 figure), "t/km2" = density
    ADULT_UNITS <- "t"
    if(ADULT_UNITS == "t") {
      a_km2 <- setNames(areas$AREA_KM2, as.character(areas$ID)); dom_km2 <- sum(areas$AREA_KM2[areas$ID >= 0])
      # only the whole-domain series are densities (t/km2) and become tonnes; the regional series are survey indices and are left as drawn
      fac <- vapply(all_k, function(k) if(k %in% ks_dom) dom_km2 else 1, 1); names(fac) <- meta$panel[match(all_k, meta$k)]
      fD <- unname(fac[as.character(D$panel)]); fD[is.na(fD)] <- 1      # unmatched panel names: leave as drawn (never turn values into NA)
      fO <- unname(fac[as.character(O$panel)]); fO[is.na(fO)] <- 1
      message("panels matched to a conversion factor: ", sum(as.character(D$panel) %in% names(fac)), " of ", nrow(D), " rows")
      D$pred <- D$pred * fD; if("pred_all" %in% names(D)) D$pred_all <- D$pred_all * fD; O$obs <- O$obs * fO
      message("adult series converted to tonnes (area of the regions of each series, whole domain = ", round(dom_km2), " km2)")
    }
    ylab_adult <- if(ADULT_UNITS == "t") "Biomass (t)" else "Biomass (t/km\u00b2)"; ylab_reg <- ylab_adult   # same y title on every row (regional series are on the survey-index scale; see Methods)
    reg_levels <- sort(unique(lab_of[as.character(used)])); reg_cols <- .region_color_palette(reg_levels, "custom")
    reg_cols[reg_cols == "#FFFFB3"] <- "#E8A33D"
    ext_csv <- file.path(RUN, "output/run_base", "EcospaceMapBiomass-gag 0.csv")     # cells with predictions: the outline is the study area (West Florida Shelf), not the coast
    extm <- if(file.exists(ext_csv)) .extent_mask_from_map_csv(ext_csv) else NULL
    # footprints of the three surveys as transparent layers: where they overlap in space the colours add up. Cells are coded by the combination of surveys
    # that sampled them (13 = FWRI+PASC, 14 = FWRI+PC, 15 = PASC+PC, 16 = all three), so each footprint = its own region + the combined regions that include it
    rmask0 <- rmask   # original region codes (for the supplementary figure)
    foot_ids <- list(FWRI = c(10, 13, 14, 16), PASC = c(11, 13, 15, 16), PC = c(12, 14, 15, 16))
    foot <- do.call(rbind, lapply(names(foot_ids), function(nm) { m <- rmask[!is.na(rmask$value) & rmask$value %in% foot_ids[[nm]], , drop = FALSE]; if(nrow(m) > 0) { m$region_label <- nm; m } else NULL }))
    pm <- plot_region_map(rmask, areas, title = "Regions", palette = "custom", region_colors = reg_cols, extent_mask = extm,
                          region_order = lab_of[as.character(used)], show_land = TRUE, fixed_aspect = FALSE, base_size = BS, line_scale = 0.4) +
      guides(fill = "none") +
      theme(legend.position = "bottom", legend.background = element_rect(fill = NA, colour = NA), legend.key = element_rect(fill = NA, colour = NA),
            legend.key.size = grid::unit(0.3, "cm"), legend.text = element_text(size = BS * 0.8), legend.title = element_text(size = BS * 0.9), legend.margin = margin(0, 0, 0, 0),
            axis.text = element_text(size = BS * 0.8, colour = "black"), axis.title = element_text(size = BS, face = "bold"),
            plot.title = element_text(face = "bold", size = BS, margin = margin(b = 2)), panel.grid.minor = element_blank(), aspect.ratio = 1,
            plot.margin = margin(2, 2, 2, 2))
    # region legend as one row under the figure (saves the space under the map)
    reg_in_use <- intersect(lab_of[as.character(used)], names(reg_cols)); reg_in_use <- reg_in_use[!duplicated(reg_in_use)]
    rl_src <- ggplot(data.frame(x = 1, y = 1, region = factor(reg_in_use, levels = reg_in_use)), aes(x, y, fill = region)) + geom_tile() +
      scale_fill_manual(values = reg_cols[reg_in_use], name = NULL) + theme_void(base_size = BS) +
      theme(legend.position = "bottom", legend.text = element_text(size = BS * 0.85), legend.title = element_text(size = BS * 0.9), legend.key.size = grid::unit(0.3, "cm"), legend.key.spacing.x = grid::unit(0.25, "cm"), legend.key.spacing.y = grid::unit(0.05, "cm"),
            legend.margin = margin(0, 0, 0, 0)) + guides(fill = guide_legend(nrow = 4, title = NULL))
    rl_g <- ggplotGrob(rl_src); rl_i <- which(vapply(rl_g$grobs, function(x) inherits(x, "gtable") && x$name == "guide-box", logical(1)))
    region_leg <- if(length(rl_i) > 0) patchwork::wrap_elements(full = rl_g$grobs[[rl_i[1]]], clip = FALSE) else NULL
    # supplementary figure: every region of the adult series drawn on its own (cells of that code only) + the footprint of each survey, to check where they overlap
    if(MAKE_REGIONS_SEPARATE) {
    map1 <- function(m, title, ov = NULL) plot_region_map(m, areas, title = title, palette = "custom", region_colors = reg_cols, extent_mask = extm, region_order = lab_of[as.character(used)],
                                                          show_land = TRUE, fixed_aspect = FALSE, base_size = 14, overlay = ov, overlay_alpha = 0.8) +
      theme(legend.position = "none", aspect.ratio = 1, plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
    sp <- list()
    for(id in sort(used)) { m <- rmask0; m$value[!is.na(m$value) & m$value > 0 & m$value != id] <- 0
      sp[[length(sp) + 1]] <- map1(m, paste0(lab_of[as.character(id)], " (code ", id, ", ", sum(rmask0$value == id, na.rm = TRUE), " cells)")) }
    m0 <- rmask0; m0$value[!is.na(m0$value) & m0$value > 0] <- 0
    for(nm in names(foot_ids)) sp[[length(sp) + 1]] <- map1(m0, paste0("Footprint of ", nm, " (", sum(rmask0$value %in% foot_ids[[nm]], na.rm = TRUE), " cells)"), ov = foot[foot$region_label == nm, ])
    NCs <- 5; ggsave(file.path(OUT, "Fig_S_adult_series_regions_separately.png"), wrap_plots(sp, ncol = NCs), width = 4.2 * NCs, height = 4.3 * ceiling(length(sp) / NCs), dpi = 200, limitsize = FALSE)
    message("saved Fig_S_adult_series_regions_separately.png (", length(sp), " maps)")
    }
    finish <- function(grid, file, nr, ncp) {
      fig <- (grid | bar) + plot_layout(widths = c(ncp, 0.12)); u <- FIG_W / (ncp + 0.12); H <- u * nr * 1.0 - 0.1     # panels and the map in a 3 x 3 grid, NLL bar on the right
      # strip under the grid: region legend (two rows, no title) under the map in the bottom-left cell; line legend only under the two right-hand columns
      bottom <- (patchwork::plot_spacer() | region_leg | ref_legend(sc = SC, nrow = 3) | patchwork::plot_spacer()) + plot_layout(widths = c(0.12, 0.88, ncp - 1, 0.12))
      full <- fig / bottom + plot_layout(heights = c(H, 0.7))
      ggsave(file.path(OUT, file), full, width = FIG_W, height = H + 0.7, dpi = 300, limitsize = FALSE)
    }
    # version 1: one facet per observed data series
    pn_all <- meta$panel[match(all_k, meta$k)]; NC1 <- 3; nr1 <- ceiling(length(pn_all) / NC1)
    pl1 <- lapply(seq_along(pn_all), function(i) panel_plot(D, O, pn_all[i], if(i == 1) ylab_reg else if(i == 4) ylab_adult else "", if(i >= length(pn_all) - 1) "Year" else ""))   # map sits bottom-left, so y labels on panels 1 and 4, x labels on the last two
    n1 <- length(pl1); finish(wrap_plots(c(pl1[seq_len(n1 - NC1 + 1)], list(pm), pl1[(n1 - NC1 + 2):n1]), ncol = NC1), paste0("Fig_fits_regional_adult_series_with_map", ENS_SUF, ".png"), ceiling((n1 + 1) / NC1), NC1)   # the map takes the bottom-left cell, the last panels sit to its right
    message("saved Fig_fits_regional_adult_series_with_map.png (", length(ks_reg), " regional + ", length(ks_dom), " whole-domain series)")
    # version 2: + one panel per stanza after each series (no empty facets: shorter rows are padded with blank space)
    if(MAKE_STANZA_VARIANT) {
      areas_km2 <- setNames(areas$AREA_KM2, areas$ID)
      message("reading regional biomass of ", length(used), " regions x ", length(PA), " runs ...")
      RB <- lapply(used, function(r) lapply(setNames(names(PA), names(PA)), function(m) tryCatch(read_bio(dirs[[m]], r), error = function(e) NULL))); names(RB) <- used
      stanza_pred <- function(k, pc, m) { rr <- reg_of(k); rr <- rr[rr > 0]; w <- areas_km2[as.character(rr)]; nm <- group_lab[pc]
        v <- sapply(as.character(rr), function(r) { b <- RB[[r]][[m]]; if(is.null(b)) rep(NA_real_, length(obs_yrs)) else b$values[b$ind == nm][match(obs_yrs, b$year[b$ind == nm])] })
        as.numeric(v %*% w / sum(w)) }
      items <- list(); NCP <- max(vapply(ks_reg, function(k) length(pool_of(k)), 1L)) + 1
      pnl <- function(d, o, pn, first, last) panel_plot(d, o, pn, if(first) "Biomass (t/km\u00b2)" else "", if(last) "Year" else "")
      for(i in seq_along(ks_reg)) {
        k <- ks_reg[i]; pcs <- pool_of(k); p0 <- meta$panel[meta$k == k]; last <- i == length(ks_reg) && length(ks_dom) == 0
        fitp <- sapply(names(PA), function(m) PA[[m]][, k])
        raw <- lapply(names(PA), function(m) matrix(sapply(pcs, function(pc) stanza_pred(k, pc, m)), nrow = length(obs_yrs))); names(raw) <- names(PA)
        sc <- colSums(fitp, na.rm = TRUE) / sapply(names(PA), function(m) sum(raw[[m]], na.rm = TRUE))
        pn <- paste0(th$Title[fit_rows[k]], "\n", group_lab[pcs], "\n", meta$region[meta$k == k])
        ds <- do.call(rbind, lapply(seq_along(pcs), function(j) do.call(rbind, lapply(names(PA), function(m)
          data.frame(panel = pn[j], year = obs_yrs, model = m, pred = raw[[m]][, j] * sc[[m]], nll = nll_of[[m]], stringsAsFactors = FALSE)))))
        rf <- tapply(ds$pred[ds$model %in% c("base", "m1")], ds$panel[ds$model %in% c("base", "m1")], max, na.rm = TRUE); ds$pred_all <- ds$pred; cp <- 2 * rf[ds$panel]; ds$pred[DISPLAY_CAP & is.finite(cp) & ds$pred > cp] <- NA
        items[[length(items) + 1]] <- pnl(D, O, p0, TRUE, last)
        for(j in seq_along(pcs)) items[[length(items) + 1]] <- pnl(ds, NULL, pn[j], FALSE, last)
        for(j in seq_len(NCP - 1 - length(pcs))) items[[length(items) + 1]] <- plot_spacer()
      }
      for(j in seq_along(ks_dom)) items[[length(items) + 1]] <- pnl(D, O, meta$panel[meta$k == ks_dom[j]], j == 1, j > length(ks_dom) - NCP)
      finish(wrap_plots(items, ncol = NCP), paste0("Fig_fits_regional_adult_series_with_map_by_stanza", ENS_SUF, ".png"), length(ks_reg) + ceiling(length(ks_dom) / NCP), NCP)
      message("saved Fig_fits_regional_adult_series_with_map_by_stanza.png")
    }
  }
}
message("Done. Figures are in ", OUT)

#6. supplement: the same fits by STANZA (functional group), with the observations of each group; same ensemble members and weights as above-----------------------
if(MAKE_STANZA_FACETS) {
  suppressMessages({ library(data.table); library(patchwork) }); if(!exists("plot_ga_ensemble_faceted")) source(file.path(REPO_DIR, "st_calibration_functions.R"))
  BASE_RUN <- file.path(RUN, "output/run_base"); DATA_DIR <- file.path(RUN, "output/gen30_small")
  ga_runs <- resolve_run_dirs(read_ga_runs(file.path(RUN, "results", paste0("final_ga_runs_", LABEL, ".csv"))), gen_dir = DATA_DIR)
  obs_s <- read_ewe_timeseries(file.path(RUN, "inputs/ts_mice_v5_discards_ecospace_regions_sedar105.csv"))
  sel <- ga_runs[round(ga_runs$fitness, 6) %in% round(nll_of[-1], 6), , drop = FALSE]; ne <- sum(sel$exists)
  message("stanza figures: ", ne, " models; weights = improvement over the baseline NLL (rule '", ENS_RULE, "')")
  sel$ens_weight <- pmax(nll_of[["base"]] - sel$fitness, 0)   # same weights as the by-series figures: NLL of the baseline minus NLL of the model (no temperature)
  common <- list(obs = obs_s, ga_runs = sel, init_run_dir = BASE_RUN, species_patterns = c("gag", "red grouper"), ens_mode = "quantile", keep_fitness_quantile = 1, top_n = nrow(sel), use_ens_weight = TRUE,
                 max_candidates = 1000, palette = "plasma", alpha = 0.55, line_width = 0.3, show_mean = TRUE, ylim_from_obs = FALSE,
                 text_scale = 1.4, plots_dir = OUT, file_tag = if(ENS_RULE == "all") "all_models" else "filtered_models")
  do.call(plot_ga_ensemble_faceted, c(common, list(vars = "Biomass", combine_species = TRUE, width = 10, height = 13.5, file_suffix = "_by_stanza_both")))   # gag + red grouper biomass in one figure
  do.call(plot_ga_ensemble_faceted, c(common, list(vars = "Catch", combine_species = TRUE, width = 10, height = 13.5, file_suffix = "_by_stanza_both")))     # supplement: gag + red grouper catch, same format as the biomass figure
  do.call(plot_ga_ensemble_faceted, c(common, list(vars = "F", combine_species = TRUE, width = 10, height = 13.5, file_suffix = "_by_stanza_both")))         # supplement: gag + red grouper fishing mortality
  do.call(plot_ga_ensemble_faceted, c(common, list(vars = c("Biomass", "Catch", "F"), file_suffix = "_by_stanza")))                                           # per species: biomass, catch, F
}
