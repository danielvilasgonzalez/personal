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
if(!exists("RUN"))      RUN      <- Sys.getenv("EWE_RUN",  "/Users/daniel/Work/ST_calibration/phase6_ga01")
if(!exists("LABEL"))    LABEL    <- "ga01"
if(!exists("REPO_DIR")) REPO_DIR <- Sys.getenv("EWE_REPO", "/Users/daniel/Documents/GitHub/personal/EwE_ST_calibration")
if(!exists("R4_DIR"))   R4_DIR   <- Sys.getenv("EWE_R4",   "/Users/daniel/Documents/GitHub/R4EwE")
NCOL_PANELS <- 3          # panels per row in the by-series figures (3, as in the biomass figures by stanza)
NLL_COL_QUANTILE <- 0.95  # colour scale of the NLL is capped at this quantile of the final-generation NLL
MAKE_SUPPLEMENT_ALL_GROUPS <- TRUE   # reads 371 small csv files (about a minute)
MAKE_REGIONAL_ADULTS_MAP <- TRUE     # regional adult series + map of the regions (fast)
MAKE_REGION_ADULTS <- TRUE           # adult gag, one facet per region (17 x 371 small csv files, a few minutes)

suppressPackageStartupMessages(library(ggplot2))
OUT <- file.path(RUN, "plots_R", "ts"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
COL_BEST <- "#0072B2"

#plotting functions (same look as the faceted biomass figures: dashed grey grid, bold titles, plasma NLL colour bar on the right,
#baseline / best model / median legend at the bottom)------------------------------------------
COL_BEST <- "#20B2AA"   # best model, as in the other ensemble figures
nll_scale <- function(nll, bar_height) {
  lims <- c(min(nll, na.rm = TRUE), as.numeric(quantile(nll, NLL_COL_QUANTILE, na.rm = TRUE)))
  scale_colour_viridis_c(option = "plasma", direction = -1, limits = lims, oob = scales::squish, name = "NLL",
                         breaks = seq(lims[1], lims[2], length.out = 4), labels = function(x) format(round(x), big.mark = ""),
                         guide = guide_colourbar(barheight = grid::unit(bar_height, "in"), barwidth = grid::unit(0.55, "cm"),
                                                 ticks.colour = "grey20", title.theme = element_text(size = 12, face = "bold"),
                                                 label.theme = element_text(size = 9)))
}
ref_legend <- function(median_label = "Median of the final population") {
  df <- expand.grid(x = c(1, 2), line = c("Baseline model", "Best model", median_label), stringsAsFactors = FALSE); df$y <- 1
  cols <- c("Baseline model" = "black", "Best model" = COL_BEST); cols[median_label] <- "grey30"
  lts <- c("Baseline model" = "22", "Best model" = "22"); lts[median_label] <- "solid"
  th_leg <- theme_void() + theme(legend.position = "bottom", legend.text = element_text(size = 10), legend.margin = margin(0, 0, 0, 0),
                                 legend.key.width = grid::unit(1.6, "cm"))
  if(utils::packageVersion("ggplot2") >= "3.5.0") th_leg <- th_leg + theme(legend.key.spacing.x = grid::unit(0.8, "cm"))
  src <- ggplot(df, aes(x, y, colour = line, linetype = line)) + geom_line(linewidth = 0.85) +
    scale_colour_manual(values = cols, name = NULL, breaks = names(cols)) + scale_linetype_manual(values = lts, name = NULL, breaks = names(cols)) +
    th_leg + guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1.5)), linetype = guide_legend(nrow = 1))
  g <- ggplotGrob(src); gi <- which(vapply(g$grobs, function(x) inherits(x, "gtable") && x$name == "guide-box", logical(1)))
  patchwork::wrap_elements(full = g$grobs[[gi[1]]], clip = FALSE)
}

# d: long data frame with columns panel, year, model ("base", "m1" = best, "m2", ...), pred, nll ; obs: panel, year, obs (or NULL)
plot_by_panel <- function(d, obs = NULL, nll, ncol = 3, ylab = "", fig_height = 8, median_line = TRUE, label_size = 2.6) {
  d <- d[order(-d$nll), ]                                  # worst first, so the best models are drawn on top
  mem <- d[d$model != "base", ]
  med <- aggregate(pred ~ panel + year, data = mem, FUN = median)
  p <- ggplot() +
    geom_line(data = mem[mem$model != "m1", ], aes(year, pred, group = model, colour = nll), linewidth = 0.3, alpha = 0.7)
  if(median_line) p <- p + geom_line(data = med, aes(year, pred), colour = "grey30", linewidth = 0.85)
  p <- p + geom_line(data = d[d$model == "base", ], aes(year, pred), colour = "black", linewidth = 0.85, linetype = "22") +
    geom_line(data = d[d$model == "m1", ], aes(year, pred), colour = COL_BEST, linewidth = 0.85, linetype = "22")
  if(!is.null(obs)) p <- p + geom_point(data = obs, aes(year, obs), shape = 21, fill = "white", colour = "black", size = 2.0, stroke = 0.8)
  lab <- data.frame(panel = levels(d$panel), label = ifelse(grepl("^\\.pad", levels(d$panel)), "", levels(d$panel)), stringsAsFactors = FALSE); lab$panel <- factor(lab$panel, levels = levels(d$panel))
  p <- p + geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), hjust = -0.03, vjust = 1.2, size = label_size, fontface = "bold", lineheight = 0.95) +
    facet_wrap(~ panel, ncol = ncol, scales = "free_y", drop = FALSE) + nll_scale(nll, bar_height = 0.8 * fig_height) +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.25))) +
    labs(x = "Year", y = ylab) +
    theme_bw(base_size = 10) +
    theme(panel.grid.major = element_line(colour = scales::alpha("grey25", 0.35), linetype = "dashed", linewidth = 0.2),
          panel.grid.minor = element_blank(), strip.background = element_blank(), strip.text = element_blank(),
          axis.title = element_text(size = 11), axis.text = element_text(size = 9), legend.position = "right")
  if(!median_line) return(p)
  p
}
assemble <- function(p, file, width, height) {
  full <- p / ref_legend() + patchwork::plot_layout(heights = c(1, 0.045))
  ggsave(file.path(OUT, file), full, width = width, height = height, dpi = 200, limitsize = FALSE)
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
nll_of["base"] <- if(is.finite(base_nll)) base_nll else NA_real_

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

# panel label: series name, stanza(s) and region(s)
stanza_txt <- function(pcs) {
  pcs <- sort(unique(as.integer(pcs[!is.na(pcs)]))); if(length(pcs) == 0) return("")
  if(length(pcs) == 1) group_lab[pcs] else if(all(diff(pcs) == 1)) paste(group_lab[min(pcs)], "to", group_lab[max(pcs)]) else paste(group_lab[pcs], collapse = ", ")
}
region_txt <- function(j) {
  rg <- if("Regions" %in% names(th)) th$Regions[[j]] else integer(0)
  if(length(rg) == 0 && !is.na(th$Region[j])) rg <- as.integer(th$Region[j])
  if(length(rg) == 0 || all(is.na(rg)) || any(rg == 0L)) "whole domain (Region 0)" else paste("region", paste(rg, collapse = ", "))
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

make_fig <- function(ks, file, ylab) {
  if(length(ks) == 0) return(invisible(NULL))
  ks <- ks[order(meta$first_pool[match(ks, meta$k)], meta$series[match(ks, meta$k)])]
  d <- long_for(ks); o <- obs_for(ks)
  # keep the axis readable: cap every prediction at 1.5 x the largest observation of its panel (the worst models can be far off scale)
  ymax <- tapply(o$obs, o$panel, max, na.rm = TRUE); cap <- ymax[d$panel] * 1.5; d$pred <- ifelse(is.finite(cap), pmin(d$pred, cap), d$pred)
  d$panel <- factor(d$panel, levels = meta$panel[match(ks, meta$k)]); o$panel <- factor(o$panel, levels = levels(d$panel))
  nr <- ceiling(length(ks) / NCOL_PANELS); H <- 2.6 * nr + 1.0; W <- 3.4 * NCOL_PANELS + 1.2
  assemble(plot_by_panel(d, o, nll_of[-1], ncol = NCOL_PANELS, ylab = ylab, fig_height = H), file, W, H)
  message("saved ", file, " (", length(ks), " series)")
}

#1. fits by data series: species x variable-----------------------------------------------------
ylabs <- c(biomass = "Biomass (scale of the data series)", catch = "Catch (scale of the data series)", F = "Fishing mortality (1/year)")
for(sp in unique(meta$species)) for(v in c("biomass", "catch", "F")) {
  ks <- meta$k[meta$species == sp & meta$var == v]
  make_fig(ks, paste0("Fig_fits_by_series_", gsub(" ", "_", sp), "_", v, ".png"), ylabs[[v]])
}

#2. adult gag series, no map---------------------------------------------------------------------
ks_ad <- meta$k[meta$species == "gag" & meta$var == "biomass" & !grepl("AGE0", meta$series)]
make_fig(ks_ad, "Fig_fits_by_series_gag_biomass_adults.png", ylabs[["biomass"]])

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
  B <- do.call(rbind, lapply(names(dirs), function(m) { b <- tryCatch(read_bio(dirs[[m]]), error = function(e) NULL); if(is.null(b)) return(NULL); b$model <- m; b }))
  names(B)[names(B) == "values"] <- "pred"; B$panel <- as.character(B$ind); B$nll <- nll_of[B$model]
  B$panel <- factor(B$panel, levels = unique(as.character(B$ind)))
  # cap each panel at 1.5 x the largest value of the baseline and the best model so that the worst models do not set the scale
  ref <- tapply(B$pred[B$model %in% c("base", "m1")], B$panel[B$model %in% c("base", "m1")], max, na.rm = TRUE)
  B$pred <- pmin(B$pred, 1.5 * ref[as.character(B$panel)])
  nr <- ceiling(nlevels(B$panel) / 5); H <- 2.1 * nr + 1.0
  assemble(plot_by_panel(B, NULL, nll_of[-1], ncol = 5, ylab = "Biomass (t/km\u00b2)", fig_height = H, label_size = 3.1), "Fig_S_all_group_biomass_by_NLL.png", 15, H)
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
  R <- do.call(rbind, lapply(regs, function(r) do.call(rbind, lapply(names(dirs), function(m) {
    b <- tryCatch(read_bio(dirs[[m]], r), error = function(e) NULL); if(is.null(b)) return(NULL)
    b <- b[b$ind == GRP, ]; data.frame(panel = paste0(if(r == 0) "Whole domain (Region 0)" else paste("Region", r), series_in(r)),
                                       year = b$year, model = m, pred = b$values, nll = nll_of[[m]], reg = r, stringsAsFactors = FALSE) }))))
  R$panel <- factor(R$panel, levels = unique(R$panel[order(R$reg)]))
  ref <- tapply(R$pred[R$model %in% c("base", "m1")], R$panel[R$model %in% c("base", "m1")], max, na.rm = TRUE)
  R$pred <- pmin(R$pred, 1.5 * ref[as.character(R$panel)])
  NC <- 5; nr <- ceiling(nlevels(R$panel) / NC); H <- 2.3 * nr + 1.0
  assemble(plot_by_panel(R, NULL, nll_of[-1], ncol = NC, ylab = "Adult gag biomass (t/km\u00b2)", fig_height = H, label_size = 2.9),
           "Fig_fits_gag_adults_by_region.png", 15, H)
  message("saved Fig_fits_gag_adults_by_region.png (", nlevels(R$panel), " regions)")
}

#5. adult series that cover only PART of the domain (regional series, not Region 0, not the age-0 indices) + a map of the regions---------
# One panel per series (title = series, stanza, regions). The map shows the region IDs of the model (ID 0 = unsampled water, grey = land) so that the
# regions of each series can be checked; the regions of a series are the IDs listed in its title (regions overlap: 13 = 10+11, 14 = 10+12, 15 = 11+12, 16 = 10+11+12).
if(MAKE_REGIONAL_ADULTS_MAP) {
  ks_reg <- meta$k[meta$var == "biomass" & meta$region != "whole domain (Region 0)" & !grepl("AGE0", meta$series)]
  if(length(ks_reg) > 0) {
    ks_reg <- ks_reg[order(meta$first_pool[match(ks_reg, meta$k)], meta$series[match(ks_reg, meta$k)])]
    # one row per series: first column = the fit to the observations (all stanzas of the series summed, as in the objective), then ONE PANEL PER STANZA
    # (prediction only: the observations are indices of the sum, so they are not drawn on a single stanza). Stanza panels use the same regions
    # (area-weighted) and the same rescaling factor of each model as the first column (factor = fitted prediction / raw summed biomass).
    areas <- read.csv(file.path(REPO_DIR, "combined_regions_5min_attributes.csv")); area_of <- setNames(areas$AREA_KM2, areas$ID)
    reg_of <- function(k) { j <- fit_rows[k]; r <- if("Regions" %in% names(th)) th$Regions[[j]] else integer(0)
                            if(length(r) == 0) r <- as.integer(th$Region[j]); as.integer(r[!is.na(r)]) }
    pool_of <- function(k) { j <- fit_rows[k]; pcs <- if("Poolcodes" %in% names(th)) th$Poolcodes[[j]] else integer(0)
                             if(length(pcs) == 0) pcs <- as.integer(th$Poolcode[j]); sort(unique(as.integer(pcs[!is.na(pcs)]))) }
    used_r <- sort(unique(unlist(lapply(ks_reg, reg_of)))); used_r <- used_r[used_r > 0]
    message("reading regional biomass of ", length(used_r), " regions x ", length(dirs), " runs ...")
    RB <- lapply(used_r, function(r) lapply(dirs, function(dd) tryCatch(read_bio(dd, r), error = function(e) NULL))); names(RB) <- used_r
    stanza_pred <- function(k, pc, m) {       # area-weighted biomass of one stanza over the regions of series k, model m (all years)
      rr <- reg_of(k); rr <- rr[rr > 0]; w <- area_of[as.character(rr)]; nm <- group_lab[pc]
      v <- sapply(as.character(rr), function(r) { b <- RB[[r]][[m]]; if(is.null(b)) rep(NA_real_, length(obs_yrs)) else b$values[b$ind == nm][match(obs_yrs, b$year[b$ind == nm])] })
      as.numeric(v %*% w / sum(w))
    }
    NCP <- max(vapply(ks_reg, function(k) length(pool_of(k)), 1L)) + 1
    D <- list(); O <- list(); lv <- character(0)
    for(k in ks_reg) {
      pcs <- pool_of(k); p0 <- meta$panel[meta$k == k]
      fitp <- sapply(names(PA), function(m) PA[[m]][, k])                         # fitted (rescaled) prediction, years x models
      raw <- lapply(names(PA), function(m) sapply(pcs, function(pc) stanza_pred(k, pc, m))); names(raw) <- names(PA)
      rawsum <- sapply(names(PA), function(m) rowSums(matrix(raw[[m]], nrow = length(obs_yrs))))
      sc <- colSums(fitp, na.rm = TRUE) / colSums(rawsum, na.rm = TRUE)            # rescaling factor of each model
      pn <- c(p0, paste0(th$Title[fit_rows[k]], "\n", group_lab[pcs], "\n", meta$region[meta$k == k])); lv <- c(lv, pn, if(length(pn) < NCP) paste0(".pad", k, "_", seq_len(NCP - length(pn))) else character(0))   # pads keep one series per row
      D[[length(D) + 1]] <- do.call(rbind, lapply(names(PA), function(m) data.frame(panel = p0, year = obs_yrs, model = m, pred = fitp[, m], nll = nll_of[[m]], stringsAsFactors = FALSE)))
      for(i in seq_along(pcs)) D[[length(D) + 1]] <- do.call(rbind, lapply(names(PA), function(m)
        data.frame(panel = pn[i + 1], year = obs_yrs, model = m, pred = matrix(raw[[m]], nrow = length(obs_yrs))[, i] * sc[[m]], nll = nll_of[[m]], stringsAsFactors = FALSE)))
    }
    d <- do.call(rbind, D); o <- obs_for(ks_reg)
    d$panel <- factor(d$panel, levels = lv); o$panel <- factor(o$panel, levels = lv)
    ymax <- tapply(o$obs, o$panel, max, na.rm = TRUE)
    ref <- tapply(d$pred[d$model %in% c("base", "m1")], d$panel[d$model %in% c("base", "m1")], max, na.rm = TRUE)   # cap: 1.5 x obs max (fit panels) or 1.5 x base/best max (stanza panels)
    capv <- ifelse(is.finite(ymax[levels(d$panel)]), ymax[levels(d$panel)], ref[levels(d$panel)]); names(capv) <- levels(d$panel)
    d$pred <- pmin(d$pred, 1.5 * capv[as.character(d$panel)])
    # map of the regions (reads the ascii grid of the repository)
    src <- parse(file.path(REPO_DIR, "st_calibration_functions.R"))
    for(e in src) if(is.call(e) && identical(as.character(e[[1]]), "<-") && identical(as.character(e[[2]]), "read_esri_ascii")) eval(e)
    rg <- read_esri_ascii(file.path(REPO_DIR, "combined_regions_5min.asc"))
    rg$land <- is.na(rg$value) | rg$value < 0
    rg$id <- ifelse(rg$land, NA, rg$value)
    used <- sort(unique(unlist(lapply(ks_reg, function(k) { j <- fit_rows[k]; r <- if("Regions" %in% names(th)) th$Regions[[j]] else integer(0)
                                                            if(length(r) == 0) r <- as.integer(th$Region[j]); as.integer(r) }))))
    used <- used[!is.na(used) & used > 0]                 # only the regions that appear in the panel titles
    rg$id[!is.na(rg$id) & !(rg$id %in% used)] <- 0        # every other region is drawn as plain water
    ids <- used
    cen <- aggregate(cbind(lon, lat) ~ id, data = rg[!is.na(rg$id) & rg$id > 0, ], FUN = mean)
    pal <- setNames(scales::hue_pal(l = 70, c = 90)(length(ids)), ids)
    pm <- ggplot(rg[!rg$land, ], aes(lon, lat, fill = factor(ifelse(id > 0, id, NA), levels = ids))) +
      geom_tile(data = rg[rg$land, ], fill = "grey75", colour = NA) + geom_tile(colour = NA) +
      geom_text(data = cen, aes(lon, lat, label = id), inherit.aes = FALSE, size = 2.6, fontface = "bold") +
      scale_fill_manual(values = pal, na.value = "white", drop = FALSE, name = "Region ID", guide = guide_legend(ncol = 2, override.aes = list(colour = NA))) +
      coord_quickmap(expand = FALSE) + labs(x = NULL, y = NULL, title = "Regions used by the series (white = other water, grey = land)") +
      theme_bw(base_size = 9) + theme(panel.grid = element_blank(), plot.title = element_text(size = 9, face = "bold"), legend.position = "bottom",
                                      legend.key.size = grid::unit(0.35, "cm"), legend.text = element_text(size = 8))
    nr <- length(ks_reg); H <- max(2.6 * nr + 1.0, 5.5)
    pf <- plot_by_panel(d, o, nll_of[-1], ncol = NCP, ylab = ylabs[["biomass"]], fig_height = H, label_size = 2.4)
    full <- (pm | pf) + patchwork::plot_layout(widths = c(1, 0.62 * NCP))
    assemble(full, "Fig_fits_regional_adult_series_with_map.png", 4.8 + 3.0 * NCP, H)
    message("saved Fig_fits_regional_adult_series_with_map.png (", length(ks_reg), " series: ", paste(meta$series[match(ks_reg, meta$k)], collapse = ", "), ")")
  }
}
message("Done. Figures are in ", OUT)
