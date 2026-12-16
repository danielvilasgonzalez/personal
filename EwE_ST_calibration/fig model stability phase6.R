# fig model stability phase6.R -- ONE supplementary figure: stability criteria of the BASELINE model
#   rule 1: annual biomass of every functional group stays between 0.001 and 10 times its biomass in the first year (panel A)
#   rule 2: RRMSE of the biomass series, averaged with the weights of the objective function, stays below 1 (panel B)
# Reads the baseline run folder and plots_R/ts/Fitted_series_rrmse.csv (already written by 'st results phase6.R'). Quick: no model folders are read. Writes plots_R/ts/Fig_S_model_stability.png
suppressMessages({ library(ggplot2); library(patchwork) })
if(!exists("RUN")) RUN <- Sys.getenv("EWE_RUN", file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))
P <- file.path(RUN, "plots_R", "ts")
RATIO_RANGE <- c(0.001, 10)     # accepted biomass of a group relative to its first-year biomass
RRMSE_MAX   <- 1                # accepted weighted mean RRMSE (RMSE / mean of the observations)

# baseline only: (1) annual biomass of every group from the baseline run folder, (2) RRMSE of the baseline for every fitted series (written by 'st results phase6.R' in Fitted_series_rrmse.csv)
L <- readLines(file.path(RUN, "output/run_base", "Ecospace_Annual_Average_Region_0_Biomass.csv")); k <- grep("^Year,", L)[1]
x <- read.csv(text = L[k:length(L)], check.names = FALSE); bm <- as.matrix(x[, -1, drop = FALSE]); b0 <- bm[1, ]
rat <- sweep(bm, 2, ifelse(b0 > 0, b0, NA), "/")
b1 <- data.frame(group = colnames(bm), min_ratio = apply(rat, 2, min, na.rm = TRUE), max_ratio = apply(rat, 2, max, na.rm = TRUE), stringsAsFactors = FALSE)
b1 <- b1[is.finite(b1$min_ratio) & is.finite(b1$max_ratio), ]
b1$group <- factor(b1$group, levels = b1$group[order(b1$max_ratio)])
fs <- read.csv(file.path(P, "Fitted_series_rrmse.csv"))
fs <- fs[fs$type %in% c("Biomass", "BiomassRel"), ]   # biomass series only (catch and F are not part of this criterion)
s2 <- data.frame(series = fs$series, rrmse = fs$rrmse_baseline, w = fs$weight); s2 <- s2[is.finite(s2$rrmse) & is.finite(s2$w) & s2$w > 0, ]
wrr <- sum(s2$w * s2$rrmse) / sum(s2$w)
ok1 <- all(b1$min_ratio >= RATIO_RANGE[1] & b1$max_ratio <= RATIO_RANGE[2]); ok2 <- wrr < RRMSE_MAX
# drawn at the PRINTED size (6.3 inches = A4 portrait with 2.5 cm margins), so the text is 9 to 10 pt on the page; only the relevant points are labelled
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11), axis.text = element_text(colour = "black", size = 9),
                                       axis.title = element_text(size = 10))
short <- function(x) sub("^((GAG|REDGRP)_)(SEDAR[0-9A-Z]+_)?", "\\1", sub("_biomass$", "", x))   # keeps the species, drops the assessment code and the suffix

b1 <- b1[order(b1$max_ratio), ]; b1$lo <- pmax(b1$min_ratio, 1e-4); b1$group <- factor(as.character(b1$group), levels = as.character(b1$group))   # ALL groups on the y axis
pA <- ggplot(b1, aes(y = group)) + annotate("rect", xmin = RATIO_RANGE[1], xmax = RATIO_RANGE[2], ymin = -Inf, ymax = Inf, fill = "#2166AC", alpha = 0.10) +
  geom_segment(aes(x = lo, xend = max_ratio, yend = group), colour = "grey40", linewidth = 0.5) + geom_point(aes(max_ratio), size = 0.9) + geom_point(aes(lo), size = 0.9, shape = 1) +
  geom_vline(xintercept = RATIO_RANGE, linetype = "dashed", colour = "#B2182B") +
  scale_x_log10(labels = function(x) formatC(x, format = "g")) + labs(x = "Biomass relative to the first year", y = NULL, title = "A  Biomass of each group") +
  th + theme(axis.text.y = element_text(size = 7), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.2))

s2 <- s2[order(s2$rrmse), ]; lab_s <- make.unique(short(as.character(s2$series))); s2$series <- factor(lab_s, levels = lab_s)   # ALL biomass series on the y axis
pB <- ggplot(s2, aes(rrmse, series)) + geom_segment(aes(x = 0, xend = rrmse, yend = series), colour = "grey85") + geom_point(aes(size = w)) +
  geom_vline(xintercept = wrr, linetype = "22") + geom_vline(xintercept = RRMSE_MAX, linetype = "dashed", colour = "#B2182B") +
  scale_size_continuous(range = c(0.7, 2.6), name = "Weight") + scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "RRMSE of the baseline", y = NULL, title = "B  RRMSE of the biomass time series") +
  th + theme(axis.text.y = element_text(size = 7), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.2), legend.position = "bottom", legend.text = element_text(size = 9), legend.title = element_text(size = 9), legend.margin = margin(0, 0, 0, 0))

H <- min(9, max(4.2, 0.17 * max(nrow(b1), nrow(s2)) + 1.6))   # tall enough for every group name at 7 pt, never taller than an A4 page
ggsave(file.path(P, "Fig_S_model_stability.png"), pA | pB, width = 6.3, height = H, dpi = 400)
cat("baseline: smallest / largest annual biomass relative to the first year", signif(min(b1$min_ratio), 3), "/", signif(max(b1$max_ratio), 3),
    "| weighted mean RRMSE", round(wrr, 2), "| rule 1 met:", ok1, "| rule 2 met:", ok2, "\n")
