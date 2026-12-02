# fig response curves all phase6.R
# Final-generation response curves for ALL calibrated environmental (depth, temperature, dissolved oxygen) and red tide functions.
# One panel per response function: thin grey = the 370 final-generation models, black dashed = baseline, blue = best model, red dashed = curves at the
# lower and upper search bounds of the two adjustment multipliers. Curves are rebuilt from the response-function table and the multipliers
# (same formulas as the calibration code: type 6 normal, 9 trapezoid, 10 sigmoid, 11 logistic with 4 parameters).
# Run (nothing is re-run): source(file.path(Sys.getenv("EWE_REPO", "~/Documents/GitHub/personal/EwE_ST_calibration"), "fig response curves all phase6.R"))
# Output: plots_R/supplement/Fig_S_response_curves_all.png/.pdf
suppressPackageStartupMessages(library(ggplot2))
RUN <- Sys.getenv("EWE_RUN", file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01")); OUT <- file.path(RUN, "plots_R", "supplement")
pv  <- read.csv(file.path(RUN, "results", "parvec_ga01.csv"), check.names = FALSE); names(pv)[1] <- "par"
pop <- read.csv(file.path(RUN, "results", "final_ga_popga01.csv"), check.names = FALSE); rn <- read.csv(file.path(RUN, "results", "final_ga_runs_ga01.csv"))
o <- order(rn$fitness); N_ENS <- sum(rn$fitness <= quantile(rn$fitness, 1)); rows <- rn$gapop_row[o]
rs <- read.csv(list.files(file.path(RUN, "inputs"), pattern = "response shape pars\\.csv$", full.names = TRUE)[1], stringsAsFactors = FALSE, check.names = FALSE)
nmv <- setNames(pv$est_par_vec, pv$par); Lb <- setNames(pv$L.bounds, pv$par); Ub <- setNames(pv$U.bounds, pv$par)
cap1 <- function(x) paste0(toupper(substring(x, 1, 1)), substring(x, 2))
sub_names <- list(`9` = c("mid.adj", "width.adj"), `10` = c("xmid.adj", "slope.adj"), `11` = c("inflection.adj", "slope.adj"), `6` = c("mean.adj", "width.adj"))

curve <- function(num, a1, a2) {                                       # response curve of function 'num' for the two multipliers a1, a2
  r <- rs[num, ]; shp <- r[["Function type"]]; pr <- as.numeric(r[c("Param 1", "Param 2", "Param 3", "Param 4", "Param 5", "Param 6")])
  if (shp == 10) { x <- seq(pr[1], pr[2], length.out = 150); y <- pr[6] / (1 + exp(-(pr[5] * a2) * (x - pr[3] * a1))) }
  if (shp == 9)  { mid <- (pr[3] + pr[2]) / 2 * a1; pref <- (pr[3] - pr[2]) * a2; LT <- max(0, mid - pref / 2); RT <- mid + pref / 2
                   LB <- LT - (pr[2] - pr[1]) * a2; RB <- RT + (pr[4] - pr[3]) * a2
                   x <- seq(pr[1], pr[4], length.out = 150); y <- approx(c(LB, LT, RT, RB), c(0, 1, 1, 0), xout = x, yleft = 0, yright = 0, ties = "ordered")$y }
  if (shp == 6)  { dw <- (5 * pr[1] + 5 * pr[3]) / 2; x <- seq(pr[4] - dw, pr[4] + dw, length.out = 150); m <- pr[4] * a1; sl <- pr[1] * a2; sr <- pr[3] * a2
                   y <- pr[5] * exp(-((x - m)^2) / (2 * ifelse(x < m, sl, sr)^2)) }
  if (shp == 11) { x <- seq(pr[1], pr[2], length.out = 150); y <- 1 / (1 + exp(-(pr[4] * a2) * (x - pr[3] * a1))) }
  data.frame(x = x, y = y)
}
funs <- unique(sub("^((env|rt)[0-9]+_type[0-9]+)_.*", "\\1", grep("^(env|rt)[0-9]+_type", pv$par, value = TRUE)))
unit <- c(depth = "depth (m)", temp = "temperature (°C)", DO = "dissolved oxygen", salinity = "salinity", red_tide_M0 = "cells/L", red_tide_foraging = "cells/L")
nice <- c(depth = "Depth", temp = "Temperature", DO = "Dissolved oxygen", salinity = "Salinity", red_tide_M0 = "Red tide mortality", red_tide_foraging = "Red tide foraging")
meta <- do.call(rbind, lapply(funs, function(f) { num <- as.integer(sub("^(env|rt)([0-9]+)_.*", "\\2", f)); shp <- sub(".*_type([0-9]+)$", "\\1", f)
  nm <- trimws(sub("^[0-9]+_", "", rs[["Function name"]][num])); m <- regmatches(nm, regexec("^(.*?)_(depth|DO|temp|salinity|red_tide_M0|red_tide_foraging)(_.*)?$", nm))[[1]]
  data.frame(f = f, num = num, shp = shp, group = trimws(m[2]), drv = m[3], a1 = paste0(f, "_", sub_names[[shp]][1]), a2 = paste0(f, "_", sub_names[[shp]][2]), stringsAsFactors = FALSE) }))
meta$ord <- match(meta$drv, c("depth", "temp", "DO", "salinity", "red_tide_M0", "red_tide_foraging")); meta <- meta[order(meta$ord, meta$num), ]
meta$title <- paste0(nice[meta$drv], ", ", meta$group); meta$title <- factor(meta$title, levels = unique(meta$title))
L1 <- list(); L2 <- list()
for (i in seq_len(nrow(meta))) { m <- meta[i, ]; xlim <- if (m$drv == "depth") c(0, 130) else c(-Inf, Inf)
  ens <- do.call(rbind, lapply(seq_len(N_ENS), function(k) { x <- as.numeric(pop[rows[k], c(m$a1, m$a2)]); d <- curve(m$num, x[1], x[2]); d$k <- k; d }))
  best <- curve(m$num, as.numeric(pop[rows[1], m$a1]), as.numeric(pop[rows[1], m$a2]))
  base <- curve(m$num, 1, 1); lo <- curve(m$num, Lb[m$a1], Lb[m$a2]); hi <- curve(m$num, Ub[m$a1], Ub[m$a2])
  keep <- function(d) d[d$x >= xlim[1] & d$x <= xlim[2], ]
  ens <- keep(ens); ens$panel <- m$title; ens$id <- paste(i, ens$k)
  L1[[i]] <- ens; L2[[i]] <- rbind(data.frame(keep(base), line = "Baseline model"), data.frame(keep(best), line = "Best model"), data.frame(keep(lo), line = "Search bounds"), data.frame(keep(hi), line = "Search bounds2"))
  L2[[i]]$panel <- m$title }
E1 <- do.call(rbind, L1); E2 <- do.call(rbind, L2); E2$line <- factor(E2$line, levels = c("Baseline model", "Best model", "Search bounds", "Search bounds2"))
E1$panel <- factor(E1$panel, levels = levels(meta$title)); E2$panel <- factor(E2$panel, levels = levels(meta$title))
fmtx <- function(x) ifelse(abs(x) >= 1e6, paste0(x / 1e6, "M"), ifelse(abs(x) >= 1e3, paste0(x / 1e3, "K"), x))
p <- ggplot() + geom_line(data = E1, aes(x, y, group = id, colour = "Final population (370 models)"), linewidth = 0.25, alpha = 0.25) +
  geom_line(data = E2[E2$line %in% c("Search bounds", "Search bounds2"), ], aes(x, y, group = line, colour = "Search bounds"), linetype = "22", linewidth = 0.6) +
  geom_line(data = E2[E2$line == "Baseline model", ], aes(x, y, colour = "Baseline model"), linetype = "22", linewidth = 0.8) +
  geom_line(data = E2[E2$line == "Best model", ], aes(x, y, colour = "Best model"), linewidth = 0.9) +
  scale_colour_manual(values = c("Final population (370 models)" = "grey45", "Baseline model" = "black", "Best model" = "#0072B2", "Search bounds" = "red"), name = NULL,
                      breaks = c("Final population (370 models)", "Baseline model", "Best model", "Search bounds"), guide = guide_legend(override.aes = list(alpha = 1, linewidth = 1, linetype = c("solid", "22", "solid", "22")))) +
  scale_x_continuous(labels = fmtx) + facet_wrap(~panel, scales = "free_x", ncol = 4, labeller = labeller(panel = label_wrap_gen(24))) + labs(x = "Driver value (depth in m, temperature in degrees C, dissolved oxygen, red tide cells/L)", y = "Response (0 to 1)") +
  theme_bw(base_size = 11) + theme(strip.text = element_text(face = "bold", size = 10, lineheight = 0.9), legend.position = "top", axis.text = element_text(size = 9.5, colour = "black"), panel.grid.minor = element_blank())
nr <- ceiling(nlevels(meta$title) / 4)
ggsave(file.path(OUT, "Fig_S_response_curves_all.png"), p, width = 11, height = 2.25 * nr + 1, dpi = 300); ggsave(file.path(OUT, "Fig_S_response_curves_all.pdf"), p, width = 11, height = 2.25 * nr + 1)
cat("panels:", nlevels(meta$title), "(", nrow(meta), "response functions ), ensemble models:", N_ENS, "\n")
