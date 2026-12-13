#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# fig parameters at bounds phase6.R -- where do the estimates sit in their search range? (figure for the "estimated on bounds" sentence of the Results)
# One dot per calibrated parameter / response function: position of the MEDIAN of the final population within its search range (0% = lower bound,
# 100% = upper bound), grouped by parameter type. A parameter is "on a bound" when that median is within 1% of the range (shaded bands); those are labelled.
# Reads plots_R/supplement/Table_full_parameters_all.csv (written by 'tables full coverage phase6.R'). Run:
#   source("~/Documents/GitHub/personal/EwE_ST_calibration/fig parameters at bounds phase6.R")
# Output: <RUN>/plots_R/supplement/Fig_S_parameters_at_bounds.png
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if(!exists("RUN")) RUN <- Sys.getenv("EWE_RUN", file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))
BOUND_PCT <- 1                                   # within this % of the range = on a bound (same rule as the text and Supplementary Table)
suppressPackageStartupMessages(library(ggplot2))
f <- file.path(RUN, "plots_R", "supplement", "Table_full_parameters_all.csv")
if(!file.exists(f)) stop("missing ", f, ": run 'tables full coverage phase6.R' (or 'run all phase6.R') first.")
x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
pos <- "Median-of-final-population position in range (%)"
x <- x[nzchar(x$Parameter), ]; x$pos <- as.numeric(x[[pos]]); x$type <- x[["Parameter type"]]
x <- x[is.finite(x$pos), ]
x$bound <- x$pos <= BOUND_PCT | x$pos >= 100 - BOUND_PCT
n_by <- table(x$type); nb_by <- tapply(x$bound, x$type, sum)
lev <- names(sort(n_by, decreasing = TRUE)); x$type <- factor(x$type, levels = lev)
x$typelab <- factor(paste0(x$type, "\n", nb_by[as.character(x$type)], " of ", n_by[as.character(x$type)], " on a bound"),
                    levels = paste0(lev, "\n", nb_by[lev], " of ", n_by[lev], " on a bound"))
# vertical position: deterministic spread inside each type (labelled points get their own heights so that labels do not overlap)
set.seed(7); x$y <- runif(nrow(x), 0.06, 0.45)
for(t in lev) { i <- which(x$type == t & x$bound); if(length(i)) x$y[i] <- 0.96 - 0.15 * (seq_along(i) - 1) }   # labelled points: one row each, 0.15 apart
short <- function(d) { d <- sub("^Red tide (mortality|foraging) response, ", "", d); sub(" \\((multiplier|.*)\\)$", "", d) }
x$label <- ifelse(x$bound, paste0(x$Parameter, ": ", short(x$Description)), NA)
x$hj <- ifelse(x$pos > 50, 1.05, -0.05); x$lx <- x$pos + ifelse(x$pos > 50, -2, 2)
bands <- data.frame(xmin = c(0, 100 - BOUND_PCT), xmax = c(BOUND_PCT, 100))
p <- ggplot(x, aes(pos, y)) +
  geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "#D55E00", alpha = 0.25) +
  geom_vline(xintercept = c(0, 100), colour = "grey30", linewidth = 0.4) +
  geom_point(aes(fill = bound), shape = 21, size = 2.3, colour = "grey20", stroke = 0.4, alpha = 0.9) +
  geom_text(data = x[x$bound, ], aes(lx, y, label = label, hjust = hj), size = 2.7, vjust = 0.5, colour = "grey10") +
  scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "#D55E00"), guide = "none") +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(0, 1), breaks = NULL) +
  facet_grid(typelab ~ ., switch = "y") +
  labs(x = "Position of the median of the final population in the search range (%)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.x = element_line(colour = scales::alpha("grey25", 0.35), linetype = "dashed", linewidth = 0.2),
        strip.placement = "outside", strip.background = element_blank(), strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 9),
        panel.spacing.y = grid::unit(0.15, "cm"), axis.title = element_text(face = "bold"), panel.border = element_rect(colour = "grey20", fill = NA, linewidth = 0.55))
out <- file.path(RUN, "plots_R", "supplement", "Fig_S_parameters_at_bounds.png")
ggsave(out, p, width = 9.5, height = 7.2, dpi = 300)
message("saved ", out, ": ", sum(x$bound), " of ", nrow(x), " parameters within ", BOUND_PCT, "% of a bound (", paste(paste0(names(nb_by), " ", nb_by), collapse = "; "), ")")
