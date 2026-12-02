# Effect of fitting EACH parameter (not the type) on the NLL: same surrogate and same metric as Fig. 2D.
# A random forest fitted to all GA evaluations predicts the total NLL; for every final-generation model one parameter is set back to its baseline value
# and the NLL is predicted again. Effect = predicted NLL as calibrated - predicted NLL with that parameter at baseline, as % of the baseline NLL of the full objective
# (negative = fitting the parameter lowers the NLL). Effects of single parameters do not add up to the type effect (interactions).
# Output: plots_R/supplement/Table_parameter_effect_each_parameter.csv (parameter, effect best model, median and 10th-90th percentile across the 370 final models)
library(ranger)
RUN <- Sys.getenv("EWE_RUN", file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01")); pr <- file.path(RUN, "plots_R"); OUT <- file.path(pr, "supplement"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
par_tab <- read.csv(file.path(RUN, "results", "parvec_ga01.csv"), check.names = FALSE); names(par_tab)[1] <- "par"
e   <- read.csv(file.path(RUN, "results", "ga_evals_ga01.csv"), check.names = FALSE)
pop_f <- read.csv(file.path(RUN, "results", "final_ga_popga01.csv"), check.names = FALSE); runs_f <- read.csv(file.path(RUN, "results", "final_ga_runs_ga01.csv"))
X <- e[, par_tab$par]; ok <- complete.cases(X) & is.finite(e$fitness); X <- X[ok, ]; y <- log10(e$fitness[ok])
log_cols <- colnames(X)[vapply(colnames(X), function(j) min(X[[j]]) > 0 && max(X[[j]]) / min(X[[j]]) > 20, logical(1))]
to_x <- function(M){ M <- as.data.frame(M[, colnames(X), drop = FALSE]); for(j in log_cols) M[[j]] <- log10(M[[j]]); M }
for(j in log_cols) X[[j]] <- log10(X[[j]])
fit_all <- ranger(x = X, y = y, num.trees = 500, min.node.size = 5, seed = 1)
ord_f <- order(runs_f$fitness); Pf <- to_x(pop_f[runs_f$gapop_row[ord_f], ]); fit_f <- runs_f$fitness[ord_f]
base_x <- to_x(setNames(as.data.frame(t(par_tab$est_par_vec)), par_tab$par)); base_full <- e$fitness[e$role == "base"][1]
pred0 <- 10^predict(fit_all, Pf)$predictions
cat("surrogate vs actual NLL of the final models: r =", round(cor(pred0, fit_f), 2), "; baseline NLL", round(base_full, 1), "\n")
eff <- sapply(colnames(X), function(cn){ Pr <- Pf; Pr[[cn]] <- base_x[[cn]]; 100 * (pred0 - 10^predict(fit_all, Pr)$predictions) / base_full })
Z <- data.frame(parameter = colnames(X), effect_best_pct = round(eff[1, ], 2), effect_median_pct = round(apply(eff, 2, median, na.rm = TRUE), 2),
                effect_q10_pct = round(apply(eff, 2, quantile, 0.10, na.rm = TRUE), 2), effect_q90_pct = round(apply(eff, 2, quantile, 0.90, na.rm = TRUE), 2), row.names = NULL)
write.csv(Z, file.path(OUT, "Table_parameter_effect_each_parameter.csv"), row.names = FALSE)
cat("parameters:", nrow(Z), " | sum of single-parameter effects (best model):", round(sum(Z$effect_best_pct), 1), "(type effects sum to about -107; they interact)\n")
print(head(Z[order(Z$effect_median_pct), ], 8), row.names = FALSE)
