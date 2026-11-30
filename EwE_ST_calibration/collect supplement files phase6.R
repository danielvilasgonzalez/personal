# collect supplement files phase6.R
# Copies the supplementary tables and figures that already exist into ONE folder with final names
# (Supplementary_Table_S1_..., Supplementary_Figure_S1_...). Nothing is recomputed, it takes a second.
# Run:  source(file.path(Sys.getenv("EWE_REPO", "~/Documents/GitHub/personal/EwE_ST_calibration"), "collect supplement files phase6.R"))
# Output: <RUN>/plots_R/supplement/final/   and a file called manifest.csv that lists what went where.
#
# To change the numbering, edit ONLY the MANIFEST below: the order of the rows is the order of the numbers,
# separately for tables and figures. 'file' is relative to <RUN>/plots_R. Use ".png" files for figures; the .pdf with
# the same name is copied too when it exists.

RUN <- Sys.getenv("EWE_RUN", file.path(path.expand("~"), "Work/ST_calibration/phase6_ga01"))
PR  <- file.path(RUN, "plots_R"); FIN <- file.path(PR, "supplement", "final"); dir.create(FIN, showWarnings = FALSE, recursive = TRUE)

M <- data.frame(kind = character(), file = character(), name = character(), stringsAsFactors = FALSE)
add <- function(kind, file, name) M[nrow(M) + 1, ] <<- c(kind, file, name)

# ---- order of first citation (Methods first, then Results, then Discussion) -- EDIT HERE --------------------------------------
add("Figure", "ts/Fig_S_ensemble_cutoff_assessment.png",              "ensemble_cutoff_assessment")
add("Table",  "ts/Table_S_ensemble_cutoff_assessment.csv",            "ensemble_cutoff_assessment")
add("Figure", "ts/Fig_S_ensemble_threshold_sensitivity.png",          "ensemble_threshold_sensitivity")
add("Table",  "ts/Table_S_ensemble_threshold_widths.csv",             "ensemble_threshold_widths")
add("Table",  "ts/Table_S_data_sources.csv",                          "data_sources")
add("Table",  "supplement/S1_ensemble_and_noise.csv",                 "ensemble_and_noise")
add("Figure", "supplement/S1_Fig_ensemble_span_vs_noise.png",         "ensemble_span_vs_noise")
add("Table",  "supplement/S2b_nll_composition_best_model.csv",        "nll_composition_best_model")
add("Table",  "supplement/S2_gag_red_grouper_subset.csv",             "gag_red_grouper_subset")
add("Table",  "supplement/S5_parameters_at_bound_by_type.csv",        "parameters_at_bound_by_type")
add("Table",  "supplement/S5c_parameters_at_bound_list.csv",          "parameters_at_bound_list")
add("Table",  "ts/Table_S_parameter_changes.csv",                     "parameter_changes_top5_by_type")
add("Table",  "ts/Table_S_parameter_changes_all.csv",                 "parameter_changes_all")
add("Table",  "supplement/S3_stanza_biomass_NLL.csv",                 "stanza_biomass_NLL")
add("Table",  "supplement/S4_regional_age0_gag.csv",                  "regional_age0_gag")
add("Table",  "ts/Table_S_rrmse_fitted_series.csv",                   "rrmse_fitted_series")
add("Figure", "ts/Fig_S_rrmse_fitted_series.png",                     "rrmse_fitted_series")
add("Figure", "ts/Fig_S_rrmse_reference_stanza.png",                  "rrmse_reference_stanza")
add("Table",  "supplement/S6a_spatial_residuals_four_maps.csv",       "spatial_residuals_four_maps")
add("Table",  "supplement/S6b_spatial_residuals_by_stanza.csv",       "spatial_residuals_by_stanza")
add("Figure", "residuals/residuals_fitted_maps_by_stanza.png",        "spatial_residuals_by_stanza")
add("Figure", "ts/Fig_S_ga_final_pop_gag_and_red_grouper_stacked.png", "parameter_distributions_gag_red_grouper")
add("Table",  "supplement/Table_full_NLL_all_components.csv",         "nll_all_components")
add("Table",  "supplement/Table_full_parameters_all.csv",             "parameters_all")
# -----------------------------------------------------------------------------------------------------------------------------------

M$number <- ave(seq_len(nrow(M)), M$kind, FUN = seq_along)
M$final  <- ifelse(M$kind == "Table", sprintf("Supplementary_Table_S%d_%s", M$number, M$name), sprintf("Supplementary_Figure_S%d_%s", M$number, M$name))
M$status <- NA_character_
for (i in seq_len(nrow(M))) {
  src <- file.path(PR, M$file[i]); ext <- sub(".*\\.", "", M$file[i])
  if (!file.exists(src)) { M$status[i] <- "MISSING (run the script that makes it)"; next }
  file.copy(src, file.path(FIN, paste0(M$final[i], ".", ext)), overwrite = TRUE)
  pdf <- sub("\\.png$", ".pdf", src); if (ext == "png" && file.exists(pdf)) file.copy(pdf, file.path(FIN, paste0(M$final[i], ".pdf")), overwrite = TRUE)
  M$status[i] <- "copied"
}
write.csv(M[, c("kind", "number", "final", "file", "status")], file.path(FIN, "manifest.csv"), row.names = FALSE)
print(M[, c("kind", "number", "final", "status")], row.names = FALSE)
cat("\nFolder:", FIN, "\n")
