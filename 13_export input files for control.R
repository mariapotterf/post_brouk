# ==============================================================================
# 13_export_review_package.R
# Export data, final models and result tables so a colleague can re-run / check
# the analysis. Run AFTER 12_final_analysis_Czechia.R, in the SAME R session
# (the objects must exist). Writes to a NEW folder; nothing is overwritten.
# Share only if you are comfortable sharing unpublished field data.
# ==============================================================================
library(dplyr); library(readr); library(tibble)

out_dir <- "review_export_20261222"
dir.create(out_dir,                     showWarnings = FALSE)
dir.create(file.path(out_dir, "data"),   showWarnings = FALSE)
dir.create(file.path(out_dir, "models"), showWarnings = FALSE)
dir.create(file.path(out_dir, "tables"), showWarnings = FALSE)

# ── 1. data frames behind the models ------------------------------------------
objs <- c("both_levels_crossscale",  # cross-scale models: subplot + plot rows
          "df_wb",                   # subplot rows with plant_within / plant_between etc.
          "df_sub_share",            # subplot-level share data
          "df_share_counts",         # plot-level stem counts by drought class
          "df_beta_bray_model",      # plot-level Bray-Curtis / Jaccard (EXPLORATORY)
          "d_bray_null",             # Bray-Curtis null-model data (observed, expected, deviation)
          "species_functional_v2",   # species -> drought-tolerance score and class
          "plot_coords")             # plot coordinates and elevation

for (o in objs) {
  if (exists(o)) {
    d <- get(o)
    write_csv(d, file.path(out_dir, "data", paste0(o, ".csv")))
    message("written: ", o, "  (", nrow(d), " rows)")
  } else message("MISSING object: ", o)
}

# raw stem-level / subplot-level data (stem density, max height, planted-stem flag)
if (exists("dat_regen")) write_csv(dat_regen, file.path(out_dir, "data", "dat_regen_CZ_raw.csv"))

# column dictionary, auto-generated
for (o in objs[sapply(objs, exists)]) {
  d <- get(o)
  write_csv(tibble(object = o, column = names(d),
                   class  = sapply(d, function(x) class(x)[1]),
                   n_NA   = sapply(d, function(x) sum(is.na(x)))),
            file.path(out_dir, "data", paste0("columns_", o, ".csv")))
}

# ── 2. final models (mgcv objects) ----------------------------------------------
if (exists("fin.models.mng"))         saveRDS(fin.models.mng,         file.path(out_dir, "models", "fin.models.mng.rds"))
if (exists("fin.models.all_spatial")) saveRDS(fin.models.all_spatial, file.path(out_dir, "models", "fin.models.all_spatial.rds"))
if (exists("final_models"))           saveRDS(final_models,           file.path(out_dir, "models", "final_models_main_and_sensitivity.rds"))

# ── 3. result tables ------------------------------------------------------------
tab_names <- c("ratio_mng_sc", "emm_table_sc", "joint_results", "int_p", "ratio_by_scale",
               "dens_adj", "wb_p_all", "wb_tab_wide", "bc_null_tab", "drought_compare",
               "emm_elev", "elev_p", "tab_sub")
for (t in tab_names) {
  if (exists(t)) write_csv(as.data.frame(get(t)), file.path(out_dir, "tables", paste0(t, ".csv")))
  else message("MISSING table: ", t)
}
if (exists("final_coefs")) write_csv(final_coefs, file.path(out_dir, "tables", "final_gam_coefficients.csv"))

# ── 4. README and session info ---------------------------------------------------
readme <- c(
  "Review package: post-disturbance regeneration, planting and browsing protection (Czechia, 2023 + 2025 surveys)",
  paste("Created:", Sys.time()),
  "",
  "data/    analysis data frames (CSV) + column dictionaries; dat_regen_CZ_raw.csv = raw stem-level data",
  "models/  fin.models.mng.rds = final main models (hgt, cvpos, eff, rich_sub, rich_sub_stk, rich_plot, beta_bray, adapt, spruce)",
  "         final_models_main_and_sensitivity.rds = main + sensitivity models",
  "tables/  effect sizes (% change in predicted mean/share, absent vs present), density adjustment,",
  "         scale-interaction tests, within/between tests, Bray-Curtis null model, drought share vs continuous, elevation",
  "",
  "Notes",
  "- Effect sizes = relative change in predicted mean (emmeans at 0 and 1, regrid = 'log'), not odds ratios.",
  "- Bray-Curtis dissimilarity is EXPLORATORY: the planting association is close to what random placement of stems",
  "  among subplots would produce (null model, 499 permutations, seed 100).",
  "- Claims are associative, not causal.")
writeLines(readme, file.path(out_dir, "README.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("\nDone. Zip the folder '", out_dir, "' to share.")