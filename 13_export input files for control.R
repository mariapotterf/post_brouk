# ------------------------------------------------------------------
# Export the analysis data frames to CSV so the supervisor (and Claude)
# can re-run / check the models. Run AFTER your main script, in the same
# export files for control 


# R session (objects must exist). Nothing is overwritten: new folder.
# Share only if you are comfortable sharing unpublished field data.
# ------------------------------------------------------------------
library(dplyr); library(readr)
dir.create("review_export", showWarnings = FALSE)

# objects expected (names as in the final script):
objs <- c("both_levels_crossscale",   # cross-scale models: subplot + plot rows (n = 2008)
          "df_wb",                    # subplot rows with plant_within / plant_between etc.
          "df_sub_share",             # subplot-level share data (n = 1336 subplots with stems)
          "df_share_counts",          # plot-level stem counts by drought class (n = 328)
          "df_beta_bray_model",        # plot-level Bray-Curtis / Jaccard (n = 317)
          "species_functional_v2",    # species -> drought-tolerance score and class
          "plot_coords")              # export plot coordinates and elevation
for (o in objs) {
  if (exists(o)) {
    write_csv(get(o), file.path("review_export", paste0(o, ".csv")))
    message("written: ", o, "  (", nrow(get(o)), " rows)")
  } else message("MISSING object: ", o)
}

# model objects (so the supervisor can inspect smooths / residuals in R)
if (exists("fin.models.all_spatial")) saveRDS(fin.models.all_spatial, "review_export/fin.models.all_spatial.rds")

# column dictionary, auto-generated
for (o in objs[objs %in% ls()]) {
  d <- get(o)
  write_csv(tibble(object = o, column = names(d), class = sapply(d, function(x) class(x)[1]),
                   n_NA = sapply(d, function(x) sum(is.na(x)))),
            file.path("review_export", paste0("columns_", o, ".csv")))
}
# raw stem-level / subplot-level data (needed for stem density, max height, planted-stem flag):
if (exists("dat_regen")) write_csv(dat_regen, "review_export/dat_regen_CZ_raw.csv")
