Review package: post-disturbance regeneration, planting and browsing protection (Czechia, 2023 + 2025 surveys)
Created: 2026-12-22 14:02:19.298029

data/    analysis data frames (CSV) + column dictionaries; dat_regen_CZ_raw.csv = raw stem-level data
models/  fin.models.mng.rds = final main models (hgt, cvpos, eff, rich_sub, rich_sub_stk, rich_plot, beta_bray, adapt, spruce)
         final_models_main_and_sensitivity.rds = main + sensitivity models
tables/  effect sizes (% change in predicted mean/share, absent vs present), density adjustment,
         scale-interaction tests, within/between tests, Bray-Curtis null model, drought share vs continuous, elevation

Notes
- Effect sizes = relative change in predicted mean (emmeans at 0 and 1, regrid = 'log'), not odds ratios.
- Bray-Curtis dissimilarity is EXPLORATORY: the planting association is close to what random placement of stems
  among subplots would produce (null model, 499 permutations, seed 100).
- Claims are associative, not causal.
