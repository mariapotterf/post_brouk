
# ------------------------------------
# Temporal analysis: Czechia
# only regeneration layer
# ------------------------------------


gc()
set.seed(1234)


## Libraries
library(terra);      library(sf)
library(data.table); library(dplyr);   library(tidyr)
library(stringr);    library(purrr)
library(ggplot2);    library(ggpubr);  library(ggridges); library(gghalves)
library(scales);     library(forcats); library(RColorBrewer)
library(corrplot);   library(GGally)
library(vegan)
library(mgcv);       library(ggeffects); library(gratia)
library(broom);      library(emmeans); 
library(ggalluvial)

library(tibble)
library(spdep)
library(sjPlot)
library(patchwork)
library(flextable)

## Project variables (palettes, labels, species lists, species_class, earlyspecs_cz)
source('my_variables.R')



# Filter data from both level: plot and subplot from EU  
# these are summarized on plot and subplot level 
both_levels_cz <- fread("outData/both_levels_re2_all_countries.csv") %>%
  filter(country_name == "Czechia") %>%
  mutate(
    level        = factor(level, levels = c("subplot", "plot")),
    plot_id      = factor(plot_id),
    year_f       = factor(year),
    country_name = factor(country_name),
    region       = factor(region)
  )

plot_df_cz <- fread("outData/plot_df_AEF2_all_countries.csv") %>%
  filter(country_name == "Czechia") %>%
  mutate(
    plot_id      = factor(plot),
    year_f       = factor(year),
    country_name = factor(country_name),
    region       = factor(region)
  )

sub_df_cz <- fread("outData/sub_df_AEF_all_countries.csv") %>%
  filter(country_name == "Czechia") %>%
  mutate(
    plot_id      = factor(plot),
    year_f       = factor(year),
    country_name = factor(country_name),
    region       = factor(region)
  )


nrow(both_levels_cz)
nrow(plot_df_cz)
nrow(sub_df_cz)









# data with individual species per subplot and plots each species, the mature trees are already removed 
# contains ALL plots: overlapping and no overlapping ones
dat_regen <- fread("outData/dat_regen_species_all_countries.csv") %>%
  filter(country_name == "Czechia") %>%
  mutate(
    plot      = factor(plot)
  )


dat_regen <- dat_regen %>% 
  mutate(
    time_since_cap = case_when(
      time_snc_full_disturbance == 0  ~ 1L,
      time_snc_full_disturbance == 7  ~ 6L,
      time_snc_full_disturbance == 11 ~ 6L,
      time_snc_full_disturbance == 13 ~ 6L,
      TRUE ~ time_snc_full_disturbance
    )
  ) 

# select only overlapping plots
dat_overlap <- dat_regen %>%
  filter(status == "both")


# time since disturbance: 0 -> 1 (first growing season), >= 6 pooled as 6
cap_tsd <- function(d) {
  d %>%
    mutate(time_snc_raw              = time_snc_full_disturbance,
           time_snc_full_disturbance = pmin(pmax(time_snc_full_disturbance, 1), 6))
}



both_levels_cz <- cap_tsd(both_levels_cz)
plot_df_cz     <- cap_tsd(plot_df_cz)
sub_df_cz      <- cap_tsd(sub_df_cz)
dat_regen      <- cap_tsd(dat_regen) %>%
  mutate(time_since_cap = time_snc_full_disturbance)   # keeps your existing figure code working

# check
lapply(list(both_levels_cz, plot_df_cz, dat_regen),
       function(d) table(d$time_snc_full_disturbance, useNA = "ifany"))




# get management values by year - planting is teh most important
mng_year <-  fread("outData/mng_intensity_year_CZ.csv") 

# Clean up input data -----------------------

# add a unique plot and subplot id per year - so i can easily calculate how many unique plots i have
dat_regen <- dat_regen %>% 
  mutate(plot_year = paste0(plot, year, '_'),
         subplot_year = paste0(subplot, year, '_'))


# how many lines? - no empty subplots?
dat_regen %>%
  filter(!is.na(n)) %>% 
 # head()
  count(year, name = "n_lines")
  
  
  # distinct subplots in 2025
  dat_regen %>%
    filter(year == 2025) %>%
    summarise(n_subplots_distinct = n_distinct(subplot))
  
  dat_regen %>%
    filter(year == 2025) %>%
    summarise(n_plots_distinct = n_distinct(plot))
  
  # counts of distincts plots
  dat_regen %>%
     summarise(n_plots_distinct = n_distinct(plot_year))
  
  dat_regen %>%
    summarise(n_subplots_distinct = n_distinct(subplot_year))
  


plots_per_year <- dat_overlap %>%
  distinct(plot, year) %>%
  count(plot) %>%
  count(n, name = "n_plots") %>%
  rename(n_years = n)

plots_per_year


# get plots with overlapping years  
plots_with_both <- dat_overlap %>%
  filter(status == "both") %>%
  distinct(plot, year) %>%
  count(plot) %>%
  filter(n == 2) %>%
  pull(plot)

length(plots_with_both)


# plots re-surveyed in both years AND with exactly 5 subplots in both years
plots_with_both_5 <- dat_overlap %>%
  filter(status == "both") %>%
  distinct(plot, year, n_subplots) %>%
  group_by(plot) %>%
  filter(n_distinct(year) == 2, all(n_subplots == 5)) %>%
  ungroup() %>%
  pull(plot) %>% as.character() %>% unique()

length(plots_with_both_5)                                 # plots used
length(plots_with_both) - length(plots_with_both_5)       # re-surveyed plots dropped




# Master list of overlapping plots × both years
plot_year_master <- tibble(
  plot = rep(plots_with_both, each = 2),
  year = rep(c(2023, 2025), times = length(plots_with_both))
)


dat_overlap <- dat_overlap %>% 
  filter(plot %in% plots_with_both)

drought_value_species <- dat_overlap %>% 
  select(species, Drought_tolerance) %>% 
  distinct()


n_overlap_plots    <- length(plots_with_both)  #  125
n_overlap_subplots <- length(unique(dat_overlap$subplot))  #  1250

n_total_plots   <- length(unique(dat_regen$plot_year))  #  333
n_subplots_total <-length(unique(dat_regen$subplot_year))  # 1665

print(n_total_plots)
print(n_subplots_total)


# plot "26_134" was collected in 2023 but had only 4 subplots, not 5, so i have removed it
#mng_year %>% filter(plot == "26_134")
#dat_regen %>% filter(plot == "26_134")

# convert management by year into long format
mng_year_long_all <- mng_year %>%
  select(plot, ends_with("_2023"), ends_with("_2025"),
         -starts_with("delta_")) %>%
  pivot_longer(
    cols         = -plot,
    names_to     = c("variable", "year"),
    names_pattern = "(.+)_(\\d{4})",
    values_to    = "intensity"
  ) %>%
  mutate(year = as.integer(year))

mng_year_wide_clean <- mng_year_long_all %>%
  pivot_wider(
    names_from  = variable,
    values_from = intensity
  )


# Data overview: landscape ------------------
## ALL plots ----------------------
# get master table, having all unique plots and subplots - even teh empty ones
dat_master_subplot <- dat_regen %>% 
  dplyr::select(plot, subplot, year, status) %>% 
  distinct()

table(dat_master_subplot$year)  
table(dat_master_subplot$status)  


## ── Total stems and plots: overall and per year ───────────────────────────
n_trees_total <- sum(dat_regen$n, na.rm = T)
n_trees_overlap <- sum(dat_overlap$n, na.rm = T)

n_trees_total
n_trees_overlap

# per year
trees_per_year <- dat_regen %>%
  group_by(year) %>%
  summarise(
    total_stems    = sum(n, na.rm = T),
    .groups = "drop"
  )

# > trees_per_year 
# # A tibble: 2 × 2
# year total_stems
# <int>       <int>
#   1  2023        2107
#   2  2025        2967



## Overlapping plots  -------------------------
### Fig.1 Species composition: --------------------------------------------------

### Get summary across all stems and study sites  
# 0) Safe counts (treat NA counts as 0)
df <- dat_overlap %>%
  mutate(n = coalesce(n, 0L)) %>%
  filter(!is.na(species) & !(species %in% c("", "ots1")))


# find species with the highest share of stems per year
# Year-specific totals (denominator per year)
year_totals <- df %>%
  dplyr::group_by(year) %>%
  dplyr::summarise(
    total_trees = sum(n, na.rm = TRUE),
    n_plots = dplyr::n_distinct(plot),
    n_subplots = dplyr::n_distinct(subplot),
    .groups = "drop"
  )

# Species x year summary + year-specific share
species_stem_share_year <- df %>%
  dplyr::group_by(year, species) %>%
  dplyr::summarise(
    stems = sum(n, na.rm = TRUE),
    plots_present = dplyr::n_distinct(plot[n > 0]),
    .groups = "drop"
  ) %>%
  dplyr::left_join(year_totals %>% dplyr::select(year, total_trees), by = "year") %>%
  dplyr::mutate(
    share = round(100 * stems / total_trees, 2)
  ) %>%
  dplyr::arrange(dplyr::desc(share), species)

species_stem_share_year

# 3) Top species: option 1 = top 10 PER YEAR
top10_by_year <- species_stem_share_year %>%
  dplyr::group_by(year) %>%
  dplyr::slice_max(order_by = share, n = 10, with_ties = FALSE) %>%
  dplyr::ungroup()

# if i have two years, thise leads to 11 species: "absp" "acps" "besp" "fasy" "lade" "piab" "pisy" "potr" "qusp" "saca" "soau"
# 'absp' has the lowest share: 1.95%, only on 10 plots - can i remove it?

# 4) Palette for plotting (consistent colors across ALL top species across years)
# order by total share across both years (ascending = small top, big bottom for coord flip)
species_levels <- top10_by_year %>%
  group_by(species) %>%
  summarise(share_all = sum(share, na.rm = TRUE), .groups = "drop") %>%
  arrange(share_all) %>%
  pull(species)

# v_top_species follows the same order (not alphabetical)
v_top_species <- species_levels # c('other', species_levels)
v_top_species_other <- c('other', species_levels)

# add 'other' to rename spacies and keep them there
species_stem_share_year_other <- 
  species_stem_share_year %>%
  mutate(species_other = ifelse(species %in% v_top_species, species, "other")) %>%
  group_by(year, species_other) %>%
  #  View()
  summarise(
    stems         = sum(stems, na.rm = TRUE),
    plots_present = sum(plots_present),  
    total_trees   = first(total_trees),
    .groups = "drop"
  ) %>%
  mutate(share = round(100 * stems / total_trees, 2))



#### Single species plots chars  -----------

# Summarize number of species per plot, only for n > 1 trees - why is that??
plots_with_species_counts <- df %>%
  filter(n >= 1) %>% 
  group_by(plot) %>%
  summarise(
    n_species = n_distinct(species),
    .groups = "drop"
  )

# Filter to plots with exactly 1 species
single_species_plots <- plots_with_species_counts %>%
  dplyr::filter(n_species == 1)

# Step 4: Join back to original to get the species name
species_per_single_species_plot <- df %>%
  filter(n >= 1) %>%
  semi_join(single_species_plots, by = "plot") %>%
  group_by(plot, species) %>%
  summarise(n_trees = sum(n), .groups = "drop")  # just to show tree count if needed

# Count how many plots per species
summary_species <- species_per_single_species_plot %>%
  count(species, name = "single_plots") %>%
  arrange(desc(single_plots)) %>% 
  mutate(share = single_plots/n_overlap_plots )

# Print result
print(summary_species)


#Make sure every species appears in both years (missing gets 0)
top10_by_year_clean <- species_stem_share_year_other %>%
  dplyr::select(year, species_other, share) %>%
  tidyr::complete(year, species_other = v_top_species_other, fill = list(share = 0)) %>%
  mutate(
    species = factor(species_other, levels = v_top_species_other),
    year = factor(year)  # for alpha legend control
  )

# 3) Plot: same hue per species, lighter/darker by year
p_bar <- 
  top10_by_year_clean %>%
  ggplot(aes(x = share, y = species, fill = species_other, alpha = year)) +
  geom_col(position = position_dodge(width = 0.7), 
           width = 0.6, 
           aes(colour = factor(year))) + # "grey50"
  scale_x_continuous(labels = label_number(accuracy = 1, suffix = ""),
                     expand = expansion(mult = c(0.02, 0.05))) +
  scale_y_discrete(
    limits = v_top_species_other,
    labels = species_labels_other,   # keep your mapping
    drop = FALSE
  ) +
  scale_colour_manual(
    values = c("2023" = "grey50",
               "2025" = "black"),
    guide = "none"   # prevents second legend
  )+
  scale_fill_manual(values = species_colors_other, guide = "none") +
  scale_alpha_manual(
    name = "Year of inventory",
    values = c("2023" = 0.45, "2025" = 1.00),  # lighter vs darker
    guide = "none",                              # set to "legend" if you want it
    breaks = c("2025", "2023")  # controls legend order
  ) +
  
  labs(x = "Stems share [%]", y = "") +
 theme_paper() +
  theme(
    axis.text.y = element_text(
      face = "italic",
    size = 8,
    hjust = 1),
    plot.margin = margin(5, 5, 5, 5)
    )
  
p_bar

####  Get species occurence from overlapping plots -------------

species_occurence <- 
  df %>%
  mutate(species_other = ifelse(species %in% v_top_species, species, "other")) %>%
  ungroup(.) %>% 
  dplyr::filter(n > 0) %>%                 # Only where species occurred
  distinct(species_other, year, plot) %>%    #year,       # Unique species × plot combos
  count(species_other, year, name = "n_plots")  %>% #year, %>%  # Count number of plots per species
  mutate(share_of_plots = n_plots / n_overlap_plots  *100,
         species_other  = factor(species_other, levels = v_top_species_other)) %>% 
  arrange(species_other)


species_occurence

# Plot
p_occurence <- 
  species_occurence %>% 
  filter(species_other %in% v_top_species_other ) %>% 
  mutate(species = factor(species_other  , levels = v_top_species_other)) %>% 
  ggplot(aes(x = share_of_plots, 
             y = species_other, 
             fill = species_other,
             alpha = factor(year))) +
  geom_col(position = position_dodge(width = 0.7), 
           width = 0.6,
           aes(colour = factor(year))) +
  scale_x_continuous(labels = scales::label_number(accuracy = 1), 
                     expand = expansion(mult = c(0.05, 0.05))) +
  scale_fill_manual(values = species_colors_other, 
                    guide = "none") +
  scale_alpha_manual(
    name = "Year of inventory",
    values = c("2025" = 1,
               "2023" = 0.45),
    breaks = c("2025", "2023")
  ) +
  scale_colour_manual(
    name = "Year of inventory",
    values = c("2025" = "black",
               "2023" = "grey50"),
    breaks = c("2025", "2023")
  ) +
  labs(
    x = "Plot share [%]",
    y = NULL#,
    # fill = "Year"
  ) +
 theme_paper() +
  theme(
    axis.text.y = element_blank(),
    
    # legend inside bottom-right
    legend.position = c(1, 0.05),
    legend.justification = c(1, 0),
    
    # make legend box readable inside plot
    #legend.background = element_rect(fill = "white", colour = "grey70"),
    legend.key = element_rect(fill = NA),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.margin = margin(5, 5, 5, 0)
  ) +
  theme(
    legend.key.width  = unit(1, "lines"),   # wider
    legend.key.height = unit(0.4, "lines")    # shorter → not square
  )


p_occurence

p_bar <- p_bar + 
  theme(plot.margin = margin(t = 12, 
                             r = 5, 
                             b = 5, 
                             l = 5))
p_occurence <- p_occurence + 
  theme(plot.margin = margin(t = 12, 
                             r = 5, 
                             b = 5, 
                             l = 5))


p_species_composition <- ggarrange(p_bar, p_occurence,# p_density,  
                                   ncol = 2, common.legend = F, 
                                   align = "h",        # <-- critical
                                   widths = c(1.5, 1),
                                   labels = c("[a]", "[b]"),
                                   font.label = list(size = 10, face = "plain"),
                                   label.x = 0.02,    # near left edge
                                   label.y = 1.01     # just above plot
)

p_species_composition


#### Species alluvial plot --------------------
# find the max stems per species/plot and clasify plots accordingly -> make alluvial plot
top_species_alluvial <- tail(v_top_species, 7)#c("piab", "besp", "qusp", "fasy", "pisy")


# For each plot × year, find dominant species: eg one dominant species
# per plot
dom_species_alluvial_plot <-
  dat_overlap %>%
  mutate(species_other = ifelse(species %in% top_species_alluvial, species, "other")) %>%
  group_by(plot, year, species_other) %>%
  summarise(stems = sum(n, na.rm = TRUE), .groups = "drop") %>%
  group_by(plot, year) %>%
  slice_max(stems, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(dom_species = case_when(
    stems == 0                           ~ "no_regeneration",
    species_other %in% top_species_alluvial   ~ species_other,
    TRUE                                 ~ "other"
  ))

# Pivot to wide and count transitions
species_alluvial <- dom_species_alluvial_plot %>%
  select(plot, year, dom_species     ) %>%
  pivot_wider(names_from = year, values_from = dom_species     ,
              names_prefix = "sp_") %>%
  filter(!is.na(sp_2023), !is.na(sp_2025)) %>%
  count(sp_2023, sp_2025, name = "n")



sp_levels <- rev(c("no_regeneration","other", v_top_species))
sp_levels
species_colors_alluvial <- c(
  species_colors,
  "other"           = "#d9d9d9",
  "no_regeneration" = "#f0f0f0"
)

species_alluvial_fct <- species_alluvial %>%
  mutate(
    sp_2023 = factor(sp_2023, levels = sp_levels),
    sp_2025 = factor(sp_2025, levels = sp_levels)
  )


p_species_alluvial <-
  ggplot(species_alluvial_fct,
                             aes(axis1 = sp_2023,
                                 axis2 = sp_2025,
                                 y = n)) +
  geom_alluvium(aes(fill = sp_2023),
                width = 0.4, alpha = 0.7, knot.pos = 0.4) +
#  geom_stratum(width = 0.45, color = "white", linewidth = 1) +
  geom_stratum(width = 0.4, color = "black",
               linewidth = 0.5,

               aes(fill = after_stat(stratum))) +
  geom_text(stat = "stratum",
            aes(label = ifelse(after_stat(prop) >= 0.02,
                               paste0(round(after_stat(prop) * 100, 1)),
                               "")),
            size = 3, color = "grey20") +
  scale_x_discrete(limits = c("2023", "2025")) +
  scale_fill_manual(
    values = species_colors_alluvial,
    labels = species_labels_alluvial,
    breaks = sp_levels,          # controls legend order
    na.value = "#d9d9d9",
    guide  = guide_legend(title = "Dominant\nspecies",
                          override.aes = list(alpha = 1))
  ) +
  labs(x = "Year of inventory", y = "Number of plots") +
  theme_paper() +
  theme(
    axis.line.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    legend.position = "right",
    legend.text     = element_text(face = "italic"),
    legend.margin   = margin(0, 0, 0, -10),  # pull legend left
    plot.margin     = margin(5, 0, 5, 5)     # reduce right margin
  )


p_species_alluvial

ggsave("outFigsCZ/fig_p_species_alluvial.png", 
       p_species_alluvial,
       width =6 , height = 5, dpi = 300, bg = 'white')



### Summary table species shares per year -----------------------
#### ── bind top species + other 
species_table <- 
  species_stem_share_year_other %>%
  filter(species_other %in% v_top_species_other) %>%
  select(!plots_present) %>% # can be removed and teh number of plots is calculated in plot occurence
  left_join(
    species_occurence,
    by = c("species_other", "year")
  )%>%
  #head()
  rename(share_stems = share ) %>%
  mutate(species = factor(species_other, levels = rev(v_top_species_other)))

#### ── wide format, order by stems_2025, other last 
species_table_wide <- 
  species_table %>%
    select(-total_trees) %>% 
  pivot_wider(
    names_from  = year,
    values_from = c(stems, share_stems, n_plots, share_of_plots),
    names_glue  = "{.value}_{year}"
  ) %>%
  mutate(is_other = species_other == "other") %>%
  arrange(is_other, desc(stems_2025)) %>%
  select(-is_other)


##### ── format and export 

species_table_wide %>%
  mutate(species_other = recode(as.character(species_other),
                                "piab"  = "Picea abies",
                                "besp"  = "Betula sp.",
                                "pisy"  = "Pinus sylvestris",
                                "qusp"  = "Quercus sp.",
                                "fasy"  = "Fagus sylvatica",
                                "potr"  = "Populus tremula",
                                "absp"  = "Abies sp.",
                                "acps"  = "Acer pseudoplatanus",
                                "lade"  = "Larix decidua",
                                "saca"  = "Salix caprea",
                                "soau"  = "Sorbus aucuparia",
                                "other" = "Other species"
  )) %>%
  mutate(
    stems_2023_lab = paste0(stems_2023, " (", round(share_stems_2023, 1), "%)"),
    stems_2025_lab = paste0(stems_2025, " (", round(share_stems_2025, 1), "%)"),
    plots_2023_lab = paste0(n_plots_2023, " (", round(share_of_plots_2023, 1), "%)"),
    plots_2025_lab = paste0(n_plots_2025, " (", round(share_of_plots_2025, 1), "%)"),
    delta_stems = paste0(ifelse(stems_2025 - stems_2023 > 0, "+", ""),
                         stems_2025 - stems_2023),
    delta_share = paste0(ifelse(share_stems_2025 - share_stems_2023 > 0, "+", ""),
                         round(share_stems_2025 - share_stems_2023, 1), "%"),
    delta_plots = paste0(ifelse(n_plots_2025 - n_plots_2023 > 0, "+", ""),
                         n_plots_2025 - n_plots_2023)
  ) %>%
  select(species_other,
         stems_2023_lab, plots_2023_lab,
         stems_2025_lab, plots_2025_lab,
         delta_stems, delta_share, delta_plots) %>%
  flextable() %>%
  set_header_labels(
    species_other  = "Species",
    stems_2023_lab = "Stems n (%)",
    plots_2023_lab = "Plots n (%)",
    stems_2025_lab = "Stems n (%)",
    plots_2025_lab = "Plots n (%)",
    delta_stems    = "Stems",
    delta_share    = "Share",
    delta_plots    = "Plots"
  ) %>%
  add_header_row(
    values    = c("", "2023", "2025", "\u0394 2023\u21922025"),
    colwidths = c(1, 2, 2, 3)
  ) %>%
  italic(j = 1, i = 1:11) %>%
  align(align = "right", j = 2:8, part = "all") %>%
  align(align = "left",  j = 1,   part = "all") %>%
  hline(i = 11) %>%
  autofit() %>%
  save_as_docx(path = "outTable/species_table.docx")







### Drought tolerance classes - only for overlapping plots?? ------------------------------


# Recode TSD outliers — applied once, used everywhere
dat_overlap_recoded <- dat_overlap %>%
  # mutate(
  #   time_since_cap = case_when(
  #     time_snc_full_disturbance == 0  ~ 1L,
  #     time_snc_full_disturbance == 7  ~ 6L,
  #     time_snc_full_disturbance == 11 ~ 6L,
  #     time_snc_full_disturbance == 13 ~ 6L,
  #     TRUE ~ time_snc_full_disturbance
  #   )
  # ) %>%
  left_join(df_species_functional %>% select(species, func_group), by = "species") %>%
  mutate(
    n          = if_else(is.na(n), 0L, n),
    func_group = replace_na(func_group, "other")
  )


### Get species traits of overlapping & all plots from regen -------------------------
species_traits_overlap <- dat_overlap_recoded %>%
  filter(!is.na(species), species != "",
         !is.na(Drought_tolerance)) %>%
  group_by(species) %>%
  summarise(
    drought_tol = mean(Drought_tolerance, na.rm = TRUE),
    shade_tol   = mean(Shade_tolerance,   na.rm = TRUE),
    n_obs       = n(),
    .groups = "drop"
  ) %>%
  arrange(drought_tol)


species_traits_regen <- dat_regen %>%
  filter(!is.na(species), species != "",
         !is.na(Drought_tolerance)) %>%
  group_by(species) %>%
  summarise(
    drought_tol = mean(Drought_tolerance, na.rm = TRUE),
    shade_tol   = mean(Shade_tolerance,   na.rm = TRUE),
    #sd_drought  = sd(Drought_tolerance,   na.rm = TRUE),   # should be 0 or NA (trait is constant per species)
    stems       = sum(n, na.rm = TRUE),
    n_plots     = n_distinct(plot[!is.na(n) & n > 0]),
    .groups = "drop"
  ) %>%
  arrange(drought_tol)



# ── Look at the overall distribution first 
print(species_traits_overlap, n = Inf)
summary(species_traits_overlap$drought_tol)
hist(species_traits_overlap$drought_tol, breaks = 15,
     main = "Species drought tolerance (Niinemets)",
     xlab = "Drought tolerance (higher = more tolerant)")


# ── Data-driven functional classification using Niinemets drought tolerance 
species_functional_v2 <- species_traits_overlap %>%
  mutate(
    func_group_drought = case_when(
      # Norway spruce gets its own group — pre-disturbance dominant,
      # ecologically distinct regardless of trait value
      species == "piab"        ~ "Norway_spruce",
      drought_tol < 2.2        ~ "less_drought_tolerant",   # clear gap before frex
      drought_tol > 3.3        ~ "more_drought_tolerant",    # clear gap after osca
      TRUE                     ~ "intermediate"
    ),
    func_group_drought = factor(func_group_drought,
                                levels = c("Norway_spruce", "less_drought_tolerant",
                                           "intermediate", "more_drought_tolerant"))
  )

# verify — check the assignment
species_functional_v2 %>%
  select(species, drought_tol, shade_tol, func_group_drought) %>%
  arrange(func_group_drought, drought_tol) %>%
  print(n = Inf)

#### ── Update the trait space plot with group colors 
drought_labels <- c(
  "Norway_spruce"          = "Norway spruce",
  "less_drought_tolerant"  = "Less drought-tolerant",
  "intermediate"           = "Intermediate",
  "more_drought_tolerant"  = "More drought-tolerant",
  "no_regeneration"        = "No regeneration"
)


drought_class_title = "Drought tolerance\nclasses"

drought_cl_levels <- c("Norway_spruce", 
                       "less_drought_tolerant",
                       "intermediate", 
                       "more_drought_tolerant",
                       "no_regeneration")




drought_colors <- c(
  "Norway_spruce"          = "#1a5c1a",   # dark forest green — matches piab in species fig
  "less_drought_tolerant"  = "#a8d9a8",   # light green — low drought, shade-tolerant
  "intermediate"           = "#f4a736",   # warm orange — matches mid species colors
  "more_drought_tolerant"  = "#d73027"#,   # deep red — high drought, matches Abies/rare end
 # "no_regeneration"       = "#d9d9d9"    # grey
)

drought_colors3 <- c(
 # "Norway_spruce"         = "#1a5c1a",   # dark forest green — matches piab in species fig
  "less_drought_tolerant"  = "#1a5c1a",   # light green — low drought, shade-tolerant
  "intermediate"           = "#f4a736",   # warm orange — matches mid species colors
  "more_drought_tolerant"  = "#d73027"#,   # deep red — high drought, matches Abies/rare end
  # "no_regeneration"   = "#d9d9d9"    # grey
)


drought_colors_grey <- c(
  "Norway_spruce"           = "#1a5c1a",   # dark forest green — matches piab in species fig
  "less_drought_tolerant"   = "#a8d9a8",   # light green — low drought, shade-tolerant
  "intermediate"            = "#f4a736",   # warm orange — matches mid species colors
  "more_drought_tolerant"   = "#d73027",   # deep red — high drought, matches Abies/rare end
  "no_regeneration"         = "#d9d9d9"    # grey
)



top11_species <- unique(top10_by_year$species)  # gives 11 species across both years

species_functional_v2 <- species_functional_v2 %>%
  mutate(is_top11 = species %in% top11_species)

p_function_drought <- 
  ggplot(species_functional_v2,
                             aes(x = drought_tol, 
                                 y = shade_tol,
                                 color = func_group_drought, 
                                 label = species)) +
  geom_point(aes(size = is_top11, alpha = is_top11)) +
  ggrepel::geom_text_repel(
    data = . %>% filter(is_top11),
    aes(label = species),
    size = 3.5, fontface = "bold"
  ) +
  ggrepel::geom_text_repel(
    data = . %>% filter(!is_top11),
    aes(label = species),
    size = 2.5, color = "grey60", alpha = 0.7
  ) +
  scale_size_manual(values = c("FALSE" = 1.5, "TRUE" = 3.5), guide = "none") +
  scale_alpha_manual(values = c("FALSE" = 0.4, "TRUE" = 1), guide = "none") +
  geom_vline(xintercept = c(2.2, 3.3), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = drought_colors,
                     name = drought_class_title,
                     labels = drought_labels) +
  guides(color = guide_legend(override.aes = list(label = ""))) +
  labs(x = "Drought tolerance (Niinemets)",
       y = "Shade tolerance (Niinemets)") +
  theme_classic()


p_function_drought

ggsave("outFigsCZ/fig_drought_shade_species_niinemets.png", 
       p_function_drought,
       width = 7, height = 4, dpi = 300, bg = 'white')


# ── Join new classification 
dat_overlap_recoded2 <- dat_overlap_recoded %>%
  left_join(
    species_functional_v2 %>% select(species, func_group_drought),
    by = "species"
  ) %>%
  mutate(
    func_group_drought = replace_na(as.character(func_group_drought), "other")
  )


hist(dat_overlap_recoded2$Drought_tolerance)

# Functional groups based on drought tolerance

# ── Update compute_func_shares for new group names 
compute_func_shares_v2 <- function(df) {
  df %>%
    mutate(
      total_stems          = Norway_spruce + less_drought_tolerant + 
        intermediate + more_drought_tolerant + other,
      share_spruce         = if_else(total_stems == 0, 0, Norway_spruce          / total_stems),
      share_drought_sens   = if_else(total_stems == 0, 0, less_drought_tolerant  / total_stems),
      share_intermediate   = if_else(total_stems == 0, 0, intermediate           / total_stems),
      share_drought_tol    = if_else(total_stems == 0, 0, more_drought_tolerant  / total_stems),
      share_other          = if_else(total_stems == 0, 0, other                  / total_stems)
    )
}

# ── classify_dom_func for new groups
classify_dom_func_v2 <- function(share_spruce, 
                                 share_drought_sens,
                                 share_intermediate, 
                                 share_drought_tol,
                                 total_stems) {
  case_when(
    total_stems == 0 ~ "no_regeneration",
    share_spruce       == pmax(share_spruce, share_drought_sens,
                               share_intermediate, share_drought_tol) ~ "Norway_spruce",
    share_drought_tol  == pmax(share_spruce, share_drought_sens,
                               share_intermediate, share_drought_tol) ~ "more_drought_tolerant",
    share_intermediate == pmax(share_spruce, share_drought_sens,
                               share_intermediate, share_drought_tol) ~ "intermediate",
    TRUE                                                               ~ "less_drought_tolerant"
  )
}


# ── Rebuild base stem table with new classification 

dat_regen_func <- dat_regen %>%
  left_join(
    species_functional_v2 %>% select(species, func_group_drought),
    by = "species"
  ) %>%
  mutate(
    func_group_drought = replace_na(as.character(func_group_drought), "other")
  )



# get only for overlapping sites -> for alluvial
func_stems_base_v2 <- dat_overlap_recoded2 %>%
 # filter(status == "both") %>%
  mutate(func_group_drought = replace_na(as.character(func_group_drought), 
                                         "other")) %>%
  group_by(plot, year, time_since_cap, func_group_drought) %>%
  summarise(stems = sum(n, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from  = func_group_drought,
              values_from = stems,
              values_fill = 0) %>%
  compute_func_shares_v2()

# from all sites -> for time plots
func_stems_base_full <- dat_regen_func %>%
  # filter(status == "both") %>%
  mutate(func_group_drought = replace_na(as.character(func_group_drought), 
                                         "other")) %>%
  group_by(plot, year, time_since_cap, func_group_drought) %>%
  summarise(stems = sum(n, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from  = func_group_drought,
              values_from = stems,
              values_fill = 0) %>%
  compute_func_shares_v2()



func_tsd_bar_v2 <- func_stems_base_full %>%
  group_by(plot, time_since_cap) %>%
  summarise(
    across(starts_with("share_"), ~ mean(.x, na.rm = TRUE)),
    total_stems = mean(total_stems, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    dom_func = factor(
      classify_dom_func_v2(share_spruce, share_drought_sens,
                           share_intermediate, share_drought_tol,
                           total_stems),
      levels = drought_cl_levels
    ),
    tsd     = factor(time_since_cap),
    tsd_num = time_since_cap
  ) %>%
  group_by(tsd) %>%
  mutate(n_plots_tsd = n_distinct(plot)) %>%
  ungroup() %>%
  count(tsd, tsd_num, dom_func, n_plots_tsd) %>%
  mutate(pct = n / n_plots_tsd * 100)

# get text for classes
func_tsd_n_v2 <- func_tsd_bar_v2 %>% distinct(tsd, tsd_num, n_plots_tsd)

func_tsd_bar_v2 <- func_tsd_bar_v2 %>%
  mutate(dom_func = factor(dom_func, levels = drought_cl_levels))


# Option B: stacked bar 
p_bar_TSD <- ggplot(func_tsd_bar_v2,
                    aes(x = tsd_num, y = pct, fill = dom_func)) +
  geom_col(color = "black", linewidth = 0.3) +
  scale_fill_manual(
    values = drought_colors_grey,
    name   =  drought_class_title,# "Drought tolerance\nclass",
    breaks = drought_cl_levels,
    labels = drought_labels
  ) +
  
  scale_x_continuous(breaks = 1:6,
                     expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(limits = c(0, 110),          # bars capped at 100%
                     expand = expansion(mult = c(0, 0))) +
  geom_text(data = func_tsd_n_v2,
            aes(x = tsd_num, y = 104, label = n_plots_tsd),
            inherit.aes = FALSE, size = 2.8, color = "grey50") +
  coord_cartesian(ylim = c(0, 100), clip = "off") +   # clip="off" here +                        # allow text outside plot area
  labs(x = "Time since disturbance\n(years)", y = "Share of plots [%]") +
  theme_paper() + 
  theme(legend.position  = "right",
        plot.margin      = margin(t = 40, r = 5, b = 5, l = 5))  # room for n labels
p_bar_TSD


# ── 2. Aggregate stems per plot × TSD × drought group 
func_tsd_stems <- dat_regen_func %>%
  filter(!is.na(n), n > 0) %>%
  group_by(plot, time_since_cap, func_group_drought) %>%
  summarise(stems = sum(n, na.rm = TRUE), .groups = "drop") %>%
  group_by(time_since_cap, func_group_drought) %>%
  summarise(stems   = sum(stems),
            n_plots = n_distinct(plot),
            .groups = "drop") %>%
  group_by(time_since_cap) %>%
  mutate(share = stems / sum(stems) * 100) %>%
  ungroup() %>% 
  mutate(func_group_drought = factor(func_group_drought, 
                                     levels = drought_cl_levels)) 


# ── 3. Plot 
p_bar_TSD_stems_share <- ggplot(func_tsd_stems,
                          aes(x = time_since_cap,
                              y = share,
                              fill = func_group_drought)) +
  geom_col(color = "black", linewidth = 0.3) +
  scale_fill_manual(
    values = drought_colors_grey,
    name   =  drought_class_title,# "Drought tolerance\nclass",
    breaks = drought_cl_levels,
    labels = drought_labels
  ) +
  scale_x_continuous(breaks = 1:6,
                     expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  # geom_text(data = func_tsd_stems_n,
  #           aes(x = time_since_cap, y = 104, label = n_plots),
  #           inherit.aes = FALSE, size = 2.8, color = "grey50") +
  coord_cartesian(ylim = c(0, 100), clip = "off") +
  labs(x = "Time since disturbance\n(years)", 
       y = "Stem share [%]") +
  theme_paper() +
  theme(legend.position = "right",
        plot.margin     = margin(t = 40, r = 5, b = 5, l = 5))

p_bar_TSD_stems_share

p_tsd_merged <- ggarrange( p_bar_TSD_stems_share, 
                           p_bar_TSD,
                           common.legend = T,
                           labels = c("[a]", "[b]"),
                           legend = 'right',
                           font.label = list(size = 10, face = "plain"))
p_tsd_merged


pdf("outFigsCZ/p_tsd_merged_corel.pdf", width = 7, height = 3)
print(p_tsd_merged)
dev.off()
# 
png("outFigsCZ/p_tsd_merged_corel.png", width = 7, height = 3,
    units = "in", res = 300)
print(p_tsd_merged)
dev.off()





##  Functional group alluvial: drought classification 2023 → 2025 
func_alluvial_v2 <- func_stems_base_v2 %>%
  mutate(
    dom_func = classify_dom_func_v2(share_spruce, share_drought_sens,
                                    share_intermediate, share_drought_tol,
                                    total_stems)
  ) %>%
  select(plot, year, dom_func) %>%
  pivot_wider(names_from = year, values_from = dom_func, names_prefix = "func_") %>%
  filter(!is.na(func_2023), !is.na(func_2025)) %>%
  mutate(
    func_2023 = factor(func_2023, levels = drought_cl_levels),  # codes only
    func_2025 = factor(func_2025, levels = drought_cl_levels)   # codes only
  ) %>%
  count(func_2023, func_2025, name = "n")


p_func_alluvial_v2 <- ggplot(func_alluvial_v2,
                             aes(axis1 = func_2023,
                                 axis2 = func_2025,
                                 y = n)) +
  geom_alluvium(aes(fill = func_2023),
                width = 0.4, alpha = 0.7, knot.pos = 0.4) +
  
  #geom_stratum(width = 0.45, color = "white", linewidth = 1) +
   geom_stratum(aes(fill = after_stat(stratum)),
                width = 0.4, color = "black", linewidth = 0.5) +
  geom_text(stat = "stratum",
            aes(label = ifelse(after_stat(prop) >= 0.02,
                               paste0(round(after_stat(prop) * 100, 1)), # , "%"
                               "")),
            size = 3, color = "grey20") +
  scale_x_discrete(limits = c("2023", "2025"),
                   name = 'Year of inventory'
                   #expand = expansion(mult = c(0.25, 0.25)
                   #                  )
  ) +
  scale_fill_manual(
    values = drought_colors_grey,
    labels = drought_labels,
    breaks = names(drought_labels),
    guide  = guide_legend(title = "Drought\ntolerance",
                          override.aes = list(alpha = 1))
  ) +
  labs(x = NULL, y = "Number of plots") +
  theme_paper() +
  theme(
    axis.line.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    legend.position = "right",
    legend.text     = element_text(face = "plain"),
    legend.margin   = margin(0, 0, 0, -10),  # pull legend left
    plot.margin     = margin(5, 0, 5, 5)     # reduce right margin
  )
p_func_alluvial_v2


# Combine
p_alluvial_species_drought <- ggarrange(p_species_alluvial, 
                                 p_func_alluvial_v2,
                                 ncol = 2, nrow = 1,
                                 labels = c("[a]", "[b]"),
                                 font.label = list(size = 10, 
                                                   face = "plain"))


png("outFigsCZ/p_alluvial_species_drought_corel.png",
    width = 7, height = 3,
    units = "in", res = 300)
print(p_alluvial_species_drought)
dev.off()



# verify levels are codes not display labels
levels(func_alluvial_v2$func_2023)
# should show: "Norway_spruce" "less_drought_tolerant" "intermediate" "more_drought_tolerant" "no_regeneration"


p_combined_func <- (p_func_alluvial_v2 + theme(legend.position = "none") | p_bar_TSD) +
  plot_layout(widths = c(2, 1.5), 
              heights = c(1.2,1)) +
  plot_annotation(tag_levels = list(c("[a]", "[b]")))# &
p_combined_func


# export again
# 
# 
pdf("outFigsCZ/p_combined_func_corel.pdf", width = 7, height = 3.5)
print(p_combined_func)
dev.off()




# # ── Data 
func_bar_data <- func_stems_base_v2 %>%
  filter(!is.na(year)) %>%
  group_by(year) %>%
  summarise(
    Norway_spruce          = sum(Norway_spruce,     na.rm = TRUE),
    less_drought_tolerant  = sum(less_drought_tolerant, na.rm = TRUE),
    intermediate           = sum(intermediate,      na.rm = TRUE),
    more_drought_tolerant  = sum(more_drought_tolerant,  na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(total = rowSums(across(c(Norway_spruce, less_drought_tolerant,
                                  intermediate, more_drought_tolerant))),
         across(c(Norway_spruce, less_drought_tolerant,
                  intermediate, more_drought_tolerant),
                ~ .x / total * 100)) %>%
  select(-total) %>%
  pivot_longer(cols      = -year,
               names_to  = "group",
               values_to = "share") %>%
  mutate(
    group = factor(group, levels = rev(drought_cl_levels)),  # rev for y-axis order
    year  = factor(year)
  )

# ── Plot 

# get order from 2025 stem shares
drought_group_order <- func_bar_data %>%
  filter(year == "2023") %>%
  arrange(share) %>%          # ascending so top of y-axis = highest
  pull(group) %>%
  as.character()

func_bar_data <- func_bar_data %>%
  mutate(group = factor(group, levels = drought_group_order))

func_bar_data_merged <- func_bar_data %>%
  mutate(group = case_when(
    as.character(group) == "Norway_spruce" ~ "less_drought_tolerant",
    TRUE ~ as.character(group)
  )) %>%
  group_by(year, group) %>%
  summarise(share = sum(share), .groups = "drop") %>%
  mutate(group = factor(group, levels = c("more_drought_tolerant", 
                                          "intermediate", 
                                          "less_drought_tolerant")))


p_bar_drought <- ggplot(func_bar_data_merged,
                        aes(x = share, y = group,
                            fill = group, alpha = year)) +
  geom_col(position = position_dodge(width = 0.7),
           width = 0.6,
           aes(colour = factor(year))) +
  scale_fill_manual(values = drought_colors3, 
                    guide = "none") +
  scale_alpha_manual(
    name   = "Year of inventory",
    values = c("2023" = 0.45, "2025" = 1.00),
    breaks = c("2025", "2023")
  ) +
  scale_colour_manual(
    name   = "Year of inventory",
    values = c("2023" = "grey50", "2025" = "black"),
    breaks = c("2025", "2023")
  ) +
  scale_x_continuous(
    labels = scales::label_number(accuracy = 1),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  # scale_y_discrete(
  #   labels = drought_labels
  # ) +
  scale_y_discrete(labels = c(
    "less_drought_tolerant"  = "Less drought-tolerant\n(incl. Norway spruce)",
    "intermediate"           = "Intermediate",
    "more_drought_tolerant"  = "More drought-tolerant"
  )) +
  labs(x = "Stem share [%]", y = NULL) +
  theme_paper() +
  theme(
    axis.text.y      = element_text(size = 8, 
                                    hjust = 1),
    plot.margin = margin(5, 5, 5, 5),
    legend.position = "none"
  )

p_bar_drought

# p occurence drought
func_occurence_data <- func_stems_base_v2 %>%
  filter(!is.na(year)) %>%
  # merge Norway spruce into less_drought_tolerant before occurrence flags
  mutate(less_drought_tolerant = less_drought_tolerant + Norway_spruce) %>%
  
  mutate(
  #  Norway_spruce_occ     = Norway_spruce     > 0,
    less_drought_tolerant_occ = less_drought_tolerant > 0,
    intermediate_occ      = intermediate      > 0,
    more_drought_tolerant_occ  = more_drought_tolerant  > 0
  ) %>%
  group_by(year) %>%
  summarise(
   # Norway_spruce     = sum(Norway_spruce_occ,     na.rm = TRUE),
    less_drought_tolerant = sum(less_drought_tolerant_occ, na.rm = TRUE),
    intermediate      = sum(intermediate_occ,      na.rm = TRUE),
    more_drought_tolerant  = sum(more_drought_tolerant_occ,  na.rm = TRUE),
    n_plots           = n(),
    .groups = "drop"
  ) %>%
  mutate(across(c(#Norway_spruce, 
                  less_drought_tolerant,
                  intermediate, more_drought_tolerant),
                ~ .x / n_plots * 100)) %>%
  select(-n_plots) %>%
  pivot_longer(cols     = -year,
               names_to  = "group",
               values_to = "share_plots") %>%
  mutate(
    group = factor(group, levels = c("more_drought_tolerant",
                                     "intermediate",
                                     "less_drought_tolerant")),
    year  = factor(year)
  )



# # apply to both plots
# 
# func_occurence_data <- func_occurence_data %>%
#   mutate(group = factor(group, levels = drought_group_order))


p_occurence_drought <- ggplot(func_occurence_data,
                              aes(x = share_plots, y = group,
                                  fill = group, alpha = year)) +
  geom_col(position = position_dodge(width = 0.7),
           width = 0.6,
           aes(colour = factor(year))) +
  scale_fill_manual(values = drought_colors3, guide = "none") +
  scale_alpha_manual(
    name   = "Year of inventory",
    values = c("2023" = 0.45, "2025" = 1.00),
    breaks = c("2025", "2023")
  ) +
  scale_colour_manual(
    name   = "Year of inventory",
    values = c("2023" = "grey50", "2025" = "black"),
    breaks = c("2025", "2023")
  ) +
  scale_x_continuous(
    labels = scales::label_number(accuracy = 1),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  #scale_y_discrete(labels = drought_labels) +
  scale_y_discrete(labels = c(
    "less_drought_tolerant" = "Less drought-tolerant\n(incl. Norway spruce)",
    "intermediate"      = "Intermediate",
    "more_drought_tolerant"  = "More drought-tolerant"
  )) +
  labs(x = "Plot share [%]", y = NULL) +
  theme_paper() +
  theme(
    legend.position = 'none',
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    plot.margin = margin(5, 5, 5, 0)
     )

p_occurence_drought


p_combined_drought <- ggarrange(
  #p_bar, p_occurence,
  p_bar_drought, p_occurence_drought,
  #p_func_alluvial_v2,
  ncol = 2, common.legend = FALSE,
  align = "h",
  widths = c(1.5, 1),
  labels = c("[c]", "[d]"),
  font.label = list(size = 10, face = "plain"),
  label.x = 0.02,
  label.y = 1.01
)

p_combined_drought

p_species_composition








# align the axis

# Column 1: stems share - match to max of a and c
p_bar <- p_bar + coord_cartesian(xlim = c(0, 55))
p_bar_drought <- p_bar_drought + coord_cartesian(xlim = c(0, 55))

# Column 2: plot share - match to max of b and d  
p_occurence <- p_occurence + coord_cartesian(xlim = c(0, 85))
p_occurence_drought <- p_occurence_drought + coord_cartesian(xlim = c(0, 85))

# add visual lines
p_bar               <- p_bar               + 
  theme(panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3))
p_occurence         <- p_occurence         + 
  theme(panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3))
p_bar_drought       <- p_bar_drought       + 
  theme(panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3))
p_occurence_drought <- p_occurence_drought + 
  theme(panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3))


p_fig1_combined <- 
  (p_bar | p_occurence) /
  (p_bar_drought | p_occurence_drought) +
  plot_layout(heights = c(1.6, 1)) +
  plot_annotation(tag_levels = list(c("[a]", "[b]", "[c]", "[d]"))) &
  theme(
    plot.tag          = element_text(size = 10, face = "plain"),
    plot.tag.position = c(0, 1.05)   # top-left corner of each plot area
  )

p_fig1_combined

# print out tables
func_occurence_data
func_bar_data_merged




pdf("outFigsCZ/p_fig1_combined_corel.pdf", width = 7, height = 6)
print(p_fig1_combined)
dev.off()



png("outFigsCZ/p_fig1_combined_corel.png", width = 7, height = 6,
   units = 'in', res = 300)
print(p_fig1_combined)
dev.off()







### ── Climate adaptation -. drought tolerance score per plot 
# higher = more climate adapted
# use 2025 composition as the outcome (current state)

df_climate_adapt <- func_stems_base_v2 %>%
  filter(year == 2025) %>%
  mutate(
    # climate adapted = drought-tolerant + intermediate
    # climate maladapted = Picea abies + drought sensitive
    share_more_tolerant    = share_drought_tol + share_intermediate,
    share_maladapted = share_spruce + share_drought_sens
  ) %>%
  left_join(
    mng_year_wide_clean %>%
      select(plot, year, planting_intensity, anti_browsing_intensity),
    by = c("plot", "year")
  ) %>%
  mutate(
    planted = planting_intensity > 0
  )

### ── Test: is climate adaptation higher on planted plots?
wilcox.test(share_more_tolerant ~ planted, data = df_climate_adapt)

# ── Summary 
df_climate_adapt %>%
  group_by(planted) %>%
  summarise(
    n                 = n(),
    mean_adapted      = round(mean(share_more_tolerant,    na.rm = TRUE), 2),
    mean_maladapted   = round(mean(share_maladapted, na.rm = TRUE), 2),
    mean_spruce       = round(mean(share_spruce,     na.rm = TRUE), 2),
    .groups = "drop"
  )

# ── Continuous: planting intensity ~ share adapted ────────────────────────────
cor.test(~ planting_intensity + share_more_tolerant,
         data = df_climate_adapt, method = "spearman")

# ── Visualize ─────────────────────────────────────────────────────────────────
ggplot(df_climate_adapt,
       aes(x = planting_intensity, y = share_more_tolerant)) +
  geom_point(alpha = 0.5, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, color = "#1a5c1a") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
  labs(x = "Planting intensity ",
       y = "Share of more droght-tolerant stems\n(drought-tolerant + intermediate)") +
  theme_classic()




## 6b. Management intensity plot (simpler stacked bar)
fill_colors <- brewer.pal(length(intensity_levels), "YlOrRd")



## Management Subplot level -----------------------------------------------------------

df_mng_sub <- dat_overlap %>% 
  #dplyr::filter(year == "2023") %>% # keep management oionly frm 2023 for consistency
  distinct(plot, 
           subplot,
           year,
           clear,
           grndwrk,
           logging_trail,
           planting,
           anti_browsing,
           clear_intensity,           
           grndwrk_intensity,         
           logging_trail_intensity,  
           planting_intensity ,       
           anti_browsing_intensity#,   
           
  )


df_mng_plot <- df_mng_sub %>% 
  select(plot, year, 
         clear_intensity,           
         grndwrk_intensity,         
         logging_trail_intensity,  
         planting_intensity ,       
         anti_browsing_intensity) %>% 
  distinct()


mng_sub_props <- 
  df_mng_sub %>%
  # group by year???
  pivot_longer(cols = c(clear, grndwrk, logging_trail, planting, anti_browsing),
               names_to = "activity",
               values_to = "applied") %>%
  mutate(applied = replace_na(applied, 0)) %>% 
  group_by(activity, applied, year) %>%
  # View()
  summarise(n = n(), .groups = "drop") %>%
  group_by(activity) %>%
  mutate(proportion = n / sum(n)*100)

mng_sub_props


# First extract proportion for applied == 1 per activity
mng_sub_applied_order <- mng_sub_props %>%
  filter(applied == 1) %>%
  arrange(desc(proportion)) %>%
  pull(activity) %>% 
  unique()


# Prepare data for diverging bar plot
mng_sub_conv <-  mng_sub_props %>%
  mutate(proportion = ifelse(applied == 0, -proportion, proportion),
         applied = ifelse(applied == 1, "Presence", "Absence")) %>% 
  arrange(desc(proportion)) %>% 
  mutate(activity = factor(activity, levels = rev(mng_sub_applied_order))) #%>%

#library(forcats)

activity_labels <- c(
  "clear"         = "Salvage logging",
  "grndwrk"       = "Soil\npreparation", # "Groundwork", #
  "planting"      = "Planting",
  "anti_browsing" = "Browsing\nprotection",
  "logging_trail" = "Logging trail"
)

# Create diverging bar plot - need to check for divide where site is salvage logging = 1 in 2023 but 0 in 2025
p_manag_subplot_bin <- ggplot(mng_sub_conv, aes(x = proportion, y = activity, fill = applied)) +
  geom_col(width = 0.2, col = 'black') +
  scale_x_continuous(#labels = scales::percent_format(accuracy = 1),
    breaks = seq(-100, 100, 50),
    limits = c(-100, 100),
    labels = function(x) paste0(abs(x), "%")) +
  scale_fill_manual(values = c("Presence" = "red", 
                               "Absence" = "darkgreen")) +
  scale_y_discrete(labels = activity_labels) +
  geom_vline(xintercept = 0, color = 'darkgrey', lty = 'dashed')+
  labs(x = "Share of subplots [%]", 
       y = "",
       title = "",
       fill = "") +
  theme_classic2() +
  facet_grid(.~year) +
  annotate("text", x = -80, y = 5.5, label = "Absence", hjust = 0, size = 2.5, fontface = "bold") +
  annotate("text", x =  80, y = 5.5, label = "Presence",     hjust = 1, size = 2.5, fontface = "bold") +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 10, face = "italic"),
        legend.position = "none",
        text = element_text(size = 10))


p_manag_subplot_bin

ggsave("outFigsCZ/p_manag_subplot_bin.png",
       p_manag_subplot_bin,
       width = 6, height = 3, dpi = 300, bg = "white")




# 
### Plot level: binary  ------------------------------------
df_master_mng_intensity <- dat_overlap %>% 
  #dplyr::filter(year == "2023") %>% # keep management oionly frm 2023 for consistency
  distinct(plot, year,
           # intensities
           clear_intensity,           
           grndwrk_intensity,         
           logging_trail_intensity,  
           planting_intensity ,      
           anti_browsing_intensity
           
  )
nrow(df_master_mng_intensity)

mng_intensity_props <- 
  df_master_mng_intensity %>%
  pivot_longer(cols = c(clear_intensity,           
                        grndwrk_intensity,         
                        logging_trail_intensity,  
                        planting_intensity ,       
                        anti_browsing_intensity
  ),
  names_to = "activity",
  values_to = "applied") %>%
  group_by(activity, applied, year) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(activity) %>%
  mutate(proportion = n / sum(n)*100)

mng_intensity_props

mng_intensity_props <- mng_intensity_props %>%
  mutate(
    intensity_class = cut(
      applied,
      breaks = c(-Inf, 0.19, 0.39, 0.59, 0.79, Inf),
      labels = c("0–19", "20–39", "40–59", "60–79", "80–100"),
      right = TRUE
    ),
    intensity_binary = case_when(
      intensity_class == "0–19" ~ "no",
      TRUE ~ "yes"
    )
  )


# prepare for binary classifucation  - need to group first, as I have two years
mng_sub_conv <- mng_intensity_props %>%
  mutate(
    intensity_binary = factor(intensity_binary, levels = c('no', 'yes')),
    intensity_class = factor(intensity_class, levels = intensity_levels)
  ) %>% 
  group_by(activity, intensity_binary) %>% 
  summarise(proportion = sum(proportion, na.rm = T))

# prepare for intensity classification
mng_sub_intensity <- mng_intensity_props %>%
  mutate(
    intensity_binary = factor(intensity_binary, levels = c('no', 'yes')),
    intensity_class = factor(intensity_class, levels = intensity_levels)#,
    #activity = factor(activity, levels = applied_mng_intens_order)
  ) %>% 
  group_by(activity, intensity_class) %>% 
  summarise(proportion = sum(proportion, na.rm = T))


# define colors 
fill_colors <- brewer.pal(length(intensity_levels), "YlOrRd")

# for binary: Flip "no" values to negative
mng_sub_conv_plot <- mng_sub_conv %>%
  mutate(proportion_plot = if_else(intensity_binary == "no", -proportion, proportion))

# for intensity - flip low intensity to left side of the plot
mng_shifted <- mng_sub_intensity %>%
  mutate(
    intensity_class = factor(intensity_class, levels = intensity_levels),
    proportion_shifted = if_else(intensity_class %in% low_classes, -proportion, proportion),
    # reverse class order for right-hand side only
    intensity_class_plot = fct_relevel(
      intensity_class,
      c("80–100","60–79", "40–59","0–19","20–39" )
    ),
    activity = factor(activity, levels = rev(c(
      "clear_intensity",
      "grndwrk_intensity",      
      "planting_intensity",     
      "anti_browsing_intensity",
      "logging_trail_intensity"
    )))
  )


activity_intens_labels <- c(
  "clear_intensity" = "Salvage\nlogging",
  "grndwrk_intensity" =  "Soil\npreparation", #"Groundwork", 
  "planting_intensity" = "Planting",
  "anti_browsing_intensity" = "Browsing\nprotection"#,
  #"logging_trail_intensity" = "Logging trail"
)

p_management_bin_plot <- mng_sub_conv_plot %>% 
  filter(activity != "logging_trail_intensity") %>% 
  droplevels(.) %>% 
  ggplot(aes(x = proportion_plot, 
             y = activity,
             fill = intensity_binary )) +
  geom_col(width = 0.2, color = "black") +
  scale_fill_manual(values =  c("no" = "forestgreen", "yes" = "red")#,
                    #name = "Intensity class",
                    #breaks = intensity_levels
  ) +
  geom_vline(xintercept = 0, color = "grey", 
             linewidth = 0.8, lty = 'dashed') +
  ylab('') +
  scale_y_discrete(labels = activity_intens_labels) +   # 👈 this does the relabeling
  scale_x_continuous(labels = abs, name = "Plots share [%]") +
  annotate("text", x = -60, y = 4.5, label = "Not Applied", hjust = 0, size = 2.5, fontface = "bold") +
  annotate("text", x =  80, y = 4.5, label = "Applied",     hjust = 1, size = 2.5, fontface = "bold") +
  theme_classic2() +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 8),
    panel.grid.major.y = element_blank()
  )

p_management_bin_plot


ggsave("outFigsCZ/p_management_bin_plot.png",
       p_management_bin_plot,
       width = 7, height = 3.5, device = "png", bg = "white")




p_management_intensity_plot <- mng_shifted %>% 
  filter(activity != "logging_trail_intensity") %>% 
  droplevels(.) %>% 
  ggplot(aes(x = proportion_shifted, 
             y = activity,
             fill = intensity_class_plot)) +
  geom_vline(xintercept = 0, color = "grey", 
             linewidth = 0.5, lty = 'dashed') +
  geom_col(width = 0.4, color = "black") +
  scale_fill_manual(values = fill_colors, name = "Intensity class",
                    breaks = intensity_levels) +
  ylab('') +
  scale_y_discrete(labels = activity_intens_labels) +   # 👈 this does the relabeling
  scale_x_continuous(labels = abs, name = "Plots share [%]") +
  annotate("text", x = -80, y = 4.5, label = "Low intensity", hjust = 0, size = 2.5, fontface = "bold") +
  annotate("text", x =  80, y = 4.5, label = "High intensity",     hjust = 1, size = 2.5, fontface = "bold") +
  theme_classic2() +
  theme(
    legend.position = "right",
    axis.text.y = element_text(size = 10),
    panel.grid.major.y = element_blank()
  )

p_management_intensity_plot


p_management_intensity_plot_no_soil_preps <- mng_shifted %>% 
  filter(!activity  %in% c( "logging_trail_intensity", "grndwrk_intensity")) %>% 
  droplevels(.) %>% 
  ggplot(aes(x = proportion_shifted, 
             y = activity,
             fill = intensity_class_plot)) +
  geom_vline(xintercept = 0, color = "grey", 
             linewidth = 0.5, lty = 'dashed') +
  geom_col(width = 0.4, color = "black") +
  scale_fill_manual(values = fill_colors, name = "Intensity class",
                    breaks = intensity_levels) +
  ylab('') +
  scale_y_discrete(labels = activity_intens_labels) +   # 👈 this does the relabeling
  scale_x_continuous(labels = abs, name = "Plots share [%]") +
  annotate("text", x = -80, y = 3.5, label = "Low intensity", hjust = 0, size = 2.5, fontface = "bold") +
  annotate("text", x =  80, y = 3.5, label = "High intensity",     hjust = 1, size = 2.5, fontface = "bold") +
  theme_classic2() +
  theme(
    legend.position = "right",
    axis.text.y = element_text(size = 10),
    panel.grid.major.y = element_blank()
  )

p_management_intensity_plot_no_soil_preps

ggsave("outFigsCZ/p_management_intensity_no_soil_prep.png",
       p_management_intensity_plot_no_soil_preps,
       width = 7, height = 3.5, dpi = 300, bg = "white")

ggsave("outFigsCZ/p_management_intensity_no_soil_prep.svg",
       p_management_intensity_plot_no_soil_preps,
       width = 7, height = 3.5, device = "svg", bg = "white")



# make management intensity plot simpler
p_management_intensity_plot_simpler <- 
  mng_shifted %>% 
  filter(activity != "logging_trail_intensity") %>% 
  droplevels(.) %>%
  mutate(intensity_class_plot = factor(intensity_class, 
                                       levels = rev(intensity_levels))) %>%  # ← fix here
  ggplot(aes(x = proportion , 
             y = activity,
             fill = intensity_class_plot)) +
  geom_vline(xintercept = c(25,50,75), color = "grey80", linewidth = 0.5, lty = "dashed")+ # ← add
   geom_col(width = 0.4, color = "black") +
  scale_fill_manual(values = fill_colors, 
                    name = "Management intensity\nclass",
                    breaks = intensity_levels) +
  ylab('') +
  scale_y_discrete(labels = activity_intens_labels) +   # 👈 this does the relabeling
  scale_x_continuous(labels = abs, 
                     name = "Plots share [%]") +
  theme_classic2(base_size = 10) +
  theme(
    legend.position    = "right",
    legend.title       = element_text(size = 9),   # matches p_occurence
    legend.text        = element_text(size = 8),   # matches p_occurence
    legend.key.width   = unit(1, "lines"),          # matches p_occurence
    legend.key.height  = unit(0.4, "lines"),        # matches p_occurence
    axis.text.y        = element_text(size = 8),   # matches p_bar axis.text
    axis.text.x        = element_text(size = 8),
    axis.title.x       = element_text(size = 8),   # matches p_bar axis.title
    panel.grid.major.y = element_blank()
  )

p_management_intensity_plot_simpler

ggsave("outFigsCZ/p_management_intensity_plot_simpler.png",
       p_management_intensity_plot_simpler,
       width = 7, height = 3.5, device = "png", bg = "white")



# Summarize counts per class
intensity_class_summary_counts <- mng_intensity_props %>%
  group_by(activity, intensity_class) %>%
  summarise(n_plots = sum(n), .groups = "drop")

#Full class breakdown with % and formatted "n (%)"
intensity_class_summary_percent <- intensity_class_summary_counts %>%
  group_by(activity) %>%
  mutate(share = round(100 * n_plots / sum(n_plots), 1)) %>%
  unite(col = "value", n_plots, share, sep = " (") %>%
  mutate(value = paste0(value, "%)")) %>%
  pivot_wider(names_from = intensity_class, values_from = value)

# Add low/high total columns (counts + %)
low_high_summary <- intensity_class_summary_counts %>%
  mutate(group = case_when(
    intensity_class %in% c("0–19", "20–39") ~ "Low",
    intensity_class %in% c("40–59", "60–79", "80–100") ~ "High"
  )) %>%
  group_by(activity, group) %>%
  summarise(n_plots = sum(n_plots), .groups = "drop") %>%
  group_by(activity) %>%
  mutate(share = round(100 * n_plots / sum(n_plots), 1)) %>%
  unite(col = "value", n_plots, share, sep = " (") %>%
  mutate(value = paste0(value, "%)")) %>%
  pivot_wider(names_from = group, values_from = value)

# Combine and sort by High intensity count
intensity_class_summary_final <- intensity_class_summary_percent %>%
  left_join(low_high_summary, by = "activity") %>%
  mutate(
    high_n = as.numeric(str_extract(High, "^[0-9]+"))  # extract count before "("
  ) %>%
  arrange(desc(high_n)) %>%
  select(-high_n)  # optional: remove helper column

# View final table
intensity_class_summary_final 






## Disturbance history ---------------------------------------
plot_context_chars <- df %>%
  dplyr::select(plot, year, status, disturbance_year, forest_year,
                disturbance_length, time_snc_full_disturbance, time_snc_part_disturbance,
                planting_intensity, clear_intensity, grndwrk_intensity,
                logging_trail_intensity, anti_browsing_intensity) %>%
  distinct() %>%
  mutate(disturbance_year = case_when(disturbance_year < 2018 ~ 2018,
                                      disturbance_year > 2022 ~ 2022,
                                      TRUE ~ disturbance_year),
         time_since_disturbance = year - disturbance_year)

summary_disturbance_year <- plot_context_chars %>%
  count(disturbance_year, name = "n") %>%
  mutate(share = round(100 * n / sum(n), 1))

summary_time_since <- plot_context_chars %>%
  count(time_since_disturbance, name = "n") %>%
  mutate(share = round(100 * n / sum(n), 1))

p_hist_dist_year <- plot_context_chars %>%
  count(disturbance_year) %>%
  ggplot(aes(x = disturbance_year, y = n)) +
  geom_col(fill = "grey80", color = "black", width = 0.8) +
  scale_x_continuous(breaks = seq(2018, 2022, 2)) +
  labs(x = "Disturbance Year\n", y = "Number of Plots [#]") +
  theme_classic2() +
  theme(axis.text = element_text(size = 8), axis.title = element_text(size = 8))

p_hist_time_since_dist <- plot_context_chars %>%
  count(time_since_disturbance) %>%
  ggplot(aes(x = time_since_disturbance, y = n)) +
  geom_col(fill = "grey80", color = "black", width = 0.8) +
  labs(x = "Time since disturbance\n[years]", y = "Number of Plots [#]") +
  theme_classic2() +
  theme(axis.text = element_text(size = 8), axis.title = element_text(size = 8))

p_combined_disturb_fig <- ggarrange(
  p_hist_dist_year, p_hist_time_since_dist,
  labels = c("[a]", "[b]"),
  font.label = list(size = 10, face = "plain"),
  widths = c(0.9, 1.1), ncol = 2, nrow = 1
)

p_combined_management_intens <- ggarrange(
  p_combined_disturb_fig,
  p_management_intensity_plot_simpler,
  labels = c(" ", "[c]"),
  font.label = list(size = 10, face = "plain"),
  ncol = 1, nrow = 2,
  heights = c(1.2, 1.2)
)

plot_df_cz %>% 
  summarise(
    mean_jaccard = mean(beta_jaccard_mean, na.rm = TRUE),
    median_jaccard = median(beta_jaccard_mean, na.rm = TRUE)
  )


## Compare how plots changed between 2023 and 2025 -----------------------------------

# variables to show (names = columns in plot_df_cz, values = panel titles)
vars_to_compare_23_25 <- c(
                 dens_ha           = "Stem density [stems/ha]",
                 sp_richness       = "Species richness [#]",
                 effective_numbers = "Effective species [#]",
                 mean_hgt          = "Mean height [m]",
                 cv_hgt_pos        = "CV of height [-]",
                 
                 spruce_share      = "Norway spruce share [-]",
                 CWM_drought       = "CWM drought tolerance",
                 CWM_shade         = "CWM shade tolerance",
                 beta_bray_mean    = "Beta diversity (Bray-Curtis)",
                 beta_jaccard_mean = "Beta diversity (Jaccard)")


# make a table to compare selected inndicators over time. remove the plots and pairs that have in any values NA (eg are empty)
# as then the wilcox paired test fails.
df_vars_time_compare <- plot_df_cz %>%
  filter(plot %in% plots_with_both_5) %>%
  mutate(across(c(mean_hgt, cv_hgt_pos, effective_numbers),
                ~ if_else(dens_ha == 0, NA_real_, .x))) %>%
  select(plot, year_f, all_of(names(vars_to_compare_23_25))) %>%
  pivot_longer(-c(plot, year_f), names_to = "var", values_to = "value") %>%
  group_by(plot, var) %>%
  filter(n() == 2, !any(is.na(value))) %>%
  ungroup() %>%
  arrange(var, year_f, plot) %>%
  mutate(var = factor(var, levels = names(vars_to_compare_23_25),
                    labels = vars_to_compare_23_25))

p_time_compare_vars <- ggplot(df_vars_time_compare,
                         aes(year_f, 
                             value, 
                             fill = year_f)) +
  geom_boxplot(width = 0.5, 
               outlier.shape = NA, 
               alpha = 0.6) +
  geom_line(aes(group = plot), 
            colour = "grey40", 
            alpha = 0.25, 
            linewidth = 0.3) +
  geom_point(size = 0.9, alpha = 0.6) +
  ggpubr::stat_compare_means(method = "wilcox.test", paired = TRUE,
                             label = "p.format", 
                             label.x.npc = "centre",
                             label.y.npc = "top", vjust = 1, size = 3) +
  facet_wrap(~ var, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("2023" = "grey80", "2025" = "grey40"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +   # room for the p-value
  labs(x = "Year of inventory", y = NULL) +
  theme_paper()
p_time_compare_vars


# compare species turnover between plots and years 

ggsave("outFigsCZ/p_time_compare_vars.png",
       p_time_compare_vars,
       width = 7, height = 3.5, device = "png", bg = "white")

# have i found the same plots bwteen years?
df_pair_rho <- df_vars_time_compare %>%
  pivot_wider(names_from = year_f, values_from = value, names_prefix = "y") %>%
  group_by(var) %>%
  summarise(n = n(), rho = cor(y2023, y2025, method = "spearman"), .groups = "drop")
df_pair_rho

p_correlation_plots_over_years <- df_vars_time_compare %>%
  pivot_wider(names_from = year_f, values_from = value, names_prefix = "y") %>%
  ggplot(aes(y2023, y2025)) +
  geom_abline(colour = "red") +
  geom_point(alpha = 0.5, size = 1) +
  geom_label(data = df_pair_rho %>% 
               mutate(lab = paste0("rho = ", 
                                   sprintf("%.2f", rho), "\nn = ", n)),
             aes(x = -Inf, 
                 y = Inf, 
                 label = lab),
             hjust = -0.05, 
             vjust = 1.1, 
             size = 3,
             fill = "white", alpha = 0.85, linewidth = 0,
             inherit.aes = FALSE) +
  facet_wrap(~ var, scales = "free") +
  labs(x = "2023", y = "2025") +
  theme_paper()

ggsave("outFigsCZ/p_correlation_plots_over_years.png",
       p_correlation_plots_over_years,
       width = 7, height = 7, device = "png", bg = "white")

# see species turnover - between years 

# 1) stems per plot x species x year (only species that really occur)
df_species_stems_plot_year <- dat_overlap %>%
  mutate(plot = as.character(plot),
         n    = coalesce(n, 0L)) %>%
  filter(plot %in% plots_with_both_5,
         !is.na(species), !(species %in% c("", "ots1"))) %>%
  group_by(plot, year, species) %>%
  summarise(stems = sum(n), .groups = "drop") %>%
  filter(stems > 0)

# 2) one row per plot x species with stems in both years (0 = absent)
df_species_change_plot <- df_species_stems_plot_year %>%
  pivot_wider(names_from = year, 
              values_from = stems,
              names_prefix = "stems_", 
              values_fill = 0)

# 3) turnover summary per plot (plots without any species in both years are kept, with 0)
df_turnover_per_plot <- tibble(plot = plots_with_both_5) %>%
  left_join(
    df_species_change_plot %>%
      group_by(plot) %>%
      summarise(n_species_2023   = sum(stems_2023 > 0),
                n_species_2025   = sum(stems_2025 > 0),
                n_species_kept   = sum(stems_2023 > 0 & stems_2025 > 0),
                n_species_gained = sum(stems_2023 == 0 & stems_2025 > 0),
                n_species_lost   = sum(stems_2023 > 0 & stems_2025 == 0),
                .groups = "drop"),
    by = "plot") %>%
  mutate(across(starts_with("n_species"), ~ coalesce(.x, 0L)),
         n_species_total       = n_species_kept + n_species_gained + n_species_lost,
         jacc_dissim = if_else(n_species_total == 0, NA_real_,
                                         (n_species_gained + n_species_lost) / n_species_total))

# checks
nrow(df_turnover_per_plot)                                   # = length(plots_with_both_5)
summary(df_turnover_per_plot)
sum(df_turnover_per_plot$n_species_total == 0)               # plots with no species in either year

print(df_turnover_per_plot)

# 4) Bray-Curtis per plot (abundance-weighted) + Jaccard excluding rare species - calcultaed for 
bc_per_plot <- df_species_change_plot %>%
  group_by(plot) %>%
  summarise(
    bray_curtis = if_else(sum(stems_2023 + stems_2025) == 0, NA_real_,
                          sum(abs(stems_2023 - stems_2025)) / sum(stems_2023 + stems_2025)),
    # Jaccard using only species with >= 3 stems in the year they occur
    jacc_common = {
      a <- stems_2023 >= 3; b <- stems_2025 >= 3
      if (sum(a | b) == 0) NA_real_ else sum(xor(a, b)) / sum(a | b)
    },
    .groups = "drop")

df_turnover_per_plot <- df_turnover_per_plot %>% left_join(bc_per_plot, by = "plot")

df_turnover_per_plot %>%
  summarise(across(c(jacc_dissim, jacc_common, bray_curtis),
                   list(median = ~median(.x, na.rm = TRUE),
                        q25 = ~quantile(.x, 0.25, na.rm = TRUE),
                        q75 = ~quantile(.x, 0.75, na.rm = TRUE))))




#  Models (GAMs) -----------------------------------------------
# All GAMs: REML, random effect s(plot_id, bs="re")
# Families: tw(log) continuous, nb(log) counts, binomial(logit) binary

# make trully cross scale: get management intensity on pot level, 
# management binary on subplot level

## ── Prepare cross-scale data  --------------- ─
# subplot level: use subplot binary management
# plot level:    use plot intensity management
# both in one dataset with level as factor

# ── Step 1: get subplot-level response variables + binary management ──────────
# both_levels_cz subplot rows already have the response variables (mean_hgt etc.)
# but we need to add binary management from dat_overlap

# get binary management per subplot - as management is trully recorded on subplot level as 0,1
mng_subplot_binary <- dat_regen %>% # from full data, not only overlaps
  #filter(status == "both") %>%
  distinct(plot, subplot, year, planting, anti_browsing, grndwrk) %>%
  rename(
    plot_id           = plot,
    planting_bin      = planting,
    anti_browsing_bin = anti_browsing#,
   # grndwrk_bin       = grndwrk
  ) %>%
  mutate(plot_id = factor(plot_id))

# ── Step 2: join binary management to subplot rows in both_levels_cz ──────────
# NOTE on missing data: 5 of 1665 subplot rows (plot 26_134, year 2025) have
# no raw planting/anti_browsing/grndwrk record in dat_regen (NA in field plot -now it reads it from 
# management intensityand binarizes it. For 26_134 this
# resolves to 0 for all three variables, consistent with its recorded
# intensity of 0.
both_levels_crossscale <- both_levels_cz %>%
  rename(subplot = ID) %>%
  left_join(mng_subplot_binary,
            by = c("plot_id", "subplot", "year")) %>%
  mutate(
    # subplot level: use binary (0/1) from dat_overlap; if missing, binarize
    # the plot's own recorded intensity instead of assuming 0
    # plot level: use intensity (0-1) already in both_levels_cz
    planting_pred = case_when(
      level == "subplot" & !is.na(planting_bin) ~ as.numeric(planting_bin),
      level == "subplot" & is.na(planting_bin)  ~ as.numeric(planting_intensity > 0),
      level == "plot"                            ~ planting_intensity,
      TRUE                                       ~ planting_intensity
    ),
    browsing_pred = case_when(
      level == "subplot" & !is.na(anti_browsing_bin) ~ as.numeric(anti_browsing_bin),
      level == "subplot" & is.na(anti_browsing_bin)  ~ as.numeric(anti_browsing_intensity > 0),
      level == "plot"                                 ~ anti_browsing_intensity,
      TRUE                                            ~ anti_browsing_intensity
    )
  )

# if plots are empty, change the placeholder to be NA 
both_levels_crossscale <- cap_tsd(both_levels_crossscale) %>%
  mutate(across(c(effective_numbers, mean_hgt, cv_hgt_pos),
                ~ if_else(dens_ha == 0, NA_real_, .x)),
         # CV = 1e-4 is a placeholder for "no height variation / undefined" - if tehre is only 1 stem, then there is no variation
         cv_hgt_pos = if_else(cv_hgt_pos < 0.01, NA_real_, cv_hgt_pos))


# any missing management??
both_levels_crossscale %>%
  filter(level == "subplot") %>%
  summarise(
    n_subplot_rows   = n(),
    n_missing_binary = sum(is.na(planting_bin)),
    pct_missing      = round(100 * mean(is.na(planting_bin)), 1),
    n_fallback_used  = sum(is.na(planting_bin))  # these got planting_intensity instead of 0/1
  )

# and, if any exist, check whether they cluster in one year / one set of plots
both_levels_crossscale %>%
  filter(level == "subplot", is.na(planting_bin)) %>%
  count(year, plot_id) %>%
  arrange(desc(n))


both_levels_crossscale |> 
  dplyr::filter(plot_id == "26_134")

# does dat_regen even have subplot rows for this plot/year?
dat_regen %>%
  filter(plot == "26_134") %>%
  distinct(plot, subplot, year, planting, planting_intensity)


# check counts
both_levels_crossscale %>%
  filter(level == "subplot") %>%
  count(planting_pred)

both_levels_crossscale %>%
  filter(level == "subplot") %>%
  count(browsing_pred)


###### get management at subplot level -----------------
### Managemnet - contingency table ------------------------------------------

sub_ct <- both_levels_crossscale %>%
  filter(level == "subplot") %>%
  mutate(
    planting = if_else(planting_pred == 1, "Planting", "No planting"),
    browsing = if_else(browsing_pred == 1, "Browsing protection", "No browsing protection")
  ) %>%
  count(planting, browsing, name = "n") %>%
  mutate(
    share = round(100 * n / sum(n), 1),
    `n (share %)` = paste0(n, " (", share, "%)")
  )

# 2 x 2 table with row/column totals
tab_sub <- sub_ct %>%
  select(planting, browsing, `n (share %)`) %>%
  pivot_wider(names_from = browsing, values_from = `n (share %)`) %>%
  left_join(
    sub_ct %>% group_by(planting) %>%
      summarise(Total = paste0(sum(n), " (", round(100*sum(n)/sum(sub_ct$n), 1), "%)")),
    by = "planting"
  ) %>%
  rename(` ` = planting)

# add column totals row
tot <- sub_ct %>% group_by(browsing) %>%
  summarise(v = paste0(sum(n), " (", round(100*sum(n)/sum(sub_ct$n), 1), "%)")) %>%
  pivot_wider(names_from = browsing, values_from = v) %>%
  mutate(` ` = "Total", Total = paste0(sum(sub_ct$n), " (100%)"))

tab_sub <- bind_rows(tab_sub, tot)
tab_sub
tab_nice <- tab_sub %>%
  transmute(
    Planting = c("Yes", "No", "Total")[match(` `, c("Planting", "No planting", "Total"))],
    Yes   = `Browsing protection`,
    No    = `No browsing protection`,
    Total = Total
  ) %>%
  arrange(factor(Planting, levels = c("Yes", "No", "Total")))


b_thick <- flextable::fp_border_default(width = 1.5)
b_thin  <- flextable::fp_border_default(width = 0.75)

ft <- flextable(tab_nice) %>%
  add_header_row(values = c("", "Browsing protection", ""), colwidths = c(1, 2, 1)) %>%
  set_header_labels(Planting = "Planting") %>%
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "body") %>%
  bold(part = "header") %>%
  bold(i = 3, part = "body") %>%
  bold(j = 4, part = "body") %>%
  hline_top(border = b_thick, part = "all") %>%
  hline_bottom(border = b_thick, part = "body") %>%
  hline(i = 1, border = b_thin, part = "header") %>%
  autofit()

save_as_docx(ft, path = "outTable/subplot_management_contingency.docx")



# get the average heights on plot level per year and meadian and IQR
plot_height_summary <- both_levels_crossscale[
  level == "plot",
  .(
    n          = .N,
    mean_hgt   = mean(mean_hgt, na.rm = TRUE),
    median_hgt = median(mean_hgt, na.rm = TRUE),
    q1         = quantile(mean_hgt, 0.25, na.rm = TRUE),
    q3         = quantile(mean_hgt, 0.75, na.rm = TRUE),
    iqr_hgt    = IQR(mean_hgt, na.rm = TRUE)
  ),
  by = year
][order(year)]

plot_height_summary

plot_height_summary[, `:=`(
  iqr_median_ratio = iqr_hgt / median_hgt,
  iqr_mean_ratio   = iqr_hgt / mean_hgt
)]


plot_height_summary

# check levene test to analyze teh sperad of values between years
# car::leveneTest(mean_hgt ~ factor(year), data = both_levels_crossscale[level == "plot"])

##  Share adapted at plot level -----------

# Test share adapted
func_stems_base_all <- dat_regen_func %>%
  mutate(func_group_drought = replace_na(as.character(func_group_drought), 
                                         "other")) %>%
  group_by(plot, year, time_snc_full_disturbance, func_group_drought) %>%
  summarise(stems = sum(n, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from  = func_group_drought,
              values_from = stems,
              values_fill = 0) %>%
  compute_func_shares_v2()


# calculate climate adaptation on plot level (as having 1-2 species per subplot level will be not representative for community level)
share_more_tolerant_plot <- func_stems_base_all %>%
  mutate(
    share_more_tolerant    = share_drought_tol + share_intermediate,
    share_maladapted = share_spruce + share_drought_sens
  ) %>%
  select(plot, year, time_snc_full_disturbance, 
         share_more_tolerant, share_maladapted, share_spruce) %>%
  mutate(
    plot_id = factor(plot),
    year_f  = factor(year)
  ) %>%
  left_join(
    both_levels_cz %>%
      filter(level == "plot") %>%
      select(plot_id, year, planting_intensity, anti_browsing_intensity,
             grndwrk_intensity) %>%
      distinct(),
    by = c("plot_id", "year")
  ) %>% 
  mutate(  # bound between 0-1
    share_more_tolerant_adj = case_when(
      share_more_tolerant == 0 ~ 0.001,
      share_more_tolerant == 1 ~ 0.999,
      TRUE               ~ share_more_tolerant
    )
  )



## Spruce shares at plot level -------------------------
spruce_share_plot <- both_levels_cz %>%
  filter(level == "plot") %>%
  select(plot_id, year, year_f, time_snc_full_disturbance,
         spruce_share, planting_intensity, anti_browsing_intensity,
         grndwrk_intensity) %>%
  distinct() %>%
  mutate(
    plot = as.character(plot_id),
    # squeeze for beta family
    spruce_share_adj = case_when(
      spruce_share == 0  ~ 0.001,
      spruce_share == 1  ~ 0.999,
      is.na(spruce_share) ~ NA_real_,
      TRUE               ~ spruce_share
    )
  ) %>%
  filter(!is.na(spruce_share_adj))

# clamp beta values to fall between 0.001-0.999 (instead of 0 and 1)
df_beta_bray_model <- plot_df_cz %>%
  filter(!is.na(beta_bray_mean)) %>%
  mutate(beta_bray_clamped = pmin(pmax(beta_bray_mean, 0.001), 0.999))



## collinearity check -----------------------
# ── Plot level ────────────────────────────────────────────────────────────────
cor.test(~ planting_intensity + anti_browsing_intensity,
         data = both_levels_cz %>% filter(level == "plot"),
         method = "spearman")

# ── Subplot level ─────────────────────────────────────────────────────────────
cor.test(~ planting_pred + browsing_pred,
         data = both_levels_crossscale %>% filter(level == "subplot"),
         method = "spearman")

# ── Full dataset (both levels) 
cor.test(~ planting_pred + browsing_pred,
         data = both_levels_crossscale,
         method = "spearman")





# Model comparison: browsing include or not? --------------------------------
# check wheather including browisng protection along with planing is actualy meaningful
# create models - only planting, only browsing, both effects and and tehir interaction 
# -> Yes, I should include browsing on cross scale analysis!!

# derive coordinates


# plot centre = mean of its subplot coordinates (EPSG:3035, metres), one row per plot
plot_coords <- dat_regen %>%
  distinct(plot, subplot, year, x, y) %>%            # one row per subplot × year
  group_by(plot_id = as.character(plot)) %>%
  summarise(x = mean(x, na.rm = TRUE),
            y = mean(y, na.rm = TRUE),
            .groups = "drop")

nrow(plot_coords)          # should be 209 unique plots (208 + 26_134)
anyNA(plot_coords)         # FALSE


# add elevation data
# 1) plot_coords already exists above this point -------------------------------------------
# elevation at plot centres
dem              <- terra::rast("raw/dem/dem_Czechia.tif")
pc_v             <- terra::vect(plot_coords, geom = c("x", "y"), crs = "EPSG:3035")
plot_coords$elev <- terra::extract(dem, terra::project(pc_v, terra::crs(dem)))[, 2]

summary(plot_coords$elev)          # expect ~210-837 m
anyNA(plot_coords$elev)            # FALSE

plot_coords <- plot_coords %>%
  mutate(elev_100 = (elev - mean(elev, na.rm = TRUE)) / 100)   # centred, per 100 m

# 2) helpers ---------------------------------------------------------------------------------
# add plot coordinates (only if x, y are missing)
add_xy <- function(d) {
  if (all(c("x", "y") %in% names(d))) return(d)
  d %>%
    mutate(.plot_key = as.character(plot_id)) %>%
    left_join(plot_coords %>% transmute(.plot_key = as.character(plot_id), x, y),
              by = ".plot_key") %>%
    select(-.plot_key)
}

# add centred elevation (per 100 m) to any data frame with plot_id
add_elev <- function(d) {
  if ("elev_100" %in% names(d)) return(d)
  d %>%
    mutate(.plot_key = as.character(plot_id)) %>%
    left_join(plot_coords %>% transmute(.plot_key = as.character(plot_id), elev_100),
              by = ".plot_key") %>%
    select(-.plot_key)
}

# 3) add elevation to the datasets built earlier in the script ----------------------------------
both_levels_crossscale <- add_elev(both_levels_crossscale)
df_beta_bray_model     <- add_elev(df_beta_bray_model)

# 4) binomial share data ---------------------------------------------------------------------------
df_share_counts <- func_stems_base_all %>%
  filter(total_stems > 0) %>%
  mutate(plot_id = factor(plot), year_f = factor(year),
         stems_spruce        = Norway_spruce,
         stems_more_tolerant = more_drought_tolerant + intermediate) %>%
  left_join(both_levels_cz %>% filter(level == "plot") %>%
              select(plot_id, year, planting_intensity, anti_browsing_intensity) %>% distinct(),
            by = c("plot_id", "year")) %>%
  add_xy() %>%
  add_elev()




fit_share_binomial <- function(stems_col, k_tsd = 4, spatial = TRUE, k_spatial = 20) {
  spatial_part <- if (spatial) paste0(" + s(x, y, bs = 'tp', k = ", k_spatial, ")") else ""
  f <- as.formula(paste0("cbind(", stems_col, ", total_stems - ", stems_col, ") ~ ",
                         "planting_intensity + anti_browsing_intensity + elev_100 + ",
                         "s(time_snc_full_disturbance, k = ", k_tsd, ") + ",
                         "year_f + s(plot_id, bs = 're')", spatial_part))
  do.call(mgcv::gam, list(formula = f, data = df_share_counts,
                          family = quasibinomial(), method = "REML"))
}



# 5) check: all must be 0
sapply(list(cross = both_levels_crossscale, bray = df_beta_bray_model, share = df_share_counts),
       function(d) sum(is.na(d$elev_100)))

# 6) share models (your fit_share_binomial() stays exactly as you have it, with elev_100)
m_spruce_binom   <- fit_share_binomial("stems_spruce",         spatial = TRUE)
m_tolerant_binom <- fit_share_binomial("stems_more_tolerant",  spatial = TRUE)
m_spruce_binom_nospatial   <- fit_share_binomial("stems_spruce",         spatial = FALSE)
m_tolerant_binom_nospatial <- fit_share_binomial("stems_more_tolerant",  spatial = FALSE)




spruce_plot_df <- df_share_counts %>%
  mutate(share = 100 * stems_spruce / total_stems) %>%
  select(plot_id, year_f, share, planting_intensity, anti_browsing_intensity) %>%
  pivot_longer(c(planting_intensity, anti_browsing_intensity),
               names_to = "measure", values_to = "intensity") %>%
  mutate(
    measure   = recode(measure, planting_intensity = "Planting",
                       anti_browsing_intensity = "Browsing protection"),
    intensity = factor(round(intensity, 1))
  )



p_spruce_by_intensity <- spruce_plot_df |> 
  mutate(
    intensity = as.numeric(as.character(intensity)),
    intensity = if_else(near(intensity, 0.5), 0.4, intensity),
    intensity = if_else(near(intensity, 0.75), 0.6, intensity),
    intensity = factor(round(intensity, 1))
  ) |> 
  ggplot(aes(intensity, share)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90", width = 0.6) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.5, size = 1.3, colour = "darkgreen") +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2, fill = "red") +
  stat_summary(fun.data = function(x) data.frame(y = 108, label = length(x)), geom = "text", size = 3) +
  facet_wrap(~ measure, nrow = 1) +
  coord_cartesian(ylim = c(0, 110)) +
  labs(x = "Management intensity (share of subplots managed)",
       y = "Norway spruce share [%]") +
  theme_paper()

p_spruce_by_intensity

ggsave("outFigsCZ/p_spruce_by_intensity.png", p_spruce_by_intensity,
       width = 7, height = 3.5, dpi = 300, bg = "white")



# Run AIC across all models, for cross scale and only plot level ---------------
# ── helper: one ML fit, keeping warnings 
fit_one_ml <- function(formula_obj, data, family) {
  warning_collected <- character(0)
  fit <- withCallingHandlers(
    mgcv::gam(formula_obj, data = data, family = family, method = "ML"),
    warning = function(w) {
      warning_collected <<- c(warning_collected, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(fit = fit, warning_msg = paste(unique(warning_collected), collapse = " | "))
}

# calculate r2 fixed (remove spatial smooth and random effect of plots)
get_r2_fixed <- function(fit) {
  smooth_labels <- vapply(fit$smooth, function(s) s$label, character(1))
  excluded      <- intersect(c("s(plot_id)", "s(x,y)"), smooth_labels)
  pred <- tryCatch(as.numeric(predict(fit, type = "response", exclude = excluded)),
                   error = function(e) rep(NA_real_, length(fit$y)))
  suppressWarnings(cor(fit$y, pred)^2)
}

# ── generic management-structure comparison (cross-scale and plot level) 
compare_mng_structure <- function(response, data, family,
                                  planting_term, browsing_term,
                                  fixed_terms,                 # e.g. c("year_f", "level")
                                  k_tsd = NULL,                # NULL = linear time term
                                  spatial = FALSE, k_spatial = 20,
                                  scale_label = NA_character_,
                                  c_hat = 1) {
  
  if (spatial) data <- add_xy(data)
  
  # fix k value - cant be higher then the number of time since disturbance values
  if (!is.null(k_tsd))
    k_tsd <- min(k_tsd, dplyr::n_distinct(data$time_snc_full_disturbance))
  
  
  resp_vars <- all.vars(stats::as.formula(paste(response, "~ 1")))
  needed    <- c(resp_vars, planting_term, browsing_term, fixed_terms,
                 "time_snc_full_disturbance", "plot_id", if (spatial) c("x", "y"))
  n_before  <- nrow(data)
  data      <- data %>% tidyr::drop_na(dplyr::all_of(needed))
  if (nrow(data) < n_before)
    message(response, ": dropped ", n_before - nrow(data), " rows with NA")
  
  
  time_part    <- if (is.null(k_tsd)) "time_snc_full_disturbance"
  else paste0("s(time_snc_full_disturbance, k = ", k_tsd, ")")
  spatial_part <- if (spatial) paste0("s(x, y, bs = 'tp', k = ", k_spatial, ")") else NULL
  rhs_base     <- c(fixed_terms, time_part, "s(plot_id, bs = 're')", spatial_part)
  
  mng_terms <- list(
    none        = character(0),
    plant_only  = planting_term,
    browse_only = browsing_term,
    both        = c(planting_term, browsing_term),
    interaction = paste(planting_term, browsing_term, sep = " * ")
  )
  
  fits <- purrr::map(mng_terms, function(tt) {
    f <- stats::as.formula(paste(response, "~", paste(c(rhs_base, tt), collapse = " + ")))
    fit_one_ml(f, data, family)
  })
  
  get_ll <- function(nm) as.numeric(logLik(fits[[nm]]$fit))
  get_df <- function(nm) attr(logLik(fits[[nm]]$fit), "df")
  
  
  aic_table <- tibble::tibble(
    response    = response,
    scale       = scale_label,
    spatial     = spatial,
    model       = names(fits),
    planting    = names(fits) %in% c("plant_only", "both", "interaction"),
    browsing    = names(fits) %in% c("browse_only", "both", "interaction"),
    interaction = names(fits) == "interaction",
    n_obs       = nrow(fits$both$fit$model),
    df          = purrr::map_dbl(names(fits), get_df),
    logLik      = purrr::map_dbl(names(fits), get_ll),
    AIC         = purrr::map_dbl(fits, ~ AIC(.x$fit)),
    dev_expl    = purrr::map_dbl(fits, ~ summary(.x$fit)$dev.expl),
    r2_adj      = purrr::map_dbl(fits, ~ summary(.x$fit)$r.sq),
    r2_fixed    = purrr::map_dbl(fits, ~ get_r2_fixed(.x$fit)),
    warning_msg = purrr::map_chr(fits, "warning_msg")
  ) %>%
    mutate(delta_AIC     = AIC - min(AIC),
           akaike_weight = exp(-0.5 * delta_AIC) / sum(exp(-0.5 * delta_AIC)),
           within_2      = delta_AIC < 2) %>%
    arrange(AIC) %>%
    mutate(selected = model == (filter(., within_2) %>% arrange(df, AIC) %>% slice(1) %>% pull(model)))
  
  
  lrt <- function(big, small, label, c_hat = 1) {
    chisq <- 2 * (get_ll(big) - get_ll(small)) / c_hat      # scaled for quasi-binomial
    ddf   <- get_df(big) - get_df(small)
    tibble::tibble(response = response, scale = scale_label, spatial = spatial,
                   test = label, chisq = chisq, df_diff = ddf,
                   p_value = if (ddf > 0) pchisq(max(chisq, 0), ddf, lower.tail = FALSE) else NA_real_)
  }
  lrt_table <- dplyr::bind_rows(
    lrt("both", "none",        "joint effect (planting + browsing)", c_hat),
    lrt("both", "browse_only", "planting added to browsing",         c_hat),
    lrt("both", "plant_only",  "browsing added to planting",         c_hat),
    lrt("interaction", "both", "interaction added to additive",      c_hat)
  )
  
  list(aic = aic_table, lrt = lrt_table)
}

# ── run all seven responses, without and with the spatial smooth 
# uncomment AIC as it is running for a long time
# cross_args <- list(planting_term = "planting_pred", 
#                    browsing_term = "browsing_pred",
#                    fixed_terms = c("year_f", "level", "elev_100"), 
#                    scale_label = "cross-scale")
# share_args <- list(planting_term = "planting_intensity", 
#                    browsing_term = "anti_browsing_intensity",
#                    fixed_terms = c("year_f", "elev_100"), 
#                    scale_label = "plot")
# plot_args  <- list(planting_term = "planting_intensity", 
#                    browsing_term = "anti_browsing_intensity",
#                    scale_label = "plot")

# aic_specs <- list(
#   c(list(response = "mean_hgt",          data = both_levels_crossscale %>% filter(mean_hgt < 6),
#          family = Gamma(link = "log"), k_tsd = 4), cross_args),
#   c(list(response = "cv_hgt_pos",        data = both_levels_crossscale,
#          family = Gamma(link = "log") , #tw(link = "log"), 
#          k_tsd = 6), cross_args),
#   c(list(response = "effective_numbers", data = both_levels_crossscale,
#          family = Gamma(link = "log"), k_tsd = 3), cross_args),
#   c(list(response = "sp_richness",       data = both_levels_crossscale,
#          family = poisson(link = "log"), k_tsd = 6), cross_args),
#   c(list(response = "cbind(stems_more_tolerant, total_stems - stems_more_tolerant)",
#          data = df_share_counts, family = binomial(link = "logit"), k_tsd = 4), share_args),
#   c(list(response = "cbind(stems_spruce, total_stems - stems_spruce)",
#          data = df_share_counts, family = binomial(link = "logit"), k_tsd = 4), share_args),
#   c(list(response = "beta_bray_clamped", data = df_beta_bray_model,
#          family = betar(), k_tsd = NULL,
#          fixed_terms = c("year_f", "n_subplots_nonempty", "elev_100")), plot_args)
# )
# 
# aic_runs <- purrr::map(c(FALSE, TRUE), function(use_spatial) {
#   purrr::map(aic_specs, function(spec) do.call(compare_mng_structure, c(spec, list(spatial = use_spatial))))
# }) %>% purrr::flatten()
# 
# aic_structure_table <- purrr::map_dfr(aic_runs, "aic")
# lrt_structure_table <- purrr::map_dfr(aic_runs, "lrt")
# 
# any fit warnings?
aic_structure_table %>% filter(warning_msg != "") %>% select(response, spatial, model, warning_msg)


# QAIC for the binomial share models (c_hat from the quasibinomial fits)
c_hat_lookup <- c(
  "cbind(stems_more_tolerant, total_stems - stems_more_tolerant)" = m_tolerant_binom$scale,
  "cbind(stems_spruce, total_stems - stems_spruce)"               = m_spruce_binom$scale
)

# adjust quasibinomial AIC for binomial models
aic_structure_table <- aic_structure_table %>%
  mutate(c_hat = unname(c_hat_lookup[response]),
         AIC   = if_else(!is.na(c_hat), -2 * logLik / c_hat + 2 * df, AIC)) %>%
  group_by(response, spatial) %>%
  mutate(delta_AIC     = AIC - min(AIC),
         akaike_weight = exp(-0.5 * delta_AIC) / sum(exp(-0.5 * delta_AIC)),
         within_2      = delta_AIC < 2) %>%
  ungroup() %>%
  select(-selected) %>%
  mutate(response = case_when(
    response == "cbind(stems_more_tolerant, total_stems - stems_more_tolerant)" ~ "tolerant_share_binom",
    response == "cbind(stems_spruce, total_stems - stems_spruce)"               ~ "spruce_share_binom",
    TRUE ~ response))


aic_structure_table %>%
  filter(model %in% c("none", "both")) %>%
  select(response, spatial, model, dev_expl, r2_adj, r2_fixed) %>%
  arrange(response, spatial, model) |> 
  print(n = 30)



# ── compact tables for the supplement ───────────────────────────────────────────
aic_structure_supp <- aic_structure_table %>%
  filter(spatial) %>%
  transmute(
    Response         = response,
   # Family           = unname(family_lookup[response]),
    # Scale          = scale,
    #   Model          = model,
    Planting        = if_else(planting, "\u2713", ""),
    Browsing        = if_else(browsing, "\u2713", ""),
    Interaction     = if_else(interaction, "\u2713", ""),
    df              = round(df, 1),
    logLik          = round(logLik, 1),
    `AIC / QAIC`    = round(AIC, 1),
    `Delta AIC`     = round(delta_AIC, 2),
    `Akaike weight` = round(akaike_weight, 2),
    `Deviance expl.` = round(dev_expl, 2),
    `R2 adj.`      = round(r2_adj, 2),
    `R2 fixed only` = round(r2_fixed, 2)#,
    # Selected       = if_else(selected, "\u2713", "")
  ) %>%
  arrange(Response, `Delta AIC`)
print(aic_structure_supp, n = Inf)

resp_lab <- c(mean_hgt = "Mean height", 
              cv_hgt_pos = "CV of height",
              effective_numbers = "Effective species", 
              sp_richness = "Species richness",
              beta_bray_clamped = "Bray-Curtis dissimilarity",
              tolerant_share_binom = "Drought-tolerant share",
              spruce_share_binom = "Norway spruce share")

aic_structure_supp <- aic_structure_supp %>%
  mutate(Response = factor(recode(Response, !!!resp_lab), levels = resp_lab)) %>%
  arrange(Response, `Delta AIC`)

sjPlot::tab_df(aic_structure_supp,
               title = paste0("Comparison of management structures (planting, browsing protection) per response. ",
                              "All models include year, elevation (linear, per 100 m, centred), time since disturbance (smooth), ",
                              "a plot random intercept and a spatial smooth of plot coordinates; cross-scale models additionally include ",
                              "level (subplot/plot), and the Bray-Curtis model the number of non-empty subplots. ",
                              "ML fits. QAIC (c-hat from quasibinomial fits) is used for the share models; ",
                              "AIC of the quasi-Poisson richness model uses the Poisson likelihood. ",
                              "R2 fixed only excludes the plot random effect and spatial smooth."),
               footnote = NULL,
               file = "outTable/aic_all_models.doc")

#dir.create("outTable", showWarnings = FALSE)
write.csv(aic_structure_table, "outTable/aic_management_structure_all.csv", row.names = FALSE)
write.csv(lrt_structure_table, "outTable/lrt_management_structure_all.csv", row.names = FALSE)




### Refit GAMs with cross-scale management predictors  ---------------------------
gam_mean_hgt_cross <- gam(
  mean_hgt ~
    planting_pred + browsing_pred + elev_100 +
    s(time_snc_full_disturbance, k = 4) +
    #grndwrk_pred + 
    year_f + level +
    s(plot_id, bs = "re"),
  data   = both_levels_crossscale %>% filter(mean_hgt < 6),
  family = Gamma(link = "log"), # tw(link = "log"),
  method = "REML"
)

appraise(gam_mean_hgt_cross)
plot(gam_mean_hgt_cross, page = 1)
summary(gam_mean_hgt_cross)

#plot(gam_mean_hgt_cross, page = 1)

gam_cv_hgt_pos_cross <- gam(
  cv_hgt_pos ~
    planting_pred + browsing_pred + elev_100 +
    s(time_snc_full_disturbance, k = 6) +
    #grndwrk_pred + 
    year_f + level +
    s(plot_id, bs = "re"),
  data   = both_levels_crossscale,
  family = Gamma(link = "log"), #tw(link = "log"),
  method = "REML"
)



appraise(gam_cv_hgt_pos_cross)
summary(gam_cv_hgt_pos_cross)
draw(gam_cv_hgt_pos_cross)

gam_eff_cross <- gam(
  effective_numbers ~
    planting_pred + browsing_pred + elev_100 +
    s(time_snc_full_disturbance, k = 3) +
    #grndwrk_pred + 
    year_f + level +
    s(plot_id, bs = "re"),
  data   = both_levels_crossscale,
  family = Gamma(link = "log"), #tw(link = "log"),
  method = "REML"
)
draw(gam_eff_cross)
summary(gam_eff_cross)
appraise(gam_eff_cross)



gam_rich_cross <- gam(
  sp_richness ~
    planting_pred + browsing_pred +elev_100 +
    s(time_snc_full_disturbance, k = 6) +
    #grndwrk_pred + 
    year_f + level +
    s(plot_id, bs = "re"),
  data   = both_levels_crossscale,
  family = quasipoisson(link = "log"), # nb(link = "log"),
  method = "REML"
)
appraise(gam_rich_cross)
summary(gam_rich_cross)


## Plot level: Bray-Curtis dissimilarity (final model) - clamped - all values as squaeezed to 0.001 and 0.999 (no 1 or 0)
m_beta_bray_clamped_cov <- mgcv::gam(
  beta_bray_clamped ~
    time_snc_full_disturbance +
    planting_intensity + anti_browsing_intensity +
    n_subplots_nonempty + elev_100 +
    year_f +
    s(plot_id, bs = "re"),
  data   = df_beta_bray_model,
  family = betar(),
  method = "REML"
)
summary(m_beta_bray_clamped_cov)
appraise(m_beta_bray_clamped_cov)

# the number of non-empty subplots affects dissimilarity -> kept as a covariate
cor.test(~ planting_intensity + n_subplots_nonempty, data = df_beta_bray_model, method = "spearman")

df_beta_bray_model %>%
  summarise(n = n(),
            at_0 = sum(beta_bray_mean <= 0.001, na.rm = TRUE),
            at_1 = sum(beta_bray_mean >= 0.999, na.rm = TRUE))

m_bray_noedge <- update(m_beta_bray_clamped_cov,
                        data = df_beta_bray_model %>% filter(beta_bray_mean > 0.001, beta_bray_mean < 0.999))
broom::tidy(m_bray_noedge, parametric = TRUE) %>%
  filter(term %in% c("planting_intensity", "anti_browsing_intensity"))



# is teh effect dependent on the wheather it has more subplots with signes of planting? - on clamping?
# check with ordered beta 
df_beta_bray_model <- df_beta_bray_model %>% mutate(bc_one = as.integer(beta_bray_mean >= 0.999))

df_beta_bray_model %>% group_by(planted = planting_intensity > 0) %>%
  summarise(n = n(), n_one = sum(bc_one), pct_one = round(100 * mean(bc_one), 1))

df_beta_bray_model %>% group_by(n_subplots_nonempty) %>%
  summarise(n = n(), pct_one = round(100 * mean(bc_one), 1))

library(glmmTMB)       # needs glmmTMB >= 1.1.9
m_bray_ord <- glmmTMB(beta_bray_mean ~ time_snc_full_disturbance + planting_intensity +
                        anti_browsing_intensity + n_subplots_nonempty + elev_100 + year_f +
                        (1 | plot_id),
                      data = df_beta_bray_model, family = ordbeta())
summary(m_bray_ord)
# the results support the previous effect, hence, keep the smooth



# test drough t as continous variables
# ## Final model list
fin.models.all <- list(
  hgt   = gam_mean_hgt_cross,
  cvpos = gam_cv_hgt_pos_cross,
  eff   = gam_eff_cross,
  rich  = gam_rich_cross,
  beta_bray  = m_beta_bray_clamped_cov,
  adapt     = m_tolerant_binom_nospatial,
  spruce    = m_spruce_binom_nospatial
)

lapply(fin.models.all, summary)




### test for spatial autocorrelation for all models ------------------------

# first, checs if tehre is any residual corelation at teh level of subset
# seems, that i can do analysis only on plot level
#$ !!!
nn <- spdep::knn2nb(spdep::knearneigh(as.matrix(plot_coords[, c("x","y")]), k = 1))
nn_dist <- spdep::nbdists(nn, as.matrix(plot_coords[, c("x","y")]))
summary(unlist(nn_dist))
# my nearest distanece in 80 m? - anyway, in all cases, subplots are closer to other subplots in a plot that are plots
# to each other


run_autocorr_check <- function(model, id_col = "plot_id", k = 8, n_sim = 1000) {
  
  df <- model$model
  df$resid_dev <- residuals(model, type = "deviance")
  df$id <- as.character(df[[id_col]])
  
  plot_resid <- df %>%
    group_by(id) %>%
    summarise(resid_dev = mean(resid_dev, na.rm = TRUE), .groups = "drop") %>%
    inner_join(plot_coords, by = c("id" = "plot_id"))
  
  nb <- spdep::knn2nb(spdep::knearneigh(as.matrix(plot_resid[, c("x", "y")]), k = k))
  lw <- spdep::nb2listw(nb, style = "W")
  mt <- spdep::moran.test(plot_resid$resid_dev, lw)
  
  # DHARMa cannot simulate from quasi families (the two share models) -> NA there
  dharma_out <- tryCatch({
    sim  <- DHARMa::simulateResiduals(model, n = n_sim, plot = FALSE)
    disp <- DHARMa::testDispersion(sim, plot = FALSE)
    ids     <- as.character(model$model[[id_col]])
    sim_agg <- DHARMa::recalculateResiduals(sim, group = ids)
    xy <- tibble(id = sort(unique(ids))) %>%
      left_join(plot_coords, by = c("id" = "plot_id"))
    sp_test <- DHARMa::testSpatialAutocorrelation(sim_agg, x = xy$x, y = xy$y, plot = FALSE)
    list(dispersion_stat  = unname(disp$statistic), dispersion_p = disp$p.value,
         dharma_spatial_I = unname(sp_test$statistic["observed"]), dharma_spatial_p = sp_test$p.value)
  }, error = function(e)
    list(dispersion_stat = NA_real_, dispersion_p = NA_real_,
         dharma_spatial_I = NA_real_, dharma_spatial_p = NA_real_))
  
  tibble(
    n_plots          = nrow(plot_resid),
    moran_I          = unname(mt$estimate["Moran I statistic"]),
    moran_p          = mt$p.value,
    dispersion_stat  = dharma_out$dispersion_stat,
    dispersion_p     = dharma_out$dispersion_p,
    dharma_spatial_I = dharma_out$dharma_spatial_I,
    dharma_spatial_p = dharma_out$dharma_spatial_p
  )
}

autocorr_all <- purrr::imap_dfr(
  fin.models.all,
  ~ run_autocorr_check(.x) %>% mutate(model = .y, .before = 1)
) %>%
  mutate(
    flag_moran          = ifelse(moran_p < 0.05, "CHECK", "ok"),
    flag_dispersion     = ifelse(dispersion_p < 0.05, "CHECK", "ok"),
    flag_dharma_spatial = ifelse(dharma_spatial_p < 0.05, "CHECK", "ok")
  )

print(autocorr_all, n = Inf)
# ok, 6 out of 7 modesl have actually some (weak to medium) spatial autocorrelation. let's rerun 
# all models by adding detected clusters to see wheather the summary will change. 
# having some degree of spatial autocorrelation can be accepted - the estimates are teh dsame, just CI can be wider

# Refit models with spatial smooth --------------------------------------

refit_with_spatial_smooth <- function(model, family_obj, k_spatial = 20) {
  dat <- model$model
  dat$plot_id_chr <- as.character(dat$plot_id)
  
  dat <- dat %>%
    left_join(plot_coords %>% transmute(plot_id_chr = as.character(plot_id), x, y),
              by = "plot_id_chr") %>%
    select(-plot_id_chr)
  
  if (sum(is.na(dat$x)) > 0) warning("Unmatched plot_id in coordinate join -- check.")
  
  base_formula_chr <- paste(deparse(formula(model), width.cutoff = 500L), collapse = " ")
  new_formula <- stats::as.formula(
    paste0(base_formula_chr, " + s(x, y, bs = 'tp', k = ", k_spatial, ")")
  )
  
  do.call(mgcv::gam,
          list(formula = new_formula, data = dat, family = family_obj, method = "REML"))
}

models_with_spatial <- list(
  hgt       = refit_with_spatial_smooth(fin.models.all$hgt,       Gamma(link = "log")),
  cvpos     = refit_with_spatial_smooth(fin.models.all$cvpos,     Gamma(link = "log")),
  eff       = refit_with_spatial_smooth(fin.models.all$eff,       Gamma(link = "log")),
  rich      = refit_with_spatial_smooth(fin.models.all$rich,      quasipoisson(link = "log")),
  beta_bray = refit_with_spatial_smooth(fin.models.all$beta_bray, betar()),
  adapt     = m_tolerant_binom,
  spruce    = m_spruce_binom
)

fin.models.all_spatial <- models_with_spatial

lapply(fin.models.all_spatial, summary)

# test if better to run drought tolerance as continous instead of shares?
d_cwm <- both_levels_crossscale %>%
  filter(level == "plot", !is.na(CWM_drought)) %>%          # 328 plot surveys, same n as the share model
  mutate(plot_id = factor(plot_id))

m_cwm <- update(fin.models.all_spatial$adapt, CWM_drought ~ ., data = d_cwm, family = Gamma(link = "log"))
appraise(m_cwm); summary(m_cwm)
emmeans(m_cwm, pairwise ~ planting_intensity, at = list(planting_intensity = c(0, 1)))$contrasts
emmeans(m_cwm, pairwise ~ anti_browsing_intensity, at = list(anti_browsing_intensity = c(0, 1)))$contrasts

# variant without spruce (non-spruce stems only)
# 2) variant without spruce, with your naming (dat_regen)
cwm_nosp <- dat_regen %>%
  filter(!is.na(n), species != "piab", !is.na(Drought_tolerance)) %>%
  group_by(plot_id = as.character(plot), year) %>%
  summarise(CWM_nosp = weighted.mean(Drought_tolerance, n), .groups = "drop")

d_cwm_nosp <- d_cwm %>%
  mutate(plot_id = as.character(plot_id)) %>%
  inner_join(cwm_nosp, by = c("plot_id", "year")) %>%
  mutate(plot_id = factor(plot_id))

m_cwm_g <- update(m_cwm, family = Gamma(link = "log"))
appraise(m_cwm_g)
summary(m_cwm_g)

m_cwm_nosp <- update(m_cwm_g, CWM_nosp ~ ., data = d_cwm_nosp)
appraise(m_cwm_nosp)
summary(m_cwm_nosp)




# check interaction ebtween richness and level: intraction allows different slope per variable
# Does the management effect differ between subplot and plot? 

cross_int <- purrr::map(fin.models.all_spatial[c("hgt", "cvpos", "eff", "rich")],
                        ~ update(.x, . ~ . + planting_pred:level + browsing_pred:level))

lapply(cross_int, summary)

# p-values of the interaction terms (small p = effect differs between scales)
int_p <- purrr::imap_dfr(cross_int, function(m, nm) {
  pt <- summary(m)$p.table
  tibble(model = nm,
         term  = grep(":level", rownames(pt), value = TRUE),
         est   = pt[term, 1],
         p     = pt[term, 4])
})
int_p %>% mutate(across(where(is.numeric), ~ round(.x, 3)))

# scale-specific effect (% change 0 -> 1), same emmeans logic as get_mng_ratio()
get_scale_ratio <- function(model, model_name, term) {
  at <- setNames(list(c(0, 1)), term)
  emmeans::emmeans(model, stats::as.formula(paste("~", term, "| level")),
                   at = at, regrid = "log") |>
    emmeans::contrast(list(ratio = c(-1, 1)), by = "level", type = "response") |>
    summary(infer = TRUE) |> as.data.frame() |> std_ci() |>
    transmute(model = model_name, term = term, level,
              pct = (ratio - 1) * 100, lo = (lower - 1) * 100, hi = (upper - 1) * 100,
              p = p.value)
}

ratio_by_scale <- purrr::imap_dfr(cross_int, function(m, nm)
  bind_rows(get_scale_ratio(m, nm, "planting_pred"),
            get_scale_ratio(m, nm, "browsing_pred")))

ratio_by_scale %>% mutate(across(where(is.numeric), ~ round(.x, 3)))





# run richness on subplot level, account for stem number -----------------
d_plot_rich <- both_levels_crossscale %>% filter(level == "plot")

m_rich_plot0     <- update(fin.models.all_spatial$rich, . ~ . - level, data = d_plot_rich)
m_rich_plot_dens <- update(m_rich_plot0, . ~ . + log1p(dens_ha))

summary(m_rich_plot0)$p.table[c("planting_pred", "browsing_pred"), ]
summary(m_rich_plot_dens)$p.table[c("planting_pred", "browsing_pred", "log1p(dens_ha)"), ]

# does density drives richness?
# richness: does the planting association survive adjusting for stems, at each scale?
m_rich_cross_dens <- update(cross_int$rich,
                            . ~ . + log1p(dens_ha) + log1p(dens_ha):level,
                            data = both_levels_crossscale)
summary(m_rich_cross_dens)$p.table

# fix for ration table for m_rich_cross_dens
b <- coef(m_rich_cross_dens); V <- vcov(m_rich_cross_dens)

lin_pct <- function(terms) {
  L <- setNames(rep(0, length(b)), names(b)); L[terms] <- 1
  est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
  c(pct = (exp(est) - 1) * 100,
    lo  = (exp(est - 1.96 * se) - 1) * 100,
    hi  = (exp(est + 1.96 * se) - 1) * 100,
    p   = 2 * pnorm(-abs(est / se)))
}

round(rbind(
  subplot = lin_pct("planting_pred"),
  plot    = lin_pct(c("planting_pred", "planting_pred:levelplot"))), 3)


# subplot only: all subplots vs stocked subplots (dens_ha > 0)
d_sub_rich <- both_levels_crossscale %>% filter(level == "subplot")
m_rich_sub0        <- update(fin.models.all_spatial$rich, . ~ . - level, data = d_sub_rich)
m_rich_sub_stocked <- update(m_rich_sub0, data = d_sub_rich %>% filter(dens_ha > 0))
summary(m_rich_sub0)$p.table[c("planting_pred", "browsing_pred"), ]
summary(m_rich_sub_stocked)$p.table[c("planting_pred", "browsing_pred"), ]



# quickly check how the elevation looks like in significant models
# check how the elevation look slike

# 1) one-liner each: predicted share (response scale) along elevation
plot(ggpredict(fin.models.all_spatial$spruce,  
               terms = "elev_100 [all]"), 
     show_data = TRUE)
plot(ggpredict(fin.models.all_spatial$adapt, 
               terms = "elev_100 [all]"), 
     show_data = TRUE)





res_plots <- purrr::imap(fin.models.all_spatial, function(m, nm) {
  wrap_elements(full = patchworkGrob(
    gratia::appraise(m) + plot_annotation(title = nm)
  ))
})

p_resid <- wrap_plots(res_plots, nrow = 2)
#p_resid
#ggsave("outFigsCZ/residuals_all_models.png", p_resid,
 #      width = 14, height = 24, dpi = 200, bg = "white")


#### compare original models with spatial-smooth models ------------------

compare_all_terms_spatial <- function(name) {
  orig <- broom::tidy(fin.models.all[[name]], parametric = TRUE) %>%
    mutate(model = name, version = "original")
  
  sp <- broom::tidy(fin.models.all_spatial[[name]], parametric = TRUE) %>%
    mutate(model = name, version = "with_spatial")
  
  bind_rows(orig, sp)
}

spatial_sensitivity <- purrr::map_dfr(names(fin.models.all), compare_all_terms_spatial) %>%
  select(model, version, term, estimate, std.error, p.value) %>%
  arrange(model, term, version)

spatial_sensitivity_wide <- spatial_sensitivity %>%
  select(model, term, version, estimate, p.value) %>%
  pivot_wider(names_from = version, values_from = c(estimate, p.value)) %>%
  mutate(
    estimate_change_pct = 100 * (estimate_with_spatial - estimate_original) / abs(estimate_original),
    sign_flipped        = sign(estimate_with_spatial) != sign(estimate_original),
    sig_original        = p.value_original < 0.05,
    sig_with_spatial    = p.value_with_spatial < 0.05
  ) %>%
  arrange(model, term)

print(spatial_sensitivity_wide, n = Inf)

# check again Morans I after including xy coordinates 
autocorr_all_spatial <- purrr::imap_dfr(
  models_with_spatial,
  ~ run_autocorr_check(.x) %>% mutate(model = .y, .before = 1)
) %>%
  mutate(
    flag_moran          = ifelse(moran_p < 0.05, "CHECK", "ok"),
    flag_dispersion     = ifelse(dispersion_p < 0.05, "CHECK", "ok"),
    flag_dharma_spatial = ifelse(dharma_spatial_p < 0.05, "CHECK", "ok")
  )

print(autocorr_all_spatial, n = Inf)

# side by side, Moran and DHARMa spatial only
autocorr_compare <- bind_rows(
  autocorr_all         %>% mutate(version = "original"),
  autocorr_all_spatial %>% mutate(version = "with_spatial")
) %>%
  select(model, version, moran_I, moran_p, dharma_spatial_I, dharma_spatial_p) %>%
  arrange(model, version)

print(autocorr_compare, n = Inf)


# 




# Final plots ----------------------------


# ── Response labels 
response_labels <- c(
  hgt    = "Mean height [m]",
  cvpos  = "CV [%]",
  eff    = "Effective species [#]",
  rich   = "Species richness [#]",
  beta_bray   = "Bray-Curtis\ndissimilarity [dim.]",
  adapt  = "More drought-tolerant\nshare [%]",
  spruce = "Norway spruce\nshare [%]"
)

# ── Term labels
term_labels <- c(
  planting_intensity      = "Planting",
  anti_browsing_intensity = "Browsing\nprotection"#,
 # grndwrk_intensity       = "Soil\npreparation"
)


# ── Rerun pvals_mng ───────────────────────────────────────────────────────────
pvals_mng <- map_dfr(fin.models.all_spatial,
                     ~ broom::tidy(.x, parametric = TRUE),
                     .id = "model") %>%
  filter(term %in% c("planting_intensity", "anti_browsing_intensity",
                   #  "grndwrk_intensity",
                     "planting_pred", "browsing_pred" #, "grndwrk_pred"
                   )) %>%
  mutate(
    focal_term = recode(term,
                        "planting_pred"          = "planting_intensity",
                        "browsing_pred"          = "anti_browsing_intensity",
                    #    "grndwrk_pred"           = "grndwrk_intensity",
                        "planting_intensity"     = "planting_intensity",
                        "anti_browsing_intensity"= "anti_browsing_intensity",
                    #    "grndwrk_intensity"      = "grndwrk_intensity"
                    )
  ) %>%
  transmute(model, focal_term, p.value,
            p_label = case_when(p.value < 0.001 ~ "<0.001",
                                TRUE ~ formatC(p.value, format = "f", digits = 3)))





# management present vs no present
get_mng_emm <- function(model, model_name, focal_term) {
  
  # ── detect internal term names ──────────────────────────────────────────────
  model_terms <- names(model$coefficients)
  uses_pred   <- any(str_detect(model_terms, "_pred"))
  
  # ── map focal_term to actual term in model ───────────────────────────────── 
  actual_term <- if (uses_pred) {
    recode(focal_term,
           "planting_intensity"      = "planting_pred",
           "anti_browsing_intensity" = "browsing_pred" #,
           #"grndwrk_intensity"       = "grndwrk_pred"
           )
  } else {
    focal_term
  }
  
  # ── build at_list with actual term name ──────────────────────────────────── 
  at_list <- list(c(0, 1))
  names(at_list) <- actual_term
  
  # ── models without level term ────────────────────────────────────────────── 
  no_level <- model_name %in% c("beta", "adapt", "spruce")
  
  emm_out <- if (no_level) {
    emmeans::emmeans(model,
                     specs = stats::as.formula(paste0("~ ", actual_term)),
                     at    = at_list,
                     type  = "response")
  } else {
    emmeans::emmeans(model,
                     specs = stats::as.formula(paste0("~ ", actual_term)),
                     at    = at_list,
                     type  = "response")
  }
  
  emm_out %>%
    summary(infer = c(TRUE, TRUE)) %>%
    as.data.frame() %>%
    # ── standardize column names back to _intensity ──────────────────────────
    rename_with(~ recode(.x,
                         "planting_pred"  = "planting_intensity",
                         "browsing_pred"  = "anti_browsing_intensity" #,
                         #"grndwrk_pred"   = "grndwrk_intensity"
                         )) %>%
    mutate(model = model_name, focal_term = focal_term)
}

# ── Run pipeline 
emm_mng <- map_dfr(
  names(fin.models.all_spatial),
  function(nm) {
    bind_rows(
      get_mng_emm(fin.models.all_spatial[[nm]], nm, "planting_intensity"),
      get_mng_emm(fin.models.all_spatial[[nm]], nm, "anti_browsing_intensity")#,
     # get_mng_emm(fin.models.all_spatial[[nm]], nm, "grndwrk_intensity")
    )
  }
)

# verify — should have planting_intensity column, not planting_pred
names(emm_mng)
emm_mng %>% count(model, focal_term)

# ── Step 2: build emm_mng2 
emm_mng2 <- emm_mng %>%
  mutate(
    intensity = case_when(
      focal_term == "planting_intensity"      ~ planting_intensity,
      focal_term == "anti_browsing_intensity" ~ anti_browsing_intensity#,
     # focal_term == "grndwrk_intensity"       ~ grndwrk_intensity
    ),
    response_plot = dplyr::coalesce(response, prob, rate),
    #response_plot = dplyr::coalesce(response, prob),
    #response_plot = response, #dplyr::coalesce(response, emmean),
    response_lab  = recode(model, !!!response_labels),
    term          = recode(focal_term, !!!term_labels)
  )


emm_mng2 %>%
  select(model, focal_term, intensity, response_plot, lower.CL, upper.CL) %>%
  filter(focal_term %in% c("planting_intensity", "anti_browsing_intensity")) %>%
  mutate(across(where(is.numeric), ~round(.x, 3))) %>%
  arrange(model, focal_term, intensity) #%>%
#  print(n = Inf)
  

# does planting happens at higher elkevations?  NO
df_share_counts %>%
  group_by(planted = planting_intensity > 0) %>%
  summarise(n = n(),
            elev_offset_m = mean(elev_100) * 100,
            raw_spruce_pct = 100 * sum(stems_spruce) / sum(total_stems))


df_share_counts %>%
  group_by(planted = planting_intensity > 0,
           protected = anti_browsing_intensity > 0) %>%
  summarise(n = n(),
            mean_plot_spruce_pct = 100 * mean(share_spruce),
            pooled_spruce_pct = 100 * sum(stems_spruce) / sum(total_stems),
            .groups = "drop")

# Get estimates from the teh model: compare by % change from  0 to 1---------------
std_ci <- function(d) {
  d %>% rename_with(~ "lower", any_of(c("lower.CL", "asymp.LCL"))) %>%
    rename_with(~ "upper", any_of(c("upper.CL", "asymp.UCL")))
}

get_mng_ratio <- function(model, model_name, focal_term) {
  uses_pred <- any(grepl("_pred", names(coef(model))))
  actual <- if (uses_pred) recode(focal_term,
                                  planting_intensity      = "planting_pred",
                                  anti_browsing_intensity = "browsing_pred") else focal_term
  at <- setNames(list(c(0, 1)), actual)
  emmeans::emmeans(model, stats::as.formula(paste("~", actual)), at = at, regrid = "log") |>
    emmeans::contrast(list(ratio = c(-1, 1)), type = "response") |>
    summary(infer = TRUE) |> as.data.frame() |> std_ci() |>
    transmute(model = model_name, focal_term = focal_term,
              estimate_pct = (ratio - 1) * 100,
              lower_pct    = (lower - 1) * 100,
              upper_pct    = (upper - 1) * 100,
              p_contrast   = p.value)
}

ratio_mng <- purrr::map_dfr(names(fin.models.all_spatial), function(nm)
  bind_rows(get_mng_ratio(fin.models.all_spatial[[nm]], nm, "planting_intensity"),
            get_mng_ratio(fin.models.all_spatial[[nm]], nm, "anti_browsing_intensity")))

ratio_mng %>% mutate(across(where(is.numeric), ~ round(.x, 3)))


## ── Build the summary table

emm_table <- emm_mng2 %>%
  select(model, focal_term, term, response_lab,
         intensity, response_plot, lower.CL, upper.CL) %>%
  rename(response = response_plot) %>%
  # scale proportions to % for readable output
  mutate(
    response  = case_when(model %in% c("adapt", "spruce", "cvpos") ~ response * 100, TRUE ~ response),
    lower.CL  = case_when(model %in% c("adapt", "spruce", "cvpos") ~ lower.CL * 100, TRUE ~ lower.CL),
    upper.CL  = case_when(model %in% c("adapt", "spruce", "cvpos") ~ upper.CL * 100, TRUE ~ upper.CL) 
    ) %>%
  pivot_wider(
    names_from  = intensity,
    values_from = c(response, lower.CL, upper.CL),
    names_sep   = "_"
  ) %>%
  # ── CHANGED: % change, CI and p now come from the ratio contrast (ratio_mng) ──
  left_join(ratio_mng, by = c("model", "focal_term")) %>%
  mutate(
    CI_95      = paste0("[", round(lower_pct, 1), "%, ", round(upper_pct, 1), "%]"),
    change_pct = paste0(ifelse(estimate_pct > 0, "+", ""), round(estimate_pct, 1), "%"),
    p_label    = ifelse(p_contrast < 0.001, "<0.001",
                        formatC(p_contrast, format = "f", digits = 3))
  ) %>%
  # ── REMOVED: the old mutate(estimate_pct, lower_pct, upper_pct, ...) and left_join(pvals_mng) ──
  select(
    Management    = term,
    Response      = response_lab,
    `Intensity 0` = response_0,
    `Intensity 1` = response_1,
    `Change (%)`  = change_pct,
    `95% CI`      = CI_95,
    `p-value`     = p_label
  ) %>%
  arrange(Management, Response)


print(emm_table)

emm_table_out <- emm_table %>%
  mutate(across(c(Management, Response), ~ gsub("\n", " ", .x)),
         across(where(is.numeric), ~ round(.x, 2)))

names(emm_table_out) <- c("Management","Response","Intensity 0","Intensity 1",
                          "Change (%)","95% CI","p")

# ── Export to Word 
sjPlot::tab_df(
  emm_table_out,
  title  = "Predicted marginal means at management intensity 0 vs 1. Predicted marginal means from GAMs; other predictors held at their means, cross-scale models averaged over subplot and plot level. Proportions (more drought-tolerant share, Norway spruce share) scaled to %. Percent change = (ratio of predicted means - 1) x 100, with 95% CI and p-value from the contrast of the two predictions on the log scale.",
  #footnote = "",
  file   = "outTable/management_effects_emmeans.doc"
)


# ── Step 3: build pct change table ───────────────────────────────────────────
model_intensity_all_df_pct_mng <- emm_mng2 %>%
  select(model, focal_term, term, response_lab,
         intensity, response_plot, lower.CL, upper.CL) %>%
  rename(response = response_plot) %>%
  pivot_wider(names_from  = intensity,
              values_from = c(response, lower.CL, upper.CL),
              names_sep   = "_") %>%
  left_join(ratio_mng, by = c("model", "focal_term")) %>%      # CHANGED: was pvals_mng
  mutate(
    p.value  = p_contrast,                                     # CHANGED: p from the same contrast
    p_label  = ifelse(p_contrast < 0.001, "<0.001",
                      formatC(p_contrast, format = "f", digits = 3)),
    sig_col  = ifelse(p.value < 0.05, "sig", "n.s."),
    response = factor(response_lab, levels = response_labels)
  )
# estimate_pct, lower_pct, upper_pct now come from ratio_mng (old formulas removed)

# ── Verify ────────────────────────────────────────────────────────────────────
model_intensity_all_df_pct_mng %>%
  select(model, focal_term, estimate_pct, p_label , response) %>%
  filter(!is.na(estimate_pct)) %>%
  print(n = Inf)

model_intensity_all_df_pct_mng <- model_intensity_all_df_pct_mng %>%
  mutate(
    plot_only    = model %in% c("beta", "adapt", "spruce"),
    bar_color    = if_else(!plot_only, "grey20", NA_character_),  # border on cross-scale
    bar_linewidth = if_else(!plot_only, 0.8, 0)                   # no border on plot-only
  )

# ── Check no NAs ──────────────────────────────────────────────────────────────
model_intensity_all_df_pct_mng %>%
  filter(is.na(estimate_pct) | is.na(p.value) | is.na(response)) %>%
  select(model, focal_term, response_lab)



## 6e. Time since disturbance x scale (panel)
# read p-values automatically 
# p-value helpers: read directly from the fitted models
get_time_p <- function(model) {
  st <- summary(model)$s.table
  unname(st[grep("time_snc_full_disturbance", rownames(st)), "p-value"])
}

get_scale_p <- function(model) {          # parametric term "levelplot"
  pt <- summary(model)$p.table
  unname(pt["levelplot", grep("^Pr", colnames(pt))])
}

fmt_p_label <- function(p, prefix) {
  paste0(prefix, ":\n", if (p < 0.001) "p < 0.001" else paste0("p = ", formatC(p, format = "f", digits = 3)))
}





ylim_hgt  <- c(0, 2.5)
ylim_cv   <- c(10, 150)
ylim_eff  <- c(1, 6)
ylim_rich <- c(1, 6)

y_time_hgt  <- ylim_hgt[2]  * 0.98
y_time_cv   <- ylim_cv[2]   * 0.98
y_time_eff  <- ylim_eff[2]  * 0.98
y_time_rich <- ylim_rich[2] * 0.98


cross_models <- fin.models.all_spatial[c("hgt", "cvpos", "eff", "rich")]
lab_time  <- purrr::map_chr(cross_models, ~ fmt_p_label(get_time_p(.x),  "Time"))
lab_scale <- purrr::map_chr(cross_models, ~ fmt_p_label(get_scale_p(.x), "Scale"))
lab_time
lab_scale


p_hgt <- pp(fin.models.all_spatial$hgt,
            terms   = c("time_snc_full_disturbance[0:7]", "level"),
            ylab    = "Mean height [m]",
            annot   = lab_time[["hgt"]],
            ylim    = ylim_hgt)

p_cv_pos <- pp(fin.models.all_spatial$cvpos,
               terms   = c("time_snc_full_disturbance[0:7]", "level"),
               ylab    = "CV [%]",
               scale_y = 100,
               annot   = lab_time[["cvpos"]],
               ylim    = ylim_cv)

p_eff <- pp(fin.models.all_spatial$eff,
            terms   = c("time_snc_full_disturbance[0:7]", "level"),
            xlab    = "Time since disturbance\n(years)",
            ylab    = "Effective species [#]",
            annot   = lab_time[["eff"]],
            ylim    = ylim_eff)

p_rich <- pp(fin.models.all_spatial$rich,
             terms   = c("time_snc_full_disturbance[0:7]", "level"),
             xlab    = "Time since disturbance\n(years)",
             ylab    = "Species richness [#]",
             annot   = lab_time[["rich"]],
             ylim    = ylim_rich)

p_inset_hgt  <- pp_inset_model(fin.models.all_spatial$hgt,   scale_y = 1,
                               p_lab = lab_scale[["hgt"]],   ylim = ylim_hgt)
p_inset_cv   <- pp_inset_model(fin.models.all_spatial$cvpos, scale_y = 100,
                               p_lab = lab_scale[["cvpos"]], ylim = ylim_cv)
p_inset_eff  <- pp_inset_model(fin.models.all_spatial$eff,   scale_y = 1,
                               p_lab = lab_scale[["eff"]],   ylim = ylim_eff)
p_inset_rich <- pp_inset_model(fin.models.all_spatial$rich,  scale_y = 1,
                               p_lab = lab_scale[["rich"]],  ylim = ylim_rich)

pair_hgt  <- (p_hgt  + p_inset_hgt)  + plot_layout(widths = c(2.6, 1)) + plot_annotation(title = "[a]")
pair_cv   <- (p_cv_pos + p_inset_cv) + plot_layout(widths = c(2.6, 1)) + plot_annotation(title = "[b]")
pair_eff  <- (p_eff  + p_inset_eff)  + plot_layout(widths = c(2.6, 1)) + plot_annotation(title = "[c]")
pair_rich <- (p_rich + p_inset_rich) + plot_layout(widths = c(2.6, 1)) + plot_annotation(title = "[d]")

p_final_time <- (pair_hgt | pair_cv) / (pair_eff | pair_rich) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

p_final_time





## Management effect (% change 0 -> 1) ----------------------------------
response_colors <- c(
  "Mean height [m]"             = "#4393c3",  # steel blue — height/structure
  "CV [%]"                      = "#92c5de",  # light blue — structural variation
  "Effective species [#]"       = "#b2abd2",  # soft purple — diversity
  "Species richness [#]"        = "#8073ac",  # deeper purple — diversity
  "Bray-Curtis\ndissimilarity [dim.]"        = "#d9d9d9",  # neutral grey — turnover/composition
  "More drought-tolerant\nshare [%]"  = "#d73027",  # deep red — fixed
  "Norway spruce\nshare [%]"     = "#1a5c1a"   # dark green — fixed
)




# 
# p_model_response <- ggplot(
#   model_intensity_all_df_pct_mng,
#   aes(x = response, y = estimate_pct, 
#       fill = response)
# ) +
#   geom_hline(yintercept = 0, color = "gray40", linewidth = 0.5) +
#   #geom_col(width = 0.7, color = NA) +
#   geom_col(aes(color = plot_only, linewidth = plot_only),
#            width = 0.7) +
#   scale_color_manual(
#     values = c("TRUE" = "grey20", "FALSE" = NA),
#     name = "Measurement scale",
#     labels = c("TRUE" = "Plot level", "FALSE" = "Cross-scale"),
#     guide = guide_legend(override.aes = list(fill = "grey70"))
#   ) +
#   scale_linewidth_manual(
#     values = c("TRUE" = 0.6, "FALSE" = 0),
#     guide = "none"
#   ) +
#   geom_errorbar(aes(ymin = lower_pct, ymax = upper_pct),
#                 width = 0.15, linewidth = 0.5, color = "grey30") +
# 
#   geom_text(aes(label    = p_label,
#                 y        = ifelse(estimate_pct >= 0, 
#                                   upper_pct + 15, 
#                                   lower_pct - 22),
#                 fontface = ifelse(p.value < 0.05, "bold", "plain"),
#                 vjust    = ifelse(estimate_pct >= 0, 0, 1)),
#             size = 2.5)+
#   
#   facet_wrap(~ term, ncol = 3) +
#   #scale_fill_brewer(palette = "Dark2") +
#   scale_fill_manual(values = response_colors) +
#   labs(x = "", y = "Effect on response
#        [% change relative to unmanaged baseline]") +
#   theme_classic(base_size = 8) +
#   theme(legend.position    = "none",
#         strip.text         = element_text(size = 8),
#         strip.background   = element_rect(fill = "white", color = "black", linewidth = 0.6),
#         axis.text.x        = element_text(angle = 30, hjust = 1),
#         panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.6),
#         panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3))
# 
# 
# p_model_response


# pair comparisoon between planting present/absent


df_pair_bars <- emm_mng2 %>%
  filter(focal_term %in% c("planting_intensity", "anti_browsing_intensity")) %>%
  select(model, focal_term, response_lab, intensity, response_plot, lower.CL, upper.CL) %>%
  mutate(across(c(response_plot, lower.CL, upper.CL),
                ~ if_else(model %in% c("adapt", "spruce", "cvpos"), .x * 100, .x))) %>%   # CHANGED  
 # left_join(pvals_mng, by = c("model", "focal_term")) %>%
  left_join(ratio_mng %>% transmute(model, focal_term,
                                    p.value = p_contrast,
                                    p_label = ifelse(p_contrast < 0.001, "<0.001",
                                                     formatC(p_contrast, format = "f", digits = 3))),
            by = c("model", "focal_term")) %>%                                           # CHANGED
  arrange(match(model, names(response_labels))) %>%
  mutate(
    strip_lab   = paste0(response_lab, "\np ",
                         if_else(p_label == "<0.001", "< 0.001", paste0("= ", p_label))),
    strip_lab   = factor(strip_lab, levels = unique(strip_lab)),
    intensity_f = factor(intensity, levels = c(0, 1), labels = c("absent", "present")),
    fill_present = unname(response_colors[as.character(response_lab)]),  # as.character: response_lab is a factor now
    fill_hex     = if_else(intensity == 1,
                           fill_present,
                           scales::alpha(fill_present, 0.35)),   # pale version of the same colour
        response_lab = factor(response_lab, levels = unique(response_lab)),
         p_text = if_else(p_label == "<0.001", "p < 0.001", paste0("p = ", p_label))
  )

plot_mng_pairs_row <- function(focal_term_name, row_label, show_strip = TRUE,
                               models_to_show = unique(df_pair_bars$model)) {
  df_row   <- df_pair_bars %>% filter(focal_term == focal_term_name, model %in% models_to_show)
  df_ptext <- df_row %>%
    distinct(response_lab, p_text, p.value) %>%
    mutate(p_face = if_else(p.value < 0.05, "bold", "plain"))
  
  ggplot(df_row, aes(intensity_f, response_plot, fill = fill_hex)) +
    geom_col(width = 0.6, colour = "black", linewidth = 0.4) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15) +
    geom_text(aes(y = upper.CL,
                  label = ifelse(response_plot >= 10, sprintf("%.1f", response_plot),
                                 sprintf("%.2f", response_plot))),
              vjust = -0.5, size = 2, fontface = "plain") +      # CHANGED: was round(response_plot, 2)
    geom_text(data = df_ptext, 
              aes(x = 1.5, y = Inf, label = p_text, fontface = p_face),
              inherit.aes = FALSE, vjust = 1.4, size = 2) +
    scale_fill_identity() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    facet_wrap(~ response_lab, scales = "free_y", nrow = 1,
               labeller = labeller(response_lab = label_wrap_gen(width = 15))) +   # CHANGED: wraps long labels
    
    labs(x = NULL, y = row_label) +
    theme_classic(base_size = 7) +
    theme(strip.background = element_blank(),
          strip.text = if (show_strip) element_text(face = "plain",
                                                    size = 7.5) else element_blank())   # CHANGED: 8 -> 7.5
}

p_pairs_planting <- plot_mng_pairs_row("planting_intensity", "Planting",  show_strip = TRUE)
p_pairs_browsing <- plot_mng_pairs_row("anti_browsing_intensity", "Browsing protection", show_strip = FALSE)

p_pairs_two_rows <- p_pairs_planting / p_pairs_browsing +
  plot_annotation(tag_levels = list(c("[a]", "[b]")))
p_pairs_two_rows

ggsave("outFigsCZ/p_pairs_two_rows.png", p_pairs_two_rows,
       width = 7, height = 3.5, dpi = 300, bg = "white")




#### as planting and browsing cooccurs, maybe it i s more honest to compare unmanaged[0,0] with planted + protected [1+1] -----------
# unmanaged [0,0] vs planted + protected [1,1]
emm_joint <- function(model, p, b, level = NULL) {
  at <- setNames(list(c(0, 1), c(0, 1)), c(p, b))
  if (!is.null(level)) at$level <- level                     # cross-scale models: evaluate at plot level
  emmeans::emmeans(model, as.formula(paste("~", p, "*", b)), at = at, type = "response") |>
    as.data.frame() |>
    filter((.data[[p]] == 0 & .data[[b]] == 0) | (.data[[p]] == 1 & .data[[b]] == 1)) |>
    mutate(management = if_else(.data[[p]] == 0, "none", "both"))
}

# test on one cross-scale and one plot-level model
emm_joint(fin.models.all_spatial$hgt,    "planting_pred",      "browsing_pred",           level = "plot")
emm_joint(fin.models.all_spatial$spruce, "planting_intensity", "anti_browsing_intensity")


# % change from none [0,0] to both [1,1], with 95% CI and p-value
joint_contrast <- function(model, p, b, level = NULL) {
  at <- setNames(list(c(0, 1), c(0, 1)), c(p, b))
  if (!is.null(level)) at$level <- level
  emmeans::emmeans(model, as.formula(paste("~", p, "*", b)), at = at, regrid = "log") |>
    emmeans::contrast(list(both_vs_none = c(-1, 0, 0, 1)), type = "response") |>   # order: (0,0) (1,0) (0,1) (1,1)
    summary(infer = TRUE) |>
    as.data.frame()
}

joint_contrast(fin.models.all_spatial$hgt,    "planting_pred",      "browsing_pred", level = "plot")
joint_contrast(fin.models.all_spatial$spruce, "planting_intensity", "anti_browsing_intensity")


# models and their terms (CV dropped) ------------------------------------------
# models and their management terms
joint_specs <- tibble::tribble(
  ~model,      ~p,                   ~b,                        ~level,
  "hgt",       "planting_pred",      "browsing_pred",           "plot",
  "cvpos",     "planting_pred",      "browsing_pred",           "plot",
  "eff",       "planting_pred",      "browsing_pred",           "plot",
  "rich",      "planting_pred",      "browsing_pred",           "plot",
  "beta_bray", "planting_intensity", "anti_browsing_intensity", NA,
  "adapt",     "planting_intensity", "anti_browsing_intensity", NA,
  "spruce",    "planting_intensity", "anti_browsing_intensity", NA
)

# CI column names differ between models (lower.CL vs asymp.LCL) -> standardize
std_ci <- function(d) {
  d %>% rename_with(~ "lower", any_of(c("lower.CL", "asymp.LCL"))) %>%
    rename_with(~ "upper", any_of(c("upper.CL", "asymp.UCL")))
}

joint_results <- purrr::pmap_dfr(joint_specs, function(model, p, b, level) {
  m   <- fin.models.all_spatial[[model]]
  lev <- if (is.na(level)) NULL else level
  
  means <- emm_joint(m, p, b, level = lev) %>% std_ci() %>%
    mutate(value = dplyr::coalesce(!!!syms(intersect(c("response", "prob", "rate"), names(.))))) %>%
    select(management, value, lower, upper)
  
  contr <- joint_contrast(m, p, b, level = lev) %>% std_ci()
  
  tibble(model        = model,
         none         = means$value[means$management == "none"],
         none_lower   = means$lower[means$management == "none"],
         none_upper   = means$upper[means$management == "none"],
         both         = means$value[means$management == "both"],
         both_lower   = means$lower[means$management == "both"],
         both_upper   = means$upper[means$management == "both"],
         change_pct   = (contr$ratio - 1) * 100,
         change_lower = (contr$lower - 1) * 100,
         change_upper = (contr$upper - 1) * 100,
         p_value      = contr$p.value)
})

joint_results %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% print(width = Inf)

fmt_p <- function(p) ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))

joint_results_out <- joint_results %>%
  mutate(model = recode(model, !!!resp_lab)) %>%     # reuse your resp_lab; if names don't match, see below
  transmute(
    Response       = gsub("\n", " ", model),
    `None`         = sprintf("%.2f [%.2f, %.2f]", none, none_lower, none_upper),
    `Both`         = sprintf("%.2f [%.2f, %.2f]", both, both_lower, both_upper),
    `Change (%)`   = sprintf("%+.1f", change_pct),
    `95% CI (%)`   = sprintf("[%.1f, %.1f]", change_lower, change_upper),
    p              = fmt_p(p_value)
  )

joint_results_out


df_joint_plot <- joint_results %>%
  # proportions and CV to %
  mutate(across(c(none, none_lower, none_upper, both, both_lower, both_upper),
                ~ if_else(model %in% c("adapt", "spruce", "cvpos"), .x * 100, .x))) %>%
  pivot_longer(c(none, both), names_to = "management", values_to = "value") %>%
  mutate(lower = if_else(management == "none", none_lower, both_lower),
         upper = if_else(management == "none", none_upper, both_upper),
         management   = factor(management, levels = c("none", "both"),
                               labels = c("None", "Both")),
         response_lab = factor(recode(model, !!!response_labels), levels = response_labels),
         fill_full    = unname(response_colors[as.character(response_lab)]),
         fill_hex     = if_else(management == "None", scales::alpha(fill_full, 0.35), fill_full),
         p_text = if_else(p_value < 0.001, "p < 0.001", paste0("p = ", formatC(p_value, format = "f", digits = 3))),
         change_text = paste0(if_else(change_pct > 0, "+", ""), round(change_pct), "%\n[",
                              round(change_lower), ", ", round(change_upper), "]")) %>%
  select(-ends_with("_lower"), -ends_with("_upper"))

df_joint_text <- df_joint_plot %>%
  distinct(response_lab, p_text, p_value, change_text) %>%
  mutate(p_face = if_else(p_value < 0.05, "bold", "plain"))

p_joint_mng <- ggplot(df_joint_plot, aes(management, value, fill = fill_hex)) +
  geom_col(width = 0.6, colour = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15) +
  geom_text(data = df_joint_text,
            aes(x = 1.5, y = Inf, label = p_text, fontface = p_face),
            inherit.aes = FALSE, vjust = 1.4, size = 2.6) +
  geom_text(data = df_joint_text,
            aes(x = 1.5, y = Inf, label = change_text),
            inherit.aes = FALSE, vjust = 2.2, size = 2.3, colour = "grey30", lineheight = 0.9) +
  scale_fill_identity() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.45))) +   # room for text
  facet_wrap(~ response_lab, scales = "free_y", nrow = 1,
             labeller = labeller(response_lab = label_wrap_gen(width = 15))) +   # CHANGED: line 108
  labs(x = NULL, y = "Predicted value") +
  theme_classic(base_size = 8) +
  theme(strip.background = element_blank(),
        strip.text  = element_text(size = 7.5),                                   # CHANGED: line 112, 7 -> 7.5
        axis.text.x = element_text(size = 6.5))
p_joint_mng

ggsave("outFigsCZ/p_joint_management.png", p_joint_mng,
       width = 7, height = 2.7, dpi = 300, bg = "white")     # CHANGED: 3 -> 3.2

#### what is difference between subplots in one plot? do we see efefct there? -------------------------------

# dummay example

dd <- tibble(
  plot  = rep(c("A", "B", "C"), each = 5),
  subplot  = rep(1:5, times = 3),
  planting = c(0, 0, 0, 0, 0,     # plot A: none planted
               1, 1, 1, 1, 1,     # plot B: all planted
               1, 1, 0, 0, 0)     # plot C: 2 of 5 planted
) |> 
  group_by(plot) |> 
  mutate(mean_planting = mean(planting),
         diff_mean = planting - mean_planting)

dd

dd_wb <- dd %>%
  group_by(plot) %>%
  mutate(plant_between = mean(planting),            # share of planted subplots in the plot
         plant_within  = planting - plant_between) %>%  # subplot minus plot mean
  ungroup()

print(dd_wb, n = Inf)

unique(both_levels_crossscale$level)            

mix_check <- both_levels_crossscale %>%         # CHANGED: was both_levels_cz
  filter(level == "subplot") %>%                # adjust if coded differently
  group_by(plot_id, year) %>%
  summarise(n_sub     = n(),
            n_planted = sum(planting_pred == 1, na.rm = TRUE),
            n_browse  = sum(browsing_pred == 1, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(planting_type = case_when(n_planted == 0     ~ "none",
                                   n_planted == n_sub ~ "all",
                                   TRUE               ~ "mixed"),
         browsing_type = case_when(n_browse == 0      ~ "none",
                                   n_browse == n_sub  ~ "all",
                                   TRUE               ~ "mixed"))

mix_check %>% count(year, planting_type)
mix_check %>% count(year, browsing_type)

##### W-B -----------------------------------------------------------
df_wb <- both_levels_crossscale %>%
  filter(level == "subplot") %>%
  group_by(plot_id, year) %>%                                  # plot-survey
  mutate(plant_between = mean(planting_pred, na.rm = TRUE),    # share of planted subplots
         plant_within  = planting_pred - plant_between,        # subplot deviation: subplot value - average per that plot
         brows_between = mean(browsing_pred, na.rm = TRUE),
         brows_within  = browsing_pred - brows_between) %>%
  ungroup()

# collinearity: between plots vs within plots
cor(df_wb$plant_between, df_wb$brows_between, use = "complete.obs")
cor(df_wb$plant_within,  df_wb$brows_within,  use = "complete.obs")



# does richness, effective numbers and height depends on plannting? check on mixed plots 
m_rich_wb <- update(fin.models.all_spatial$rich,
                    . ~ . - planting_pred - browsing_pred - level +
                      plant_within + plant_between + brows_within + brows_between,
                    data = df_wb)

m_eff_wb <- update(fin.models.all_spatial$eff,
                   . ~ . - planting_pred - browsing_pred - level +
                     plant_within + plant_between + brows_within + brows_between,
                   data = df_wb)

m_hgt_wb <- update(fin.models.all_spatial$hgt,   # use your list element name for mean height
                   . ~ . - planting_pred - browsing_pred - level +
                     plant_within + plant_between + brows_within + brows_between,
                   data = df_wb)

m_cv_wb <- update(fin.models.all_spatial$cvpos,
                  . ~ . - planting_pred - browsing_pred - level +
                    plant_within + plant_between + brows_within + brows_between,
                  data = df_wb)
summary(m_cv_wb)$p.table

summary(m_eff_wb)$p.table
summary(m_rich_wb)
summary(m_hgt_wb)

# what is teh % change? convert from log scale
(exp(coef(m_eff_wb)[c("plant_within", "plant_between")]) - 1) * 100


# make a function to calculate the within - between 
convert_wb_table <- function(m, terms = c("plant_within", 
                                          "plant_between",
                                  "brows_within", 
                                  "brows_between")) {
  b <- coef(m)[terms]; 
  se <- sqrt(diag(vcov(m)))[terms]
  tab <- tibble(term = terms, est = b, se = se,
                pct = (exp(b) - 1) * 100,
                pct_lo = (exp(b - 1.96 * se) - 1) * 100,
                pct_hi = (exp(b + 1.96 * se) - 1) * 100,
                p       = summary(m)$p.table[terms, 4],
                p_label = ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
  # Wald test: plant_within = plant_between
  wald_wb <- function(w, b) {
    L <- setNames(rep(0, length(coef(m))), names(coef(m)))
    L[c(w, b)] <- c(1, -1)
    d <- sum(L * coef(m)); sed <- sqrt(drop(t(L) %*% vcov(m) %*% L))
    2 * pnorm(-abs(d / sed))
  }
  attr(tab, "p_within_eq_between") <- wald_wb("plant_within", "plant_between")
  attr(tab, "p_brows_wb")          <- wald_wb("brows_within", "brows_between")
  tab
}


# wb_eff    <- convert_wb_table(m_eff_wb)
# wb_rich   <- convert_wb_table(m_rich_wb)
# wb_hgt    <- convert_wb_table(m_hgt_wb)
# wb_cv <- convert_wb_table(m_cv_wb)

#wb_spruce   <- convert_wb_table(m_spruce_sub)
#wb_tolerant <- convert_wb_table(m_tolerant_sub)


# SAR plot illustration ----------------------------------------

get_scale_sar <- function(nm) {
  d <- as.data.frame(emmeans::emmeans(fin.models.all_spatial[[nm]],
                                      ~ level, type = "response"))
  vc <- intersect(c("response", "rate", "prob"), names(d))[1]
  lo <- intersect(c("lower.CL", "asymp.LCL"), names(d))[1]
  hi <- intersect(c("upper.CL", "asymp.UCL"), names(d))[1]
  data.frame(metric = nm, level = as.character(d$level),
             val = d[[vc]], lo = d[[lo]], hi = d[[hi]])
}
sc_sar  <- dplyr::bind_rows(get_scale_sar("rich"), get_scale_sar("eff"))
gv_sar  <- function(m, l) sc_sar$val[sc_sar$metric == m & sc_sar$level == l]

ci_df <- sc_sar %>%
  mutate(area  = ifelse(level == "subplot", 4, 20),
         x     = ifelse(metric == "rich", area / 1.08, area * 1.08),
         label = ifelse(metric == "rich", "Species richness", "Effective species"))

# SAR predicted curve: S = c * A^z, z = 0.25
# Anchor c so that predicted S at 4m2 matches your subplot richness baseline (1.3)
# S = c * A^0.25 -> c = S / A^0.25 = 1.3 / 4^0.25 = 1.3 / 1.414 = 0.919
#c_val <- 1.3 / 4^0.25
c_val <- gv_sar("rich", "subplot") / 4^0.25

# Predicted curve
curve_df <- data.frame(area = 10^seq(log10(4), log10(400), length.out = 200)) %>%
  mutate(predicted_richness = c_val * area^0.25)# Your observed values

observed_df <- data.frame(
  area  = c(4, 20),
  value = c(gv_sar("rich","subplot"), gv_sar("rich","plot")),
  eff   = c(gv_sar("eff","subplot"),  gv_sar("eff","plot"))
)

# Key reference points
refs <- data.frame(
  area      = c(4, 20),
  predicted = c(c_val * 4^0.25,
                c_val * 20^0.25),
  label     = c("4 m²", "20 m²")
)

# Plot
p_area_relationship <- ggplot() +
  # SAR predicted curve
  geom_line(data = curve_df,
            aes(x = area, y = predicted_richness),
            color = "grey50", linewidth = 0.8, linetype = "dashed") +
  geom_errorbar(data = ci_df, aes(x = x, ymin = lo, ymax = hi, colour = label),
                width = 0.04, linewidth = 0.5) +
  geom_point(data = ci_df, aes(x = x, y = val, shape = label, colour = label), size = 3) +
  scale_colour_manual(name = "Observed",
                      values = c("Species richness" = "#4393c3", "Effective species" = "#d73027")) +
   # Reference lines
  geom_vline(xintercept = c(4, 20, 400),
             linetype = "dotted", color = "grey70", linewidth = 0.4) +
  # Annotations
  annotate("text", x = 4.5,    y = 5, label = "Subplot\n(4 m²)",
           size = 2.8, hjust = 0.5, color = "grey40") +
  annotate("text", x = 20,   y = 5, label = "Plot\n(20 m²)",
           size = 2.8, hjust = 0.5, color = "grey40") +
 # annotate("text", x = 1400, y = 4, label = "Full plot\nextend\n(1600 m²)",
 #          size = 2.8, hjust = 0.5,   color = "grey40") +
  scale_x_log10(
    breaks = c(4, 20, 100, 400),
    labels = c("4", "20", "100", "400")
  ) +
  scale_y_continuous(breaks = 1:6) +
  coord_cartesian(ylim = c(1, 6)) +
  scale_shape_manual(
    name   = "Observed",
    values = c("Species richness" = 16, "Effective species" = 17)
  ) +
  labs(
    x = expression("Sampled area (m"^2*")"),
    y = "Number of species" #,
    #title = "Species-area relationship vs. observed diversity",
   # subtitle = "Dashed line: SAR prediction (z = 0.25); open circles: SAR-predicted values"
  ) +
  theme_paper() +
  theme(legend.position = c(0.85, 0.2),
        #legend.background = element_rect(fill = "white"),
        legend.key = element_rect(fill = NA))

p_area_relationship
png("outFigsCZ/p_area_relationship.png", width = 4, height = 2.5,
    units = 'in', res = 300)
print(p_area_relationship)
dev.off()



# Tables & export ---------------------------------------------

## Export models ---------------------------------
# the fitted models carry their own fitting data + family/link info,
# so this alone is enough to rebuild coefficient plots AND prediction
# gradients later, with no need to re-run data prep or model fitting
saveRDS(fin.models.all_spatial, "outModel/final_gam_models_spatial.rds")
saveRDS(fin.models.all, "outModel/final_gam_models_no_spatial.rds")


# optional convenience: pre-tidied coefficients, so a plotting script
# that only needs the bar-plot numbers doesn't have to load mgcv at all
final_coefs <- purrr::imap_dfr(
  fin.models.all_spatial,
  ~ broom::tidy(.x, parametric = TRUE) %>% mutate(model = .y)
)

write.csv(final_coefs, "outModel/final_gam_coefficients_spatial.csv", row.names = FALSE)

# only needed if you also want to remake any spatial/cluster diagnostic
# figure later without rerunning today's checks
saveRDS(plot_coords, "outModel/plot_coords.rds")



ggsave("outFigsCZ/p_function_drought.png",
       p_function_drought, width = 6, height = 4, dpi = 300)


## Save figures
ggsave("outFigsCZ/p_species_composition.png",
       p_species_composition, width = 7, height = 3, dpi = 300)

ggsave("outFigsCZ/p_time_scale.png",
       p_final_time, width = 6, height = 5, dpi = 300, bg = "white")

ggsave("outFigsCZ/p_time_scale.svg",
       p_final_time, width = 6, height = 5, dpi = 300, bg = "white")


ggsave("outFigsCZ/p_model_response.png",
       p_model_response, width = 7, height = 4, dpi = 300)

ggsave("outFigsCZ/p_management_intensity_plot_simpler.png",# - this one cuts
       p_management_intensity_plot_simpler, width = 5, height = 2.8, dpi = 300)

ggsave("outFigsCZ/p_combined_disturb_fig.png",
       p_combined_disturb_fig, width = 5, height = 2.5, dpi = 300)


ggsave("outFigsCZ/p_func_tsd_col_v2.png",
       p_bar_TSD, width = 6, height = 3, dpi = 300, bg = "white")

# alternative: svg is also fully editable in Corel
ggsave("outFigsCZ/p_combined_function.svg",
       p_combined_func,
       width  = 7,
       height = 3.5,
       device = "svg")

ggsave("outFigsCZ/p_combined_function.pdf",
       p_combined_func, 
       width  = 7, 
       height = 3.5, 
       device = cairo_pdf)

ggsave("outFigsCZ/p_combined_function.png",
       p_combined_func, width = 7, 
       height = 3.5, dpi = 300, bg = "white")








## 7b. Model summary table -> Word ----------------------------
clean_term  <- function(x) x %>%
  str_replace_all("[:()`,]", "_") %>%
  str_replace_all("__+", "_") %>%
  str_remove_all("^_|_$")

p_to_signif <- function(p) case_when(
  is.na(p)   ~ NA_character_,
  p <= 0.001 ~ "***",
  p <= 0.01  ~ "**",
  p <= 0.05  ~ "*",
  p <= 0.1   ~ ".",
  TRUE       ~ "n.s."
)

format_pval <- function(p) ifelse(is.na(p), NA,
                                  ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))

extract_gam_summary <- function(model, model_name) {
  s        <- summary(model)
  param    <- as.data.frame(s$p.table)
  pval_col <- grep("Pr\\(>.*\\)", colnames(param), value = TRUE)
  param    <- rownames_to_column(param, "term")
  
 # intercept_val <- model$family$linkinv(coef(model)[["(Intercept)"]])
  
  param_clean <- param %>%
    filter(term != "(Intercept)") %>%
    select(term, p.value = all_of(pval_col))
  
  smooth <- if (!is.null(s$s.table)) {
    as.data.frame(s$s.table) %>%
      rownames_to_column("term") %>%
      select(term, p.value = `p-value`)
  } else {
    tibble(term = character(), p.value = numeric())
  }
  
  all_terms <- bind_rows(param_clean, smooth) %>%
    mutate(term_clean = clean_term(term),
           signif     = p_to_signif(p.value),
           pval_fmt   = format_pval(p.value),
           model      = model_name)
  
  fam_label <- paste0(trimws(sub("\\(.*$", "", model$family$family)),
                      " (", model$family$link, ")")
  
  model_metrics <- tibble(
    model              = model_name,
    family             = fam_label,
    r_squared          = s$r.sq,
    deviance_explained = s$dev.expl,
    n_samples          = s$n
  )
  
  list(pvalues = all_terms, metrics = model_metrics)
}

s3_results <- map2(fin.models.all_spatial,
                   names(fin.models.all_spatial), extract_gam_summary)

s3_pvals <- map_dfr(s3_results, "pvalues") %>%
  mutate(term_clean = recode(term_clean,
                             "planting_intensity"          = "planting",
                             "planting_pred"               = "planting",
                             "anti_browsing_intensity"     = "browsing_protection",
                             "browsing_pred"               = "browsing_protection",
                             "s_time_snc_full_disturbance" = "time_since_disturbance",
                             "time_snc_full_disturbance"   = "time_since_disturbance",
                             "s_plot_id"                   = "plot_random_effect",
                             "s_x_y"                       = "spatial_smooth",
                             "year_f2025"                  = "year_2025",
                             "elev_100"                    = "elevation",
                             "levelplot"                   = "scale_plot")) %>%
  select(model, term_clean, pval_fmt) %>%
  pivot_wider(names_from = term_clean, values_from = pval_fmt, names_prefix = "p_")

s3_metrics    <- bind_rows(map(s3_results, "metrics"))
final_results <- left_join(s3_metrics, s3_pvals, by = "model")

names(final_results)     # check: p_elevation must be present for all 7 models

s3_out <- final_results %>%
  mutate(across(c(r_squared, deviance_explained), ~ round(.x, 2)))

s3_out

# change teh naming
s3_lab_term <- c(planting_intensity = "Planting", 
                 planting_pred = "Planting",
                 anti_browsing_intensity = "Browsing protection", 
                 browsing_pred = "Browsing protection",
                 elev_100 = "Elevation (per 100 m)", 
                 year_f2025 = "Year 2025",
                 levelplot = "Scale: plot vs subplot", 
                 n_subplots_nonempty = "Non-empty subplots (n)",
                 `s(time_snc_full_disturbance)` = "Time since disturbance (smooth)",
                 `s(plot_id)` = "Plot (random effect)", 
                 `s(x,y)` = "Spatial smooth (x, y)")

s3_lab_model <- c(hgt = "Mean height", cvpos = "CV of height", eff = "Effective species",
                  rich = "Species richness", beta_bray = "Bray-Curtis dissimilarity",
                  adapt = "More drought-tolerant share", spruce = "Norway spruce share")

s3_long_one <- function(model, model_name) {
  s    <- summary(model)
  par  <- as.data.frame(s$p.table) %>% rownames_to_column("term")
  pcol <- grep("^Pr", names(par), value = TRUE)
  par_out <- par %>%
    filter(term != "(Intercept)") %>%
    transmute(Model = model_name, term,
              Estimate = Estimate, SE = `Std. Error`,
              Ratio = exp(Estimate),
              Ratio_lo = exp(Estimate - 1.96 * `Std. Error`),
              Ratio_hi = exp(Estimate + 1.96 * `Std. Error`),
              EDF = NA_real_, p = .data[[pcol]])
  sm_out <- as.data.frame(s$s.table) %>%
    rownames_to_column("term") %>%
    transmute(Model = model_name, term,
              Estimate = NA_real_, SE = NA_real_, Ratio = NA_real_,
              Ratio_lo = NA_real_, Ratio_hi = NA_real_,
              EDF = edf, p = `p-value`)
  bind_rows(par_out, sm_out)
}

s3_long <- map2_dfr(fin.models.all_spatial, names(fin.models.all_spatial), s3_long_one)

s3_out_long <- s3_long %>%
  mutate(Model = recode(Model, !!!s3_lab_model),
         Term  = recode(term,  !!!s3_lab_term)) %>%
  transmute(Model, Term,
            `Estimate (SE)`   = ifelse(is.na(Estimate), "", sprintf("%.3f (%.3f)", Estimate, SE)),
            `Ratio [95% CI]`  = ifelse(is.na(Ratio), "", sprintf("%.2f [%.2f, %.2f]", Ratio, Ratio_lo, Ratio_hi)),
            EDF               = ifelse(is.na(EDF), "", sprintf("%.1f", EDF)),
            p                 = ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))

print(as_tibble(s3_out_long), n = Inf)

# export final models tables ---------------------------------------

sjPlot::tab_df(s3_out_long,
               title = "Table S3. Final GAMMs: parametric coefficients on the link scale (estimate, SE), exp(estimate) with 95% CI (rate ratio for log-link models, odds ratio for logit-link models), effective degrees of freedom (EDF) of smooth terms, and p-values. Elevation was included as a linear term (per 100 m, centred) in all models. p-values of smooth terms refer to the overall smooth.",
               footnote = NULL, file = "outTable/models_summary_final_results.doc")


sjPlot::tab_df(
  joint_results_out,
  title = "Table S2. Predicted values with no management (no planting, no browsing protection) vs both applied, at the mean elevation, other predictors at their means. Cross-scale models averaged over subplot and plot level; Bray-Curtis dissimilarity and the shares are plot-level models. Values are predicted means [95% CI]; shares in %. Percent change = (ratio of predicted means - 1) x 100, with 95% CI and p-value from the contrast of the two predictions.",
  col.header = names(joint_results_out),
  footnote = NULL,
  file = "outTable/joint_management_contrast.doc")



tab_df(aic_structure_supp ,   # the supplement table built from aic_specs_final (rename to your object)
       title    = "Comparison of management structures (planting, browsing protection) per response",
       footnote = "All models: year, time since disturbance (smooth), plot random intercept and spatial smooth of coordinates; level (subplot/plot) in cross-scale models. ML fits. QAIC (c-hat from quasibinomial fits) is used for the binomial share models. R2 fixed only excludes the plot random effect and spatial smooth.",
       file     = "outTable/aic_all_models.doc")



# check plots by dominant species - as Mohr
# Dominant species: Mohr et al. (species with highest abundance; ties = "mixed") --------

# 1) dominant species per unit (by = grouping columns: subplot or plot level)
get_dominant <- function(d, by) {
  d %>%
    filter(!is.na(species), !species %in% c("", "ots1")) %>%
    group_by(across(all_of(c(by, "species")))) %>%
    summarise(stems = sum(n, na.rm = TRUE), .groups = "drop_last") %>%
    filter(stems > 0) %>%
    summarise(n_top = sum(stems == max(stems)),
              dom   = if_else(n_top > 1, "mixed", species[which.max(stems)]),
              .groups = "drop")
}

# time since disturbance per plot x year (for the models)
tsd_plot <- dat_regen %>%
  distinct(plot, year, time_snc_full_disturbance) %>%
  mutate(plot = as.character(plot))

# 2) subplot level: all subplots (incl. empty) + subplot management
dom_sub <- dat_master_subplot %>%
  mutate(plot = as.character(plot)) %>%
  distinct(plot, subplot, year) %>%
  left_join(get_dominant(dat_regen %>% mutate(plot = as.character(plot)),
                         by = c("plot", "subplot", "year")),
            by = c("plot", "subplot", "year")) %>%
  mutate(dom = replace_na(dom, "no_regeneration")) %>%
  left_join(mng_subplot_binary %>% mutate(plot = as.character(plot_id)) %>% select(-plot_id),
            by = c("plot", "subplot", "year")) %>%
  left_join(tsd_plot, by = c("plot", "year")) %>%
  filter(!is.na(planting_bin), !is.na(anti_browsing_bin)) %>%      # drops the 26_134 rows
  mutate(spruce_dom = as.integer(dom == "piab"),
         plot_id = factor(plot), year_f = factor(year),
         mng = case_when(planting_bin == 1 & anti_browsing_bin == 1 ~ "planted + protected",
                         planting_bin == 1                          ~ "planted only",
                         anti_browsing_bin == 1                     ~ "protected only",
                         TRUE                                       ~ "none"),
         mng = factor(mng, levels = c("none", "planted only", "protected only", "planted + protected")))

# 3) plot level: Mohr-style management = recorded on >= 1 of the subplots
dom_plot <- dat_regen %>% mutate(plot = as.character(plot)) %>%
  distinct(plot, year) %>%
  left_join(get_dominant(dat_regen %>% mutate(plot = as.character(plot)),
                         by = c("plot", "year")),
            by = c("plot", "year")) %>%
  mutate(dom = replace_na(dom, "no_regeneration")) %>%
  left_join(dom_sub %>% group_by(plot, year) %>%
              summarise(planted_any   = as.integer(any(planting_bin == 1)),
                        protected_any = as.integer(any(anti_browsing_bin == 1)),
                        .groups = "drop"),
            by = c("plot", "year")) %>%
  left_join(tsd_plot, by = c("plot", "year")) %>%
  left_join(both_levels_crossscale %>% filter(level == "plot") %>%
              transmute(plot = as.character(plot_id), year,
                        planting_intensity, anti_browsing_intensity),
            by = c("plot", "year")) %>%
  filter(!is.na(planted_any)) %>%
  mutate(spruce_dom = as.integer(dom == "piab"),
         plot_id = factor(plot), year_f = factor(year),
         mng = case_when(planted_any == 1 & protected_any == 1 ~ "planted + protected",
                         planted_any == 1                      ~ "planted only",
                         protected_any == 1                    ~ "protected only",
                         TRUE                                  ~ "none"),
         mng = factor(mng, levels = c("none", "planted only", "protected only", "planted + protected")))

# 4) share of spruce-dominated units per management class
summ_dom <- function(d, ...) {
  d %>% group_by(...) %>%
    summarise(n          = n(),
              n_empty    = sum(dom == "no_regeneration"),
              n_mixed    = sum(dom == "mixed"),
              n_spruce   = sum(dom == "piab"),
              pct_spruce_all      = round(100 * n_spruce / n, 1),                # of all units
              pct_spruce_nonempty = round(100 * n_spruce / (n - n_empty), 1),    # of units with regeneration
              .groups = "drop")
}

summ_dom(dom_sub,  mng)
summ_dom(dom_plot, mng)
summ_dom(dom_sub,  planting_bin)
summ_dom(dom_plot, planted_any)
summ_dom(dom_plot, year)          # 2023 vs 2025

# what dominates instead (all classes, plot level)
dom_plot %>% count(mng, dom) %>% group_by(mng) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>% arrange(mng, desc(n)) %>% print(n = 40)

# 5) models: P(spruce dominant | regeneration present), plot random effect
m_dom_sub <- gam(spruce_dom ~ planting_bin + anti_browsing_bin + year_f +
                   s(time_snc_full_disturbance, k = 4) + s(plot_id, bs = "re"),
                 data = dom_sub %>% filter(dom != "no_regeneration"),
                 family = binomial, method = "REML")

m_dom_plot <- gam(spruce_dom ~ planting_intensity + anti_browsing_intensity + year_f +
                    s(time_snc_full_disturbance, k = 4) + s(plot_id, bs = "re"),
                  data = dom_plot %>% filter(dom != "no_regeneration"),
                  family = binomial, method = "REML")

summary(m_dom_sub)$p.table
summary(m_dom_plot)$p.table
# odds ratios + CI
or_tab <- function(m, terms) {
  b <- coef(m)[terms]; se <- sqrt(diag(vcov(m)))[terms]
  tibble(term = terms, OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
         p = summary(m)$p.table[terms, 4])
}
or_tab(m_dom_sub,  c("planting_bin", "anti_browsing_bin"))
or_tab(m_dom_plot, c("planting_intensity", "anti_browsing_intensity"))

# 6) quick figure
mng_colors <- c("none"                = "#d9d9d9",   # grey: unmanaged
                "planted only"        = "#8073ac",   # purple
                "protected only"      = "#4393c3",   # blue
                "planted + protected" = "#1a5c1a")   # dark green

p_dom <- bind_rows(summ_dom(dom_sub,  mng) %>% mutate(scale = "Subplot (4 m²)"),
                   summ_dom(dom_plot, mng) %>% mutate(scale = "Plot (20 m²)")) %>%
  mutate(scale = factor(scale, levels = c("Subplot (4 m²)", "Plot (20 m²)"))) %>%
  ggplot(aes(mng, pct_spruce_nonempty, fill = mng)) +      # non-empty denominator
  geom_col(width = 0.6, colour = "black", linewidth = 0.4) +
  geom_text(aes(label = paste0("n=", n - n_empty)), vjust = -0.4, size = 2.5) +
  scale_fill_manual(values = mng_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  facet_wrap(~ scale) +
  labs(x = NULL, y = "Units dominated by Norway spruce [%]") +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        strip.background = element_blank())
p_dom

ggsave("outFigsCZ/p_spruce_dominance.png", p_dom,
       width = 5, height = 3, dpi = 300, bg = "white")


# Subplot-level share models: spruce and more drought-tolerant stems --------------
# stem counts per subplot x year, same class definitions as df_share_counts
sub_counts <- dat_regen_func %>%
  mutate(plot = as.character(plot)) %>%
  group_by(plot, subplot, year) %>%
  summarise(
    total_stems         = sum(n, na.rm = TRUE),
    stems_spruce        = sum(n[func_group_drought == "Norway_spruce"], na.rm = TRUE),
    stems_more_tolerant = sum(n[func_group_drought %in% c("more_drought_tolerant", "intermediate")],
                              na.rm = TRUE),
    .groups = "drop")

# dom_sub already has subplot management (0/1), time since disturbance, plot_id, year_f
# (26_134 dropped there). dom_sub has no x/y, so add_xy() adds the plot centre coordinates.
df_sub_share <- dom_sub %>%
  select(plot, subplot, year, plot_id, year_f,
         planting_bin, anti_browsing_bin, time_snc_full_disturbance) %>%
  left_join(sub_counts, by = c("plot", "subplot", "year")) %>%
  filter(total_stems > 0) %>%                       # share undefined in empty subplots
  add_xy() %>% add_elev() %>%
  group_by(plot_id, year_f) %>%
  mutate(plant_between = mean(planting_bin),
         plant_within  = planting_bin - plant_between,
         brows_between = mean(anti_browsing_bin),
         brows_within  = anti_browsing_bin - brows_between) %>%
  ungroup()

nrow(df_sub_share)                                  # subplots with >= 1 stem
sum(is.na(df_sub_share$elev_100)); sum(is.na(df_sub_share$x))   # both must be 0

fit_sub_share <- function(stems_col) {
  f <- as.formula(paste0("cbind(", stems_col, ", total_stems - ", stems_col, ") ~ ",
                         "plant_within + plant_between + brows_within + brows_between + elev_100 + ",
                         "year_f + s(time_snc_full_disturbance, k = 4) + s(plot_id, bs = 're') + ",
                         "s(x, y, bs = 'tp', k = 20)"))
  do.call(mgcv::gam, list(formula = f, data = df_sub_share,
                          family = quasibinomial(), method = "REML"))
}

m_spruce_sub   <- fit_sub_share("stems_spruce")
m_tolerant_sub <- fit_sub_share("stems_more_tolerant")

summary(m_spruce_sub)
appraise(m_spruce_sub)
summary(m_tolerant_sub)
appraise(m_tolerant_sub)

# Get within between ------------------------------

wb_eff    <- convert_wb_table(m_eff_wb)
wb_rich   <- convert_wb_table(m_rich_wb)
wb_hgt    <- convert_wb_table(m_hgt_wb)
wb_spruce   <- convert_wb_table(m_spruce_sub)
wb_tolerant <- convert_wb_table(m_tolerant_sub)


# combine the tables (pct, pct_lo, pct_hi are already in % change) 
# same labels as the joint figure (Bray-Curtis is not part of this plot)
wb_resp_lab <- response_labels[c("hgt", "cvpos", "eff", "rich", "adapt", "spruce")]

wb_list <- setNames(
  list(wb_hgt, wb_cv, wb_eff, wb_rich, wb_tolerant, wb_spruce),
  unname(wb_resp_lab))

# same colours as Fig. 4
wb_cols <- setNames(
  c("#4393c3", "#92c5de", "#b2abd2", "#8073ac", "#d73027", "#1a5c1a"),
  unname(wb_resp_lab))

wb_fig_df <- purrr::imap_dfr(wb_list, function(tb, nm) {
  tb %>% mutate(response = nm,
                p_plant  = attr(tb, "p_within_eq_between"),
                p_brows  = attr(tb, "p_brows_wb"))
}) %>%
  mutate(
    measure  = if_else(grepl("^plant", term), "Planting", "Browsing protection"),
    scope    = if_else(grepl("within", term), "Within plot", "Between plots"),
    response = factor(response, levels = rev(unname(wb_resp_lab))),
    r = 1 + pct / 100, r_lo = 1 + pct_lo / 100, r_hi = 1 + pct_hi / 100
  )

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "f", digits = 3)))


wb_p_pt <- wb_fig_df %>%
  mutate(lab  = ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)),
         face = if_else(p < 0.05, "bold", "plain"))

p_x_brows    <- 3      # p-value column in the browsing panel (300 %)
p_x_wb_brows <- 5.4    # p (W = B) column in the browsing panel, right after it

hdr_b <- data.frame(measure = "Browsing protection")
hdr_p <- data.frame(measure = "Planting")

wb_stars <- wb_fig_df %>%
  distinct(response, measure, p_plant, p_brows) %>%
  mutate(p_wb = if_else(measure == "Planting", p_plant, p_brows),
         lab  = ifelse(p_wb < 0.001, "<0.001", formatC(p_wb, format = "f", digits = 3)),
         face = if_else(p_wb < 0.05, "bold", "plain"))


wb_p_lab <- wb_stars %>%
  transmute(response = as.character(response), measure, p_val = p_wb,
            lab = paste0("p (W = B) = ", ifelse(p_wb < 0.001, "<0.001", formatC(p_wb, format = "f", digits = 3))))

# explicit x range per panel (ratio scale)
wb_blank <- data.frame(measure = c("Browsing protection", "Browsing protection",
                                   "Planting", "Planting"),
                       r       = c(0.17, 6.8, 0.35, 14))

# plot
p_within_between <- ggplot(wb_fig_df, aes(r, response, colour = response,
                                          shape = scope, alpha = scope)) +
  geom_blank(data = wb_blank, aes(x = r), inherit.aes = FALSE) +
  geom_vline(xintercept = 1, colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_pointrange(aes(xmin = r_lo, xmax = r_hi),
                  position = position_dodge(width = 0.55), size = 0.4, linewidth = 0.5) +
  # p-values of each estimate: browsing panel at 300, planting panel at the right edge
  geom_text(data = subset(wb_p_pt, measure == "Browsing protection"),
            aes(x = p_x_brows, y = response, label = lab, group = scope, fontface = face),
            inherit.aes = FALSE, position = position_dodge(width = 0.55),
            hjust = 0, size = 2.2, colour = "grey30") +
  geom_text(data = subset(wb_p_pt, measure == "Planting"),
            aes(x = Inf, y = response, label = lab, group = scope, fontface = face),
            inherit.aes = FALSE, position = position_dodge(width = 0.55),
            hjust = 1.05, size = 2.2, colour = "grey30") +
  geom_text(data = hdr_b, aes(x = p_x_brows, y = Inf, label = "p-value"),
            inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = 2.4,
            fontface = "italic", colour = "grey30") +
  geom_text(data = hdr_p, aes(x = Inf, y = Inf, label = "p-value"),
            inherit.aes = FALSE, hjust = 1.05, vjust = 1.2, size = 2.4,
            fontface = "italic", colour = "grey30") +
  # p (W = B): test of within = between, one value per row
  geom_text(data = subset(wb_stars, measure == "Browsing protection"),
            aes(x = p_x_wb_brows, y = response, label = lab, fontface = face),
            inherit.aes = FALSE, hjust = 0, size = 2.2, colour = "grey40") +
  geom_text(data = subset(wb_stars, measure == "Planting"),
            aes(x = Inf, y = response, label = lab, fontface = face),
            inherit.aes = FALSE, hjust = -0.3, size = 2.2, colour = "grey40") +
  geom_text(data = hdr_b, aes(x = p_x_wb_brows, y = Inf, label = "p (W = B)"),
            inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = 2.4,
            fontface = "italic", colour = "grey40") +
  geom_text(data = hdr_p, aes(x = Inf, y = Inf, label = "p (W = B)"),
            inherit.aes = FALSE, hjust = -0.3, vjust = 1.2, size = 2.4,
            fontface = "italic", colour = "grey40") +
  facet_wrap(~ measure, nrow = 1, scales = "free_x") +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4),
                labels = function(x) round((x - 1) * 100),
                expand = expansion(mult = c(0.03, 0.03))) +
  scale_colour_manual(values = wb_cols, guide = "none") +
  scale_shape_manual(values = c("Within plot" = 16, "Between plots" = 17), name = NULL) +
  scale_alpha_manual(values = c("Within plot" = 1, "Between plots" = 0.45), name = NULL) +
  labs(x = "Change relative to no planting / no protection [%]\n(odds for shares, rate for counts and height; 95% CI)",
       y = NULL) +
  coord_cartesian(clip = "off") +
  theme_paper() +
  theme(legend.position = "bottom", strip.background = element_blank(),
        panel.spacing.x = unit(1.2, "lines"),
        plot.margin = margin(5, 55, 5, 5))
p_within_between

ggsave("outFigsCZ/p_within_between.png", p_within_between,
       width = 7, height = 3.7, dpi = 300, bg = "white")


##### Export WB table 
wb_tab_long <- purrr::imap_dfr(wb_list, function(t, nm) {
  t %>% mutate(
    response = nm,
    measure  = ifelse(grepl("^plant", term), "Planting", "Browsing protection"),
    scope    = ifelse(grepl("within", term), "Within", "Between"),
    p_wb     = ifelse(grepl("^plant", term),
                      attr(t, "p_within_eq_between"),
                      attr(t, "p_brows_wb")),
    est_txt  = sprintf("%+.1f [%+.1f, %+.1f]", pct, pct_lo, pct_hi),
    p_txt    = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
})

wb_tab_wide <- wb_tab_long %>%
  mutate(cell = paste0(est_txt, ", p = ", p_txt)) %>%
  select(response, measure, scope, cell, p_wb) %>%
  tidyr::pivot_wider(names_from = scope, values_from = cell) %>%
  mutate(`p (within = between)` = ifelse(p_wb < 0.001, "<0.001", sprintf("%.3f", p_wb)),
         response = factor(response, levels = names(wb_list))) %>%
  arrange(measure, response) %>%
  select(Response = response, Measure = measure, Within, Between, `p (within = between)`)

print(wb_tab_wide, n = Inf, width = Inf)

ft_wb_all <- flextable(wb_tab_wide) %>%
  merge_v(j = "Measure") %>%
  set_caption("Table S6. Within- and between-plot associations of planting and browsing protection with regeneration responses. Values are % change [95% CI]; within = deviation of a subplot from its plot mean, between = plot mean. Height, CV, effective species and richness: rate ratios (log link); shares: change in odds (logit link). The last column is the p-value of the test within = between.") %>%
  autofit() %>% theme_booktabs() %>%
  fontsize(size = 9, part = "all")
  
save_as_docx(ft_wb_all, path = "outTable/within_between_all_responses.docx")



# GAMS: plot change and absolute values instead of ODDS ------------------------------
# 1. absolute change from one coefficient (0 -> 1), other terms at their means
typical_row <- function(d, vars) {
  out <- d[1, vars, drop = FALSE]
  for (v in vars) {
    if (is.numeric(d[[v]])) out[[v]] <- mean(d[[v]], na.rm = TRUE)
    else {
      tb <- sort(table(d[[v]]), decreasing = TRUE)
      out[[v]] <- if (is.factor(d[[v]])) factor(names(tb)[1], levels = levels(d[[v]])) else names(tb)[1]
    }
  }
  out
}

abs_change <- function(m, d, term) {
  vars <- all.vars(delete.response(terms(formula(m))))
  nd0  <- typical_row(d, vars)
  nd0[c("plant_within", "plant_between", "brows_within", "brows_between")] <- 0
  nd1  <- nd0
  nd1[[term]] <- 1
  inv  <- family(m)$linkinv
  eta0 <- unname(predict(m, nd0, type = "link", exclude = "s(plot_id)", newdata.guaranteed = TRUE))
  b    <- unname(coef(m)[term]); se <- sqrt(vcov(m)[term, term]); z <- qnorm(0.975)
  tibble(est = inv(eta0 + b)     - inv(eta0),
         lo  = inv(eta0 + b - z*se) - inv(eta0),
         hi  = inv(eta0 + b + z*se) - inv(eta0))
}

# 2. all six models x four terms
wb_mods <- list(
  hgt    = list(m_hgt_wb,       df_wb),
  cvpos  = list(m_cv_wb,        df_wb),
  eff    = list(m_eff_wb,       df_wb),
  rich   = list(m_rich_wb,      df_wb),
  adapt  = list(m_tolerant_sub, df_sub_share),
  spruce = list(m_spruce_sub,   df_sub_share))

wb_terms_tbl <- tibble(
  term    = c("plant_within", "plant_between", "brows_within", "brows_between"),
  measure = c("Planting", "Planting", "Browsing protection", "Browsing protection"),
  scope   = c("Within plot", "Between plots", "Within plot", "Between plots"))

wb_abs_df <- imap_dfr(wb_mods, function(x, key) {
  pmap_dfr(wb_terms_tbl, function(term, measure, scope)
    abs_change(x[[1]], x[[2]], term) %>% mutate(key = key, measure = measure, scope = scope))
}) %>%
  mutate(across(c(est, lo, hi), ~ if_else(key %in% c("adapt", "spruce"), .x * 100, .x)),
         response = factor(key, levels = names(response_labels), labels = response_labels))

# 3. p (within = between) labels, same as before
wb_p_lab_abs <- wb_p_lab %>%
  mutate(key = names(wb_resp_lab)[match(as.character(response), wb_resp_lab)],
         response = factor(key, levels = names(response_labels), 
                           labels = response_labels)) %>%
  select(key, measure, lab, response)

# colours: already keyed by the new labels
wb_cols_abs <- wb_cols

# ---- 4. plot: one panel per response (own x scale), planting and browsing as rows inside
wb_abs_df  <- wb_abs_df  %>% mutate(measure = factor(measure, levels = c("Browsing protection", "Planting")))
wb_p_lab_abs <- wb_p_lab_abs %>% mutate(measure = factor(measure, levels = c("Browsing protection", "Planting")))

wb_sym <- wb_abs_df %>%
  group_by(response) %>%
  summarise(m = 1.1 * max(abs(c(lo, hi))), .groups = "drop")



wb_p_lab_abs <- wb_p_lab %>%
  mutate(key = names(wb_resp_lab)[match(as.character(response), 
                                        wb_resp_lab)],
         response = factor(key, levels = names(response_labels), 
                           labels = response_labels),
         face = if_else(p_val < 0.05, "bold", "plain")) %>%
  select(key, measure, lab, response, face) %>%
  mutate(measure = factor(measure, levels = c("Browsing protection", "Planting")))

p_within_between_abs <- ggplot(wb_abs_df, aes(est, measure, colour = response,
                                              shape = scope, alpha = scope)) +
  geom_blank(data = wb_sym, aes(x = -m, y = 1), inherit.aes = FALSE) +
  geom_blank(data = wb_sym, aes(x =  m, y = 1), inherit.aes = FALSE) +
  geom_vline(xintercept = 0, colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6), size = 0.4, linewidth = 0.5) +
  geom_text(data = wb_p_lab_abs,
            aes(x = Inf, y = measure, label = lab, fontface = face),
            inherit.aes = FALSE, hjust = 1.05, vjust = -1.3, size = 2.4, colour = "grey30") + 
  facet_wrap(~ response, nrow = 3, ncol = 2, scales = "free_x") +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  scale_colour_manual(values = wb_cols_abs, guide = "none") +
  scale_shape_manual(values = c("Within plot" = 16, "Between plots" = 17), name = NULL) +
  scale_alpha_manual(values = c("Within plot" = 1, "Between plots" = 0.45), name = NULL) +
  labs(x = "Absolute change from no planting / no protection to planting / protection\n(units as in panel titles; percentage points for shares; 95% CI)",
       y = NULL) +
  theme_paper() +
  theme(legend.position = "bottom", strip.background = element_blank(),
        panel.spacing.x = unit(1, "lines"), panel.spacing.y = unit(0.8, "lines"))

p_within_between_abs

ggsave("outFigsCZ/p_within_between_abs.png", p_within_between_abs,
       width = 5, height = 6, dpi = 300, bg = "white")



# 20261221 -------------------------------------------------------------------

# A. Richness per scale for the management figure ------------------------------
form_rich_scale <- sp_richness ~ planting_pred + browsing_pred + elev_100 +
  s(time_snc_full_disturbance, k = 6) + year_f +
  s(plot_id, bs = "re") + s(x, y, bs = "tp", k = 20)

d_rich_sub  <- both_levels_crossscale %>% filter(level == "subplot")
d_rich_plot <- both_levels_crossscale %>% filter(level == "plot")

gam_rich_sub     <- gam(form_rich_scale, data = d_rich_sub,
                        family = quasipoisson(link = "log"), method = "REML")
gam_rich_sub_stk <- gam(form_rich_scale, data = d_rich_sub %>% filter(dens_ha > 0),
                        family = quasipoisson(link = "log"), method = "REML")
gam_rich_plot    <- gam(form_rich_scale, data = d_rich_plot,
                        family = quasipoisson(link = "log"), method = "REML")

fin.models.mng <- c(fin.models.all_spatial[c("hgt", "cvpos", "eff")],
                    list(rich_sub = gam_rich_sub, rich_sub_stk = gam_rich_sub_stk,
                         rich_plot = gam_rich_plot),
                    fin.models.all_spatial[c("beta_bray", "adapt", "spruce")])

response_labels_sc <- c(
  hgt = "Mean height [m]", cvpos = "CV [%]", eff = "Effective species [#]",
  rich_sub = "Richness, subplot\n(all) [#]", rich_sub_stk = "Richness, subplot\n(stocked) [#]",
  rich_plot = "Richness, plot [#]",
  beta_bray = "Bray-Curtis\ndissimilarity [dim.]",
  adapt = "More drought-tolerant\nshare [%]", spruce = "Norway spruce\nshare [%]")

response_colors_sc <- c(response_colors,
                        setNames(rep("#8073ac", 3), response_labels_sc[c("rich_sub", "rich_sub_stk", "rich_plot")]))

emm_mng_sc <- purrr::map_dfr(names(fin.models.mng), function(nm)
  bind_rows(get_mng_emm(fin.models.mng[[nm]], nm, "planting_intensity"),
            get_mng_emm(fin.models.mng[[nm]], nm, "anti_browsing_intensity")))

emm_mng2_sc <- emm_mng_sc %>%
  mutate(intensity     = case_when(focal_term == "planting_intensity"      ~ planting_intensity,
                                   focal_term == "anti_browsing_intensity" ~ anti_browsing_intensity),
         response_plot = dplyr::coalesce(response, prob, rate),
         response_lab  = recode(model, !!!response_labels_sc),
         term          = recode(focal_term, !!!term_labels))

ratio_mng_sc <- purrr::map_dfr(names(fin.models.mng), function(nm)
  bind_rows(get_mng_ratio(fin.models.mng[[nm]], nm, "planting_intensity"),
            get_mng_ratio(fin.models.mng[[nm]], nm, "anti_browsing_intensity")))

ratio_mng_sc %>% mutate(across(where(is.numeric), ~ round(.x, 2)))   # table for the MS

df_pair_bars_sc <- emm_mng2_sc %>%
  select(model, focal_term, response_lab, intensity, response_plot, lower.CL, upper.CL) %>%
  mutate(across(c(response_plot, lower.CL, upper.CL),
                ~ if_else(model %in% c("adapt", "spruce", "cvpos"), .x * 100, .x))) %>%
  left_join(ratio_mng_sc %>% transmute(model, focal_term, p.value = p_contrast,
                                       p_label = ifelse(p_contrast < 0.001, "<0.001",
                                                        formatC(p_contrast, format = "f", digits = 3))),
            by = c("model", "focal_term")) %>%
  arrange(match(model, names(response_labels_sc))) %>%
  mutate(intensity_f   = factor(intensity, levels = c(0, 1), labels = c("absent", "present")),
         fill_present  = unname(response_colors_sc[as.character(response_lab)]),
         fill_hex      = if_else(intensity == 1, fill_present, scales::alpha(fill_present, 0.35)),
         response_lab  = factor(response_lab, levels = unique(response_lab)),
         p_text        = if_else(p_label == "<0.001", "p < 0.001", paste0("p = ", p_label)))

plot_mng_pairs_row_sc <- function(df, focal_term_name, row_label, show_strip = TRUE) {
  df_row   <- df %>% filter(focal_term == focal_term_name)
  df_ptext <- df_row %>% distinct(response_lab, p_text, p.value) %>%
    mutate(p_face = if_else(p.value < 0.05, "bold", "plain"))
  ggplot(df_row, aes(intensity_f, response_plot, fill = fill_hex)) +
    geom_col(width = 0.6, colour = "black", linewidth = 0.4) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15) +
    geom_text(aes(y = upper.CL,
                  label = ifelse(response_plot >= 10, sprintf("%.1f", response_plot),
                                 sprintf("%.2f", response_plot))),
              vjust = -0.5, size = 2) +
    geom_text(data = df_ptext, aes(x = 1.5, y = Inf, label = p_text, fontface = p_face),
              inherit.aes = FALSE, vjust = 1.4, size = 2) +
    scale_fill_identity() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    facet_wrap(~ response_lab, scales = "free_y", nrow = 1,
               labeller = labeller(response_lab = label_wrap_gen(width = 15))) +
    labs(x = NULL, y = row_label) +
    theme_classic(base_size = 7) +
    theme(strip.background = element_blank(),
          strip.text = if (show_strip) element_text(face = "plain", size = 7.5) else element_blank())
}

p_pairs_planting_sc <- plot_mng_pairs_row_sc(df_pair_bars_sc, "planting_intensity", "Planting", TRUE)
p_pairs_browsing_sc <- plot_mng_pairs_row_sc(df_pair_bars_sc, "anti_browsing_intensity", "Browsing protection", FALSE)
p_pairs_two_rows_sc <- p_pairs_planting_sc / p_pairs_browsing_sc +
  plot_annotation(tag_levels = list(c("[a]", "[b]")))
p_pairs_two_rows_sc

ggsave("outFigsCZ/p_pairs_two_rows_scale.png", p_pairs_two_rows_sc,
       width = 9, height = 3.5, dpi = 300, bg = "white")


# B. Density-adjusted sensitivity -----------------------------------------------
cross_dens <- purrr::imap(cross_int, function(m, nm) {
  d <- both_levels_crossscale
  if (nm == "hgt") d <- d %>% filter(mean_hgt < 6)
  update(m, . ~ . + log1p(dens_ha) + log1p(dens_ha):level, data = d)
})

lin_pct_m <- function(m, terms) {
  b <- coef(m); V <- vcov(m)
  L <- setNames(rep(0, length(b)), names(b)); L[terms] <- 1
  est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
  tibble(pct = (exp(est) - 1) * 100, lo = (exp(est - 1.96 * se) - 1) * 100,
         hi = (exp(est + 1.96 * se) - 1) * 100, p = 2 * pnorm(-abs(est / se)))
}

dens_adj <- purrr::imap_dfr(cross_dens, function(m, nm)
  bind_rows(
    lin_pct_m(m, "planting_pred")                               %>% mutate(model = nm, scale = "subplot"),
    lin_pct_m(m, c("planting_pred", "planting_pred:levelplot")) %>% mutate(model = nm, scale = "plot")))
dens_adj %>% mutate(across(where(is.numeric), ~ round(.x, 2)))



# C. Elevation effect ----------------------------------------------------------
me      <- mean(plot_coords$elev, na.rm = TRUE)
elev_at <- (c(400, 600) - me) / 100

emm_elev <- purrr::imap_dfr(fin.models.all_spatial[c("spruce", "adapt")], function(m, nm)
  as.data.frame(emmeans::emmeans(m, ~ elev_100, at = list(elev_100 = elev_at), type = "response")) %>%
    mutate(model = nm, elev_m = c(400, 600)))
emm_elev   # Fable: spruce 11% -> 25%, drought-tolerant 52% -> 36% (400 -> 600 m)

elev_pred <- purrr::imap_dfr(fin.models.all_spatial[c("spruce", "adapt")], function(m, nm)
  as.data.frame(ggeffects::ggpredict(m, terms = "elev_100 [all]")) %>%
    mutate(model = nm, elev_m = x * 100 + me))

elev_obs <- df_share_counts %>%
  transmute(elev_m = elev_100 * 100 + me,
            spruce = 100 * stems_spruce / total_stems,
            adapt  = 100 * stems_more_tolerant / total_stems) %>%
  pivot_longer(c(spruce, adapt), names_to = "model", values_to = "share")

elev_lab <- c(spruce = "Norway spruce share", adapt = "More drought-tolerant share")

elev_p <- purrr::imap_dfr(fin.models.all_spatial[c("spruce", "adapt")], function(m, nm) {
  pt <- summary(m)$p.table
  tibble(model = nm, OR = exp(pt["elev_100", 1]), p = pt["elev_100", 4])
}) %>%
  mutate(lab = paste0("OR per 100 m = ", sprintf("%.2f", OR), "\n",
                      ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "f", digits = 3)))),
         face = if_else(p < 0.05, "bold", "plain"))

p_elev_effect <- ggplot() +
  geom_point(data = elev_obs, aes(elev_m, share), alpha = 0.3, size = 0.9, colour = "grey40") +
  geom_ribbon(data = elev_pred, aes(elev_m, ymin = 100 * conf.low, ymax = 100 * conf.high, fill = model),
              alpha = 0.25) +
  geom_line(data = elev_pred, aes(elev_m, 100 * predicted, colour = model), linewidth = 0.8) +
  geom_text(data = elev_p, aes(x = 500, y = Inf, label = lab, fontface = face),
            hjust = -0.1, vjust = 1.3, size = 2.6, inherit.aes = FALSE) +
  scale_colour_manual(values = c(spruce = "#1a5c1a", adapt = "#d73027"), guide = "none") +
  scale_fill_manual(values   = c(spruce = "#1a5c1a", adapt = "#d73027"), guide = "none") +
  facet_wrap(~ model, labeller = labeller(model = elev_lab)) +
  labs(x = "Elevation [m a.s.l.]", y = "Share of stems [%]") +
  theme_paper() + theme(strip.background = element_blank())

p_elev_effect

ggsave("outFigsCZ/p_elev_effect.png", p_elev_effect, width = 6, height = 3, dpi = 300, bg = "white")



# D. Within-between: compare with Fable -----------------------------------------
wb_spruce   %>% select(term, pct, pct_lo, pct_hi, p) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
wb_tolerant %>% select(term, pct, pct_lo, pct_hi, p) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))

wb_p_all <- purrr::imap_dfr(wb_list, ~ tibble(response = .y,
                                              measure  = c("Planting", "Browsing protection"),
                                              p_wb     = c(attr(.x, "p_within_eq_between"),
                                                           attr(.x, "p_brows_wb")))) %>%
  mutate(p_holm = p.adjust(p_wb, method = "holm"))
wb_p_all %>% mutate(across(where(is.numeric), ~ round(.x, 3)))



# E1. Plot richness by planting intensity (0.5 merged into 0.4) ------------------
rich_intensity_df <- both_levels_crossscale %>%
  filter(level == "plot") %>%
  mutate(intensity = round(planting_pred, 1),
         intensity = if_else(near(planting_pred, 0.5), 0.4, intensity),
         intensity = factor(intensity))

p_rich_by_intensity <- ggplot(rich_intensity_df, aes(intensity, sp_richness)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90", width = 0.6) +
  geom_jitter(width = 0.15, height = 0.12, alpha = 0.5, size = 1.3, colour = "#8073ac") +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2, fill = "red") +
  stat_summary(fun.data = function(x) data.frame(y = 10.2, label = length(x)), geom = "text", size = 3) +
  coord_cartesian(ylim = c(0, 10.8)) +
  labs(x = "Planting intensity (share of subplots planted)", y = "Species richness per plot [#]") +
  theme_paper()
p_rich_by_intensity
ggsave("outFigsCZ/p_rich_by_intensity.png", p_rich_by_intensity, width = 5, height = 3.2, dpi = 300, bg = "white")

# E2. Subplot richness classes by planting ---------------------------------------
rich_sub_share <- both_levels_crossscale %>%
  filter(level == "subplot") %>%
  mutate(rich_class = factor(pmin(sp_richness, 4), levels = 0:4, labels = c("0", "1", "2", "3", "4+")),
         planting_f = factor(planting_pred, levels = c(0, 1), labels = c("No planting", "Planting"))) %>%
  count(planting_f, rich_class) %>%
  group_by(planting_f) %>%
  mutate(share = 100 * n / sum(n), planting_lab = paste0(planting_f, " (n = ", sum(n), ")")) %>%
  ungroup()

p_rich_sub_planting <- ggplot(rich_sub_share, aes(rich_class, share, fill = planting_lab)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("#d9d5e8", "#8073ac"), name = NULL) +
  labs(x = "Species richness per subplot [#]", y = "Share of subplots [%]") +
  theme_paper() + theme(legend.position = c(0.8, 0.85))
p_rich_sub_planting
ggsave("outFigsCZ/p_rich_sub_planting.png", p_rich_sub_planting, width = 4.5, height = 3, dpi = 300, bg = "white")



# F. Bray-Curtis: add stem density ---------------------------------------------
d_bray      <- df_beta_bray_model %>% add_xy()
m_bray_dens <- update(fin.models.all_spatial$beta_bray, . ~ . + log1p(dens_ha), data = d_bray)

summary(fin.models.all_spatial$beta_bray)$p.table[c("planting_intensity", "anti_browsing_intensity"), ]
summary(m_bray_dens)$p.table[c("planting_intensity", "anti_browsing_intensity", "log1p(dens_ha)"), ]


# G. Drought: share stems vs continuous score -----------------------------------------
drought_compare <- purrr::imap_dfr(
  list(share_binomial = fin.models.all_spatial$adapt, cwm_gamma = m_cwm_g, cwm_no_spruce = m_cwm_nosp),
  function(m, nm) {
    pt <- summary(m)$p.table
    tibble(model = nm, term = c("planting_intensity", "anti_browsing_intensity", "elev_100"),
           est = pt[term, 1], se = pt[term, 2], ratio = exp(est), p = pt[term, 4])
  })
drought_compare %>% mutate(across(where(is.numeric), ~ round(.x, 3)))


# H. Bray-Curtis null model -------------------------------------------------------
set.seed(100)
bc_null_one <- function(d, n_sim = 499) {
  X <- d %>% group_by(subplot, species) %>% summarise(n = sum(n), .groups = "drop") %>%
    pivot_wider(names_from = species, values_from = n, values_fill = 0) %>%
    select(-subplot) %>% as.matrix()
  X <- X[rowSums(X) > 0, , drop = FALSE]
  if (nrow(X) < 2) return(tibble(obs = NA_real_, exp = NA_real_, sd = NA_real_))
  obs  <- mean(vegan::vegdist(X, "bray"))
  pool <- rep(seq_len(ncol(X)), colSums(X))
  grp  <- rep(seq_len(nrow(X)), rowSums(X))
  sim  <- replicate(n_sim, {
    g <- sample(grp)
    Y <- unclass(table(factor(g, levels = seq_len(nrow(X))), factor(pool, levels = seq_len(ncol(X)))))
    mean(vegan::vegdist(Y, "bray"))
  })
  tibble(obs = obs, exp = mean(sim), sd = sd(sim))
}

bc_null <- dat_regen %>%
  mutate(plot = as.character(plot)) %>%
  filter(!is.na(n), n > 0, !is.na(species), !species %in% c("", "ots1")) %>%
  group_by(plot, year) %>%
  group_modify(~ bc_null_one(.x)) %>%
  ungroup() %>%
  mutate(dev = obs - exp, ses = if_else(sd > 0, (obs - exp) / sd, NA_real_))

d_bray_null <- d_bray %>%
  mutate(plot = as.character(plot_id)) %>%
  inner_join(bc_null, by = c("plot", "year"))

nrow(d_bray_null); cor(d_bray_null$obs, d_bray_null$beta_bray_mean, use = "complete.obs")  # should be high

form_null <- dev ~ time_snc_full_disturbance + planting_intensity + anti_browsing_intensity +
  n_subplots_nonempty + elev_100 + year_f + s(plot_id, bs = "re") + s(x, y, bs = "tp", k = 20)

m_bc_dev <- gam(form_null,                  data = d_bray_null, method = "REML")
m_bc_exp <- gam(update(form_null, exp ~ .), data = d_bray_null, method = "REML")
m_bc_obs <- gam(update(form_null, obs ~ .), data = d_bray_null, method = "REML")

bc_null_tab <- purrr::imap_dfr(list(observed = m_bc_obs, expected_null = m_bc_exp, deviation = m_bc_dev),
                               function(m, nm) {
                                 pt <- summary(m)$p.table[c("planting_intensity", "anti_browsing_intensity"), , drop = FALSE]
                                 tibble(resp = nm, term = rownames(pt), est = pt[, 1], se = pt[, 2], p = pt[, 4])
                               })
bc_null_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))



# Forest plot: planting and browsing protection ----------------------------------
forest_df <- ratio_mng_sc %>%
  mutate(response_lab = gsub("\n", " ", recode(model, !!!response_labels_sc)),
         response_lab = factor(response_lab, levels = rev(unique(response_lab))),
         measure      = gsub("\n", " ", recode(focal_term, !!!term_labels)),
         est = 1 + estimate_pct / 100, lo = 1 + lower_pct / 100, hi = 1 + upper_pct / 100,
         sig    = p_contrast < 0.05,
         p_lab  = ifelse(p_contrast < 0.001, "<0.001", formatC(p_contrast, format = "f", digits = 3)),
         p_face = if_else(sig, "bold", "plain"),
         y_pos  = as.numeric(response_lab) + if_else(measure == levels(factor(measure))[1], -0.17, 0.17),
         col    = unname(response_colors_sc[as.character(recode(model, !!!response_labels_sc))]),
         shape_key = paste0(measure, ", ", if_else(sig, "p < 0.05", "n.s.")))

n_resp <- nlevels(forest_df$response_lab)
unique(forest_df$shape_key)   # must give exactly the four names in shape_vals

shape_vals <- c("Planting, p < 0.05" = 16, "Planting, n.s." = 1,
                "Browsing protection, p < 0.05" = 17, "Browsing protection, n.s." = 2)

p_forest_sc <- ggplot(forest_df, aes(est, y_pos, shape = shape_key)) +
  geom_vline(xintercept = 1, linewidth = 0.3, linetype = "dashed") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = col), orientation = "y", linewidth = 0.5) +
  geom_point(aes(colour = col), size = 2, stroke = 0.6) +
  geom_text(aes(x = 9, label = p_lab, fontface = p_face), colour = "grey20",
            hjust = 0, size = 2.3, show.legend = FALSE) +
  annotate("text", x = 9, y = n_resp + 0.6, label = "p", hjust = 0, size = 2.5, fontface = "italic") +
  scale_y_continuous(breaks = seq_len(n_resp), labels = levels(forest_df$response_lab),
                     expand = expansion(add = c(0.5, 0.8))) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4), labels = c("-75", "-50", "0", "+100", "+300")) +
  coord_cartesian(xlim = c(0.2, 14), clip = "off") +
  scale_colour_identity() +
  scale_shape_manual(values = shape_vals, breaks = names(shape_vals), name = NULL) +
  guides(shape = guide_legend(nrow = 2, override.aes = list(colour = "grey30"))) +
  labs(x = "Change in predicted response, absent to present [%]", y = NULL) +
  theme_paper() + theme(legend.position = "top", plot.margin = margin(14, 5, 5, 5))
p_forest_sc

ggsave("outFigsCZ/p_forest_scale.png", p_forest_sc, width = 7, height = 5, dpi = 600, bg = "white")




# export final models

final_models <- list(
  main = fin.models.mng,
  sensitivity = c(list(rich_pooled = fin.models.all_spatial$rich),
                  setNames(cross_int,  paste0("scaleint_", names(cross_int))),
                  setNames(cross_dens, paste0("dens_",     names(cross_dens))),
                  list(bray_dens = m_bray_dens, bc_obs = m_bc_obs, bc_exp = m_bc_exp, bc_dev = m_bc_dev,
                       cwm_gamma = m_cwm_g, cwm_no_spruce = m_cwm_nosp,
                       wb_hgt = m_hgt_wb, wb_cv = m_cv_wb, wb_eff = m_eff_wb, wb_rich = m_rich_wb,
                       wb_spruce = m_spruce_sub, wb_tolerant = m_tolerant_sub)))
saveRDS(final_models, "outModel/final_models_20261222.rds")