# ============================================================================
# Hurricane Florence - Buprenorphine for Pain Analysis
# ============================================================================

# ============================================================================
# 1. Load Libraries
# ============================================================================
library(dplyr)
library(readxl)
library(lubridate)
library(ISOweek)
library(ggplot2)
library(sf)
library(tigris)
library(terra)
library(tidycensus)
library(tidyverse)
library(purrr)
library(cmdstanr)
library(sc.interface)
library(stringr)

# ============================================================================
# 2. Set Working Directory and Paths
# ============================================================================
# Run this script from the top level of the repository.
# Raw data files are expected in data/ (see data/README.md).
data_dir <- "data/"
stan_dir <- "stan/"
fig_dir  <- "figures/"
dir.create(fig_dir, showWarnings = FALSE)

# ============================================================================
# 3. Load Data
# ============================================================================
bup_patient     <- read.csv(paste0(data_dir, "rad_pain_obj02_2018_revB.csv"))
load(paste0(data_dir, "nc_soil_2017_2018.Rdata"))
NC_demographics <- read_excel(paste0(data_dir, "NC_2016_reduced.xlsx"))
hud_crosswalk   <- read_xlsx(paste0(data_dir, "ZIP_TRACT_122020.xlsx"))

# ============================================================================
# 4. Define Key Dates
# ============================================================================
start_date      <- as.Date("2018-04-14")
end_date        <- as.Date("2018-10-22")
evacuation_date <- as.Date("2018-09-10")
treated_zip3s   <- c("278", "279", "284", "285")
excluded_zip3s  <- c("283", "275")

# ============================================================================
# 5. Aggregate Population to ZIP3 Level
# ============================================================================
nc_zip3_pop <- NC_demographics %>%
  mutate(zip3 = substr(as.character(zcta5), 1, 3)) %>%
  group_by(zip3) %>%
  summarise(TotPop = sum(TotPop, na.rm = TRUE))

# ============================================================================
# 6. Process Patient-Level Buprenorphine Data
# ============================================================================
nc_bup_patient <- bup_patient %>%
  mutate(
    date     = ISOweek::ISOweek2date(paste0(ISO_DATE, "-1")),
    PAT_ZIP3 = as.character(PAT_ZIP3)
  ) %>%
  filter(date >= start_date & date <= end_date) %>%
  group_by(PAT_ZIP3, date) %>%
  summarise(
    ltot_count  = sum(LTOT_COUNT, na.rm = TRUE),
    total_count = sum(COUNT_TOTAL, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(nc_zip3_pop, by = c("PAT_ZIP3" = "zip3")) %>%
  mutate(
    log_ltot_rate = log((ltot_count + 1) / TotPop),
    week_counter  = as.numeric(date - start_date) %/% 7 + 1
  ) %>%
  filter(PAT_ZIP3 != "28")

# ============================================================================
# 7. Process Streamflow Data
# ============================================================================
nc_streamflow_clean <- nc_soil %>%
  mutate(date = as.Date(as.character(time), format = "%Y%m%d")) %>%
  filter(date >= start_date & date <= end_date + 1) %>%
  mutate(stream7day = coalesce(percFlow7day, avg.HUC8.7day, avg.HUC6.7day, avg.HUC4.7day)) %>%
  filter(!is.na(stream7day))

nc_zip3_boundaries <- zctas(cb = TRUE, starts_with = c("27", "28"), year = 2020) %>%
  mutate(zip3 = substr(ZCTA5CE20, 1, 3)) %>%
  group_by(zip3) %>%
  summarise(geometry = st_union(geometry), .groups = "drop") %>%
  filter(zip3 %in% nc_zip3_pop$zip3)

soil_points <- nc_streamflow_clean %>%
  select(grid, lon, lat) %>%
  distinct() %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326)

nc_zip3_boundaries <- st_transform(nc_zip3_boundaries, crs = st_crs(soil_points))

grid_to_zip3 <- st_join(soil_points, nc_zip3_boundaries) %>%
  st_drop_geometry() %>%
  select(grid, zip3) %>%
  filter(!is.na(zip3))

all_zip3s      <- unique(nc_zip3_boundaries$zip3)
missing_zip3s  <- setdiff(all_zip3s, unique(grid_to_zip3$zip3))

if (length(missing_zip3s) > 0) {
  missing_centroids <- nc_zip3_boundaries %>%
    filter(zip3 %in% missing_zip3s) %>%
    st_centroid()
  
  closest_assignments <- do.call(rbind, lapply(missing_zip3s, function(z) {
    target <- missing_centroids %>% filter(zip3 == z)
    idx    <- which.min(st_distance(target, soil_points))
    data.frame(grid = soil_points$grid[idx], zip3 = z)
  }))
  
  grid_to_zip3 <- bind_rows(grid_to_zip3, closest_assignments)
}

streamflow_by_zip3 <- nc_streamflow_clean %>%
  left_join(grid_to_zip3, by = "grid") %>%
  filter(!is.na(zip3)) %>%
  mutate(week_counter = as.numeric(date - start_date) %/% 7 + 1) %>%
  group_by(zip3, week_counter) %>%
  summarise(stream7day = mean(stream7day, na.rm = TRUE), .groups = "drop")

# ============================================================================
# 8. Prepare Stacked Panel Data
# ============================================================================
stacked4_data_pat <- nc_bup_patient %>%
  left_join(streamflow_by_zip3, by = c("PAT_ZIP3" = "zip3", "week_counter")) %>%
  filter(!PAT_ZIP3 %in% excluded_zip3s) %>%
  mutate(
    D = ifelse(PAT_ZIP3 %in% treated_zip3s & week_counter >= 22, 1, 0),
    zcta3  = PAT_ZIP3,
    week = week_counter,
    BupLog = log_ltot_rate
  ) %>%
  filter(!is.na(stream7day)) %>%
  select(zcta3, week, BupLog, stream7day, D) %>%
  distinct(zcta3, week, .keep_all = TRUE) %>%
  as.data.frame()

cat("Units:", length(unique(stacked4_data_pat$zcta3)), "\n")
cat("Observations:", nrow(stacked4_data_pat), "\n")

# ============================================================================
# 9. Tract-Based Evacuation Rates
# ============================================================================
all_counties <- c(
  "Beaufort", "Bertie", "Craven", "Dare", "Edgecombe", "Franklin",
  "Gates", "Greene", "Halifax", "Hertford", "Hyde", "Johnston",
  "Martin", "Nash", "Northampton", "Pamlico", "Pitt", "Tyrrell",
  "Warren", "Washington", "Wayne", "Wilson",
  "Camden", "Chowan", "Currituck", "Pasquotank", "Perquimans",
  "Bladen", "Brunswick", "Columbus", "Cumberland", "Duplin",
  "New Hanover", "Onslow", "Pender", "Robeson", "Sampson",
  "Carteret", "Jones", "Lenoir"
)

nc_tracts_raw <- get_decennial(
  geography = "tract",
  variables = "P1_001N",
  state = "NC",
  year = 2020
)

nc_tracts <- nc_tracts_raw %>%
  mutate(county_name = gsub(".*, (.*) County, North Carolina", "\\1", NAME)) %>%
  filter(county_name %in% all_counties) %>%
  left_join(tracts(state = "NC", year = 2020) %>% select(GEOID, geometry), by = "GEOID") %>%
  st_as_sf()

nc_counties <- counties(state = "NC", year = 2020)
nc_places <- places(state = "NC", year = 2020)

whole_county_evac <- c(
  "Craven", "Pamlico", "Hyde", "Tyrrell", "Dare", "Jones",
  "Beaufort", "Camden", "Perquimans", "Lenoir", "Duplin",
  "Columbus", "New Hanover"
)

whole_county_tracts <- nc_tracts %>%
  filter(county_name %in% whole_county_evac) %>%
  mutate(evacuated_place = county_name)

evacuated_place_names <- c(
  "Holden Beach", "Oak Island", "Atlantic Beach", "Emerald Isle",
  "Indian Beach", "Pine Knoll Shores", "Topsail Beach", "Surf City"
)

tracts_in_places <- nc_tracts %>%
  st_transform(st_crs(nc_places)) %>%
  st_join(
    nc_places %>%
      filter(NAME %in% evacuated_place_names) %>%
      select(evacuated_place = NAME),
    join = st_intersects
  ) %>%
  filter(!is.na(evacuated_place))

brunswick_onslow <- nc_counties %>% filter(NAME %in% c("Brunswick", "Onslow"))

unincorporated_tracts <- nc_tracts %>%
  filter(county_name %in% c("Brunswick", "Onslow")) %>%
  st_join(
    nc_places %>%
      st_transform(st_crs(nc_tracts)) %>%
      st_intersection(brunswick_onslow) %>%
      select(place_name = NAME),
    join = st_intersects
  ) %>%
  filter(is.na(place_name)) %>%
  mutate(evacuated_place = "unincorporated")

cape_fear_river <- map_dfr(
  c("Cumberland", "Bladen", "Harnett", "Pender", "New Hanover"),
  function(co) area_water(state = "NC", county = co, year = 2020) %>%
    filter(grepl("Cape Fear", FULLNAME, ignore.case = TRUE))
) %>% st_union()

cumberland_cape_fear_tracts <- nc_tracts %>%
  filter(county_name == "Cumberland") %>%
  st_intersection(
    cape_fear_river %>%
      st_transform(32617) %>%
      st_buffer(1609.34) %>%
      st_transform(st_crs(nc_tracts))
  ) %>%
  mutate(evacuated_place = "Cape Fear River 1mi")

bladen_evacuated_tracts <- nc_tracts %>%
  filter(county_name == "Bladen") %>%
  st_join(
    nc_places %>%
      st_transform(st_crs(nc_tracts)) %>%
      filter(NAME == "Kelly") %>%
      select(place_name = NAME),
    join = st_intersects
  ) %>%
  filter(!is.na(place_name)) %>%
  mutate(evacuated_place = "Kelly/Rowan")

bertie_martin_tracts <- nc_tracts %>%
  filter(county_name %in% c("Bertie", "Martin")) %>%
  st_intersection(
    map_dfr(c("Bertie", "Martin"), function(co) area_water(state = "NC", county = co, year = 2020)) %>%
      st_union() %>%
      st_transform(32617) %>%
      st_buffer(500) %>%
      st_transform(st_crs(nc_tracts))
  ) %>%
  mutate(evacuated_place = "waterfront")

all_evacuated_tracts <- bind_rows(
  whole_county_tracts %>% select(GEOID, value, county_name, evacuated_place),
  tracts_in_places %>% select(GEOID, value, county_name, evacuated_place),
  unincorporated_tracts %>% select(GEOID, value, county_name, evacuated_place),
  cumberland_cape_fear_tracts %>% select(GEOID, value, county_name, evacuated_place),
  bladen_evacuated_tracts %>% select(GEOID, value, county_name, evacuated_place),
  bertie_martin_tracts %>% select(GEOID, value, county_name, evacuated_place)
) %>%
  distinct(GEOID, .keep_all = TRUE)

hud_nc <- hud_crosswalk %>%
  filter(substr(TRACT, 1, 2) == "37") %>%
  mutate(zip3 = substr(ZIP, 1, 3))

evac_pop_zip3 <- all_evacuated_tracts %>%
  as.data.frame() %>%
  select(GEOID, value) %>%
  left_join(hud_nc, by = c("GEOID" = "TRACT")) %>%
  filter(zip3 %in% treated_zip3s) %>%
  group_by(zip3) %>%
  summarise(evac_pop = sum(value * RES_RATIO, na.rm = TRUE))

total_pop_zip3 <- nc_tracts_raw %>%
  left_join(hud_nc, by = c("GEOID" = "TRACT")) %>%
  filter(zip3 %in% treated_zip3s) %>%
  group_by(zip3) %>%
  summarise(total_pop = sum(value * RES_RATIO, na.rm = TRUE))

evac_rate_tract_final <- evac_pop_zip3 %>%
  left_join(total_pop_zip3, by = "zip3") %>%
  mutate(evac_rate = evac_pop / total_pop)

erate_tract <- setNames(evac_rate_tract_final$evac_rate, evac_rate_tract_final$zip3)
print(erate_tract)

# ============================================================================
# 10. Wishart Prior Matrix
# ============================================================================
prior_sd <- 1
prior_corr <- 0.3
Psi_4 <- diag(4) * prior_sd^2
for (pair in list(c(1,2), c(2,1), c(1,4), c(4,1), c(3,4), c(4,3))) {
  Psi_4[pair[1], pair[2]] <- prior_corr * prior_sd^2
}
colnames(Psi_4) <- rownames(Psi_4) <- names(erate_tract)

# ============================================================================
# 11. Fit All Three Models
# ============================================================================

# Model 1: Static model (p_it = p_i, no temporal decay)
stan_sc_static <- run_sc(
  data = stacked4_data_pat,
  response = "BupLog",
  panel_index = c("zcta3", "week"),
  covars = "stream7day",
  treated_index = "D",
  prop_treated = erate_tract,
  wishart_df = 5,
  wishart_cov = Psi_4,
  num_latent = 4,
  stan_warmup = 5000,
  stan_iter = 10000,
  stan_ad = 0.99,
  stan_mt = 15,
  backends = "st",
  include_covars = "st",
  include_ce_random_effects = FALSE
)

# Model 2: Florence decomposition model (proposed)
stan_sc_florence <- run_sc(
  data = stacked4_data_pat,
  response = "BupLog",
  panel_index = c("zcta3", "week"),
  covars = "stream7day",
  treated_index = "D",
  prop_treated = erate_tract,
  wishart_df = 5,
  wishart_cov = Psi_4,
  num_latent = 4,
  stan_warmup = 5000,
  stan_iter = 10000,
  stan_ad = 0.99,
  stan_mt = 15,
  backends = "st",
  include_covars = "st",
  include_ce_random_effects = FALSE,
  florence_disruption_input = TRUE
)

# Model 3: No decomposition model
stan_model_no_decomp <- cmdstanr::cmdstan_model(
  stan_file = paste0(stan_dir, "sc_stan_no_decomp.stan"),
  stanc_options = list("O1")
)

stan_data_no_decomp <- stan_sc_florence$st_fit$meta$stan_data

fit_no_decomp <- stan_model_no_decomp$sample(
  data = stan_data_no_decomp,
  iter_warmup = 5000,
  iter_sampling = 10000,
  adapt_delta = 0.99,
  max_treedepth = 15,
  parallel_chains = 4,
  output_dir = "./"
)

# ============================================================================
# 12. Save Fitted Models
# ============================================================================
saveRDS(stan_sc_static, "stan_sc_static.rds")
saveRDS(stan_sc_florence,"stan_sc_florence.rds")
saveRDS(fit_no_decomp, "stan_sc_no_decomp.rds")

# ============================================================================
# 13. Extract Effects
# ============================================================================
s_max <- max(apply(
  stacked4_data_pat %>%
    tidyr::pivot_wider(names_from = zcta3, values_from = BupLog, id_cols = week) %>%
    select(-week) %>%
    as.matrix(),
  2, sd, na.rm = TRUE
))

extract_effects_sc <- function(stan_fit, model_name) {
  summary_all <- stan_fit$st_fit$posterior$summary()
  treated_indices <- stan_fit$st_fit$meta$treated_indices
  treated_units <- stan_fit$st_fit$meta$unit_names[treated_indices]
  mean_p_tv <- rowMeans(stan_fit$st_fit$meta$stan_data$mu_p)
  
  delta_summary <- summary_all[grepl("^effs\\[", summary_all$variable), ]
  
  bind_rows(lapply(seq_along(treated_units), function(i) {
    delta_summary %>%
      filter(grepl(paste0("^effs\\[2[2-8],", i, "\\]"), variable)) %>%
      mutate(
        week = as.numeric(sub("effs\\[(\\d+),.*", "\\1", variable)),
        effect_pct = (exp(mean) - 1) * 100,
        lower_pct = (exp(q5) - 1) * 100,
        upper_pct = (exp(q95) - 1) * 100,
        unit = treated_units[i],
        model = model_name
      ) %>%
      select(week, effect_pct, lower_pct, upper_pct, unit, model)
  }))
}

extract_mt_sc <- function(stan_fit, model_name) {
  summary_all <- stan_fit$st_fit$posterior$summary()
  mean_p_tv <- rowMeans(stan_fit$st_fit$meta$stan_data$mu_p)
  
  summary_all %>%
    filter(grepl("^ce_mean\\[", variable)) %>%
    mutate(
      post_week = as.integer(str_extract(variable, "\\d+")),
      week = post_week + 21,
      mean_p_week = mean_p_tv[post_week],
      m_t_pct = (exp(mean * s_max * mean_p_week) - 1) * 100,
      m_t_lower_pct = (exp(q5   * s_max * mean_p_week) - 1) * 100,
      m_t_upper_pct = (exp(q95  * s_max * mean_p_week) - 1) * 100,
      model = model_name
    ) %>%
    select(week, post_week, m_t_pct, m_t_lower_pct, m_t_upper_pct, model)
}

extract_effects_nodecomp <- function(fit, model_name, stan_data) {
  summary_all <- fit$summary()
  treated_units <- colnames(stan_data$Y_obs)[stan_data$treated_units]
  treated_time <- stan_data$treated_time
  
  effects <- summary_all %>%
    filter(grepl("^causal_effects_scaled\\[", variable)) %>%
    mutate(
      row = as.integer(sub("causal_effects_scaled\\[(\\d+),(\\d+)\\]", "\\1", variable)),
      col = as.integer(sub("causal_effects_scaled\\[(\\d+),(\\d+)\\]", "\\2", variable)),
      week = row + treated_time - 1,
      effect_pct = (exp(mean) - 1) * 100,
      lower_pct = (exp(q5) - 1) * 100,
      upper_pct = (exp(q95) - 1) * 100,
      unit = treated_units[col],
      model = model_name
    ) %>%
    select(week, effect_pct, lower_pct, upper_pct, unit, model)
  
  mt <- summary_all %>%
    filter(grepl("^ce_mean\\[", variable)) %>%
    mutate(
      post_week = as.integer(str_extract(variable, "\\d+")),
      week = post_week + treated_time - 1,
      m_t_pct = (exp(mean * max(apply(stan_data$Y_obs, 2, sd))) - 1) * 100,
      m_t_lower_pct = (exp(q5   * max(apply(stan_data$Y_obs, 2, sd))) - 1) * 100,
      m_t_upper_pct = (exp(q95  * max(apply(stan_data$Y_obs, 2, sd))) - 1) * 100,
      model = model_name
    ) %>%
    select(week, post_week, m_t_pct, m_t_lower_pct, m_t_upper_pct, model)
  
  list(effects = effects, m_t = mt)
}

extract_betas_sc <- function(stan_fit, model_name) {
  summary_all <- stan_fit$st_fit$posterior$summary()
  treated_units <- stan_fit$st_fit$meta$unit_names[stan_fit$st_fit$meta$treated_indices]
  
  summary_all[grepl("^beta\\[", summary_all$variable), ] %>%
    {bind_rows(lapply(seq_along(treated_units), function(i) {
      filter(., grepl(paste0("^beta\\[(\\d+),", i, "\\]"), variable)) %>%
        mutate(
          week = as.integer(sub("beta\\[(\\d+),.*", "\\1", variable)),
          mean_beta = mean,
          lower_b = q5,
          upper_b = q95,
          unit = treated_units[i],
          model = model_name
        ) %>%
        select(week, mean_beta, lower_b, upper_b, unit, model)
    }))}
}

# Extract all results
effects_static <- extract_effects_sc(stan_sc_static, "Static")
effects_florence <- extract_effects_sc(stan_sc_florence, "Florence")
mt_static <- extract_mt_sc(stan_sc_static, "Static")
mt_florence <- extract_mt_sc(stan_sc_florence, "Florence")
betas_static <- extract_betas_sc(stan_sc_static, "Static")
betas_florence <- extract_betas_sc(stan_sc_florence, "Florence")

nd_results <- extract_effects_nodecomp(fit_no_decomp, "No Decomp", stan_data_no_decomp)
effects_nodecomp <- nd_results$effects
mt_nodecomp <- nd_results$m_t

# Combine all effects
effects_florence <- effects_florence %>% mutate(model = "Proposed")
mt_florence      <- mt_florence %>% mutate(model = "Proposed")
betas_florence   <- betas_florence %>% mutate(model = "Proposed")

# Recreate combined effects with new label
all_effects <- bind_rows(effects_static, effects_florence, effects_nodecomp)

# ============================================================================
# 14. Summary Table: CI Width Comparison at Week 22 and Average
# ============================================================================
table_week22 <- all_effects %>%
  filter(week == 22) %>%
  mutate(ci_width = upper_pct - lower_pct) %>%
  select(unit, model, effect_pct, ci_width) %>%
  arrange(unit, model)

table_avg <- all_effects %>%
  mutate(ci_width = upper_pct - lower_pct) %>%
  group_by(unit, model) %>%
  summarise(
    mean_effect = mean(effect_pct),
    mean_ci_width = mean(ci_width),
    .groups = "drop"
  ) %>%
  arrange(unit, model)

cat("\n=== Week 22 Effects and CI Widths ===\n")
print(table_week22)
cat("\n=== Average Effects and CI Widths (All Post-Treatment Weeks) ===\n")
print(table_avg)

write.csv(table_week22, paste0(fig_dir, "table_week22.csv"), row.names = FALSE)
write.csv(table_avg, paste0(fig_dir, "table_avg.csv"),    row.names = FALSE)

# ============================================================================
# 15. Plot: Individual ZIP3 Effects for Each Model
# ============================================================================
zip3_colors <- c("278" = "steelblue", "279" = "darkgreen",
                 "284" = "firebrick", "285" = "purple")

plot_zip3_effect <- function(effects_df, mt_df, model_name) {
  for (zip3 in treated_zip3s) {
    zip3_effects <- effects_df %>% filter(unit == zip3)
    p <- ggplot(zip3_effects, aes(x = week)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      geom_ribbon(aes(ymin = lower_pct, ymax = upper_pct),
                  fill = zip3_colors[zip3], alpha = 0.2) +
      geom_line(aes(y = effect_pct), color = zip3_colors[zip3], size = 1.5) +
      geom_point(aes(y = effect_pct), color = zip3_colors[zip3], size = 2) +
      geom_line(data = mt_df, aes(y = m_t_pct),
                color = "black", linetype = "dashed", size = 1) +
      geom_vline(xintercept = 22, linetype = "dashed", color = "red", alpha = 0.8) +
      scale_x_continuous(
        breaks = 22:28,
        labels = c("Sep 10", "Sep 17", "Sep 24", "Oct 1", "Oct 8", "Oct 15", "Oct 22")
      ) +
      labs(
        title = paste0("ZIP3 ", zip3, " - ", model_name),
        x = "Date (2018)",
        y = "% Change in LTOT Buprenorphine Dispensing"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        axis.title = element_text(size = 14),
        axis.text = element_text(size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
    ggsave(paste0(fig_dir, "ZIP3_", zip3, "_", gsub(" ", "_", model_name), ".pdf"),
           plot = p, width = 10, height = 6)
  }
}

plot_zip3_effect(effects_static,   mt_static,   "Static")
plot_zip3_effect(effects_florence, mt_florence, "Proposed")

# For no decomp - mt has different structure
mt_nodecomp_plot <- mt_nodecomp %>%
  select(week, m_t_pct, m_t_lower_pct, m_t_upper_pct, model)
plot_zip3_effect(effects_nodecomp, mt_nodecomp_plot, "No_Decomp")

# ============================================================================
# 16. Plot: Three-Model Comparison Per ZIP3
# ============================================================================
ggplot(all_effects, aes(x = week, color = model, fill = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = lower_pct, ymax = upper_pct), alpha = 0.15, color = NA) +
  geom_line(aes(y = effect_pct), size = 1) +
  geom_point(aes(y = effect_pct), size = 1.5) +
  geom_vline(xintercept = 22, linetype = "dashed", color = "red", alpha = 0.8) +
  facet_wrap(~unit, ncol = 2, scales = "free_y") +
  scale_color_manual(values = c(
    "Proposed" = "steelblue",
    "Static" = "darkgreen",
    "No Decomp" = "firebrick"
  )) +
  scale_fill_manual(values = c(
    "Proposed" = "steelblue",
    "Static" = "darkgreen",
    "No Decomp" = "firebrick"
  )) +
  scale_x_continuous(
    breaks = 22:28,
    labels = c("Sep 10", "Sep 17", "Sep 24", "Oct 1", "Oct 8", "Oct 15", "Oct 22")
  ) +
  labs(
    title = "",
    x = "Date (2018)",
    y = "% Change in LTOT Buprenorphine Dispensing",
    color = "Model",
    fill  = "Model"
  ) +
  theme_minimal() +
  theme(
    #plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    strip.text   = element_text(size = 20, face = "bold")
  )
ggsave(paste0(fig_dir, "comparison_three_models.pdf"), width = 14, height = 10)

# ============================================================================
# 17. Plot: Beta Coefficients (Florence and Static Only)
# ============================================================================
plot_betas <- function(betas_df, model_name) {
  for (zip3 in treated_zip3s) {
    zip3_betas <- betas_df %>%
      filter(unit == zip3) %>%
      mutate(week = week + 21)
    p <- ggplot(zip3_betas, aes(x = week)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      geom_ribbon(
        aes(ymin = (exp(lower_b * s_max) - 1) * 100,
            ymax = (exp(upper_b * s_max) - 1) * 100),
        fill = zip3_colors[zip3], alpha = 0.2
      ) +
      geom_line(aes(y = (exp(mean_beta * s_max) - 1) * 100),
                color = zip3_colors[zip3], size = 1.5) +
      geom_point(aes(y = (exp(mean_beta * s_max) - 1) * 100),
                 color = zip3_colors[zip3], size = 2) +
      geom_vline(xintercept = 22, linetype = "dashed", color = "red", alpha = 0.8) +
      scale_x_continuous(
        breaks = 22:28,
        labels = c("Sep 10", "Sep 17", "Sep 24", "Oct 1", "Oct 8", "Oct 15", "Oct 22")
      ) +
      labs(
        title = paste0("ZIP3 ", zip3, " - Beta (", model_name, ")"),
        x = "Date (2018)",
        y = "Beta (%)"
      ) +
      theme_minimal() +
      theme(
        #plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
    ggsave(paste0(fig_dir, "Beta_ZIP3_", zip3, "_", gsub(" ", "_", model_name), ".pdf"),
           plot = p, width = 10, height = 6)
  }
}

plot_betas(betas_static,   "Static")
plot_betas(betas_florence, "Proposed")

# ============================================================================
# 18. Data Visualization Plots
# ============================================================================

# Quantile band plot
quantile_band <- stacked4_data_pat %>%
  filter(!zcta3 %in% treated_zip3s) %>%
  group_by(week) %>%
  summarise(q025 = quantile(BupLog, 0.025), q975 = quantile(BupLog, 0.975), .groups = "drop")

treated_series <- stacked4_data_pat %>% filter(zcta3 %in% treated_zip3s)

ggplot() +
  geom_ribbon(data = quantile_band,
              aes(x = week, ymin = q025, ymax = q975),
              fill = "gray80", alpha = 0.5) +
  geom_line(data = treated_series,
            aes(x = week, y = BupLog, color = zcta3), size = 0.8) +
  geom_point(data = treated_series,
             aes(x = week, y = BupLog, color = zcta3), size = 1.5) +
  geom_vline(xintercept = 22, linetype = "dashed", color = "red", alpha = 0.8) +
  scale_color_manual(
    values = zip3_colors,
    labels = paste0("ZIP3 ", names(zip3_colors))
  ) +
  scale_x_continuous(
    breaks = c(1, 5, 10, 15, 20, 22, 23, 24, 25, 26, 27, 28),
    labels = c("Apr 14", "May 12", "Jun 16", "Jul 21",
               "Aug 25", "Sep 10", "Sep 17", "Sep 24",
               "Oct 1", "Oct 8", "Oct 15", "Oct 22")
  ) +
  labs(x = "Date", y = "Log LTOT Dispensing Rate", color = "ZIP3") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.title = element_text(size = 14),
    axis.text.y = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.position = "bottom"
  )
ggsave(paste0(fig_dir, "ltot_raw_timeseries.pdf"), width = 12, height = 6)

# NC ZIP3 Map
nc_zip3_map <- zctas(cb = TRUE, starts_with = c("27", "28"), year = 2020) %>%
  mutate(zip3 = substr(ZCTA5CE20, 1, 3)) %>%
  group_by(zip3) %>%
  summarise(geometry = st_union(geometry), .groups = "drop") %>%
  filter(zip3 %in% nc_zip3_pop$zip3) %>%
  mutate(highlight = ifelse(zip3 %in% treated_zip3s, zip3, "Other"))

map_colors <- c(zip3_colors, "Other" = "gray90")
map_border <- c(zip3_colors, "Other" = "gray70")

ggplot(nc_zip3_map) +
  geom_sf(aes(fill = highlight, color = highlight),
          linewidth = ifelse(nc_zip3_map$highlight == "Other", 0.2, 1.2)) +
  scale_fill_manual(
    values = map_colors,
    labels = c(paste0("ZIP3 ", treated_zip3s), "Other NC ZIP3s")
  ) +
  scale_color_manual(
    values = map_border,
    labels = c(paste0("ZIP3 ", treated_zip3s), "Other NC ZIP3s")
  ) +
  labs(fill = "ZIP3", color = "ZIP3") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  )
ggsave(paste0(fig_dir, "nc_zip3_map.pdf"), width = 10, height = 6)

# A bar chart or dot plot showing average CI width by ZIP3 and model, 
# ordered by p_i

table_avg %>%
  mutate(
    unit = factor(unit, levels = c("278", "279", "285", "284"),
                  labels = c("278 (p=0.262)", "279 (p=0.416)",
                             "285 (p=0.453)", "284 (p=0.702)")),
    model = factor(model, levels = c("No Decomp", "Static", "Proposed"))
  ) %>%
  ggplot(aes(x = unit, y = mean_ci_width, fill = model)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c(
    "Proposed"  = "steelblue",
    "Static"    = "darkgreen",
    "No Decomp" = "firebrick"
  )) +
  labs(
    x    = "ZIP3 (tract-based evacuation rate)",
    y    = "Average CI Width (percentage points)",
    fill = "Model"
  ) +
  theme_minimal() +
  theme(
    axis.title      = element_text(size = 13),
    axis.text       = element_text(size = 11),
    legend.position = "bottom",
    legend.text     = element_text(size = 11)
  )
ggsave(paste0(fig_dir, "ci_width_comparison.pdf"), width = 10, height = 6)

# Combine delta and beta for 278 and 284
delta_278_284 <- all_effects %>%
  filter(unit %in% c("278", "284"), model == "Proposed") %>%
  mutate(type = "Treatment Effect (δ_it)")

beta_278_284 <- betas_florence %>%
  filter(unit %in% c("278", "284")) %>%
  mutate(
    week      = week + 21,
    effect_pct = (exp(mean_beta * s_max) - 1) * 100,
    lower_pct  = (exp(lower_b * s_max) - 1) * 100,
    upper_pct  = (exp(upper_b * s_max) - 1) * 100,
    type       = "Evacuation Coefficient (β_it)"
  ) %>%
  select(week, effect_pct, lower_pct, upper_pct, unit, type)

interp_data <- bind_rows(
  delta_278_284 %>% select(week, effect_pct, lower_pct, upper_pct, unit, type),
  beta_278_284
) %>%
  mutate(
    type = factor(type, levels = c("Treatment Effect (δ_it)",
                                   "Evacuation Coefficient (β_it)")),
    unit = factor(unit, levels = c("278", "284"),
                  labels = c("ZIP3 278 (p=0.262)", "ZIP3 284 (p=0.702)"))
  )

ggplot(interp_data, aes(x = week, color = unit, fill = unit)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = lower_pct, ymax = upper_pct), alpha = 0.15, color = NA) +
  geom_line(aes(y = effect_pct), size = 1.2) +
  geom_point(aes(y = effect_pct), size = 2) +
  geom_vline(xintercept = 22, linetype = "dashed", color = "red", alpha = 0.8) +
  facet_wrap(~type, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c(
    "ZIP3 278 (p=0.262)" = "steelblue",
    "ZIP3 284 (p=0.702)" = "firebrick"
  )) +
  scale_fill_manual(values = c(
    "ZIP3 278 (p=0.262)" = "steelblue",
    "ZIP3 284 (p=0.702)" = "firebrick"
  )) +
  scale_x_continuous(
    breaks = 22:28,
    labels = c("Sep 10", "Sep 17", "Sep 24", "Oct 1", "Oct 8", "Oct 15", "Oct 22")
  ) +
  labs(
    x     = "Date (2018)",
    y     = "% Change in LTOT Buprenorphine Dispensing",
    color = "ZIP3",
    fill  = "ZIP3"
  ) +
  theme_minimal() +
  theme(
    strip.text      = element_text(size = 13, face = "bold"),
    axis.title      = element_text(size = 13),
    axis.text       = element_text(size = 11),
    axis.text.x     = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.text     = element_text(size = 11)
  )
ggsave(paste0(fig_dir, "delta_vs_beta_278_284.pdf"), width = 10, height = 10)

library(patchwork)

# Plot 1: delta_it
p_delta <- interp_data %>%
  filter(type == "Treatment Effect (δ_it)") %>%
  ggplot(aes(x = week, color = unit, fill = unit)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = lower_pct, ymax = upper_pct), alpha = 0.15, color = NA) +
  geom_line(aes(y = effect_pct), size = 1.2) +
  geom_point(aes(y = effect_pct), size = 2) +
  geom_vline(xintercept = 22, linetype = "dashed", color = "red", alpha = 0.8) +
  scale_color_manual(values = c(
    "ZIP3 278 (p=0.262)" = "steelblue",
    "ZIP3 284 (p=0.702)" = "firebrick"
  )) +
  scale_fill_manual(values = c(
    "ZIP3 278 (p=0.262)" = "steelblue",
    "ZIP3 284 (p=0.702)" = "firebrick"
  )) +
  scale_x_continuous(
    breaks = 22:28,
    labels = c("Sep 10", "Sep 17", "Sep 24", "Oct 1", "Oct 8", "Oct 15", "Oct 22")
  ) +
  labs(
    title = "",
    x     = "Date",
    y     = "% Change in LTOT Buprenorphine Dispensing",
    color = "ZIP3",
    fill  = "ZIP3"
  ) +
  theme_minimal() +
  theme(
    #plot.title      = element_text(hjust = 0.5, size = 13, face = "bold"),
    axis.title      = element_text(size = 20),
    axis.text       = element_text(size = 18),
    axis.text.x     = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.text     = element_text(size = 18)
  )

# Plot 2: beta_it
p_beta <- interp_data %>%
  filter(type == "Evacuation Coefficient (β_it)") %>%
  ggplot(aes(x = week, color = unit, fill = unit)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = lower_pct, ymax = upper_pct), alpha = 0.15, color = NA) +
  geom_line(aes(y = effect_pct), size = 1.2) +
  geom_point(aes(y = effect_pct), size = 2) +
  geom_vline(xintercept = 22, linetype = "dashed", color = "red", alpha = 0.8) +
  scale_color_manual(values = c(
    "ZIP3 278 (p=0.262)" = "steelblue",
    "ZIP3 284 (p=0.702)" = "firebrick"
  )) +
  scale_fill_manual(values = c(
    "ZIP3 278 (p=0.262)" = "steelblue",
    "ZIP3 284 (p=0.702)" = "firebrick"
  )) +
  scale_x_continuous(
    breaks = 22:28,
    labels = c("Sep 10", "Sep 17", "Sep 24", "Oct 1", "Oct 8", "Oct 15", "Oct 22")
  ) +
  labs(
    title = " ",
    x     = "Date",
    y     = " ",
    color = "ZIP3",
    fill  = "ZIP3"
  ) +
  theme_minimal() +
  theme(
    #plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.text = element_text(size = 18)
  )

# Combine side by side
combined_plot <- p_delta + p_beta +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 20))

ggsave(paste0(fig_dir, "delta_vs_beta_278_284.pdf"),
       plot = combined_plot, width = 14, height = 6)
