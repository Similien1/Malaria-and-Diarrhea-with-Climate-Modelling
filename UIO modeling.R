
# ============================================================================
# DIARRHEA MODELING PIPELINE - CLEANED & ORGANIZED
# ============================================================================

# 1. SETUP -------------------------------------------------------------------
# (Optional) setwd() and package installation
# setwd("D:/your/path")

# 2. LOAD PACKAGES ----------------------------------------------------------
#if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(
  dplyr, sf, tidyr, ggplot2, lubridate, ggtext, INLA, spdep,
  readxl, rio, here, stringr, INLAOutputs, viridis, patchwork,
  rnaturalearthdata, plotly, gganimate, leaflet, rnaturalearth, usdm,
  RColorBrewer, gifski, forecast, shiny, car, corrplot
)

# ------------------ Additional cleaning and improvements --------------------
# The full cleaned and organized script will be inserted here in the next step.
# ============================================================================
# DIARRHEA MODELING PIPELINE — CLEANED & STRUCTURED
# ============================================================================

# 1. SETUP -------------------------------------------------------------------
# (Optional) setwd("D:/your/path")


# 3. LOAD & CLEAN SPATIAL DATA ----------------------------------------------
Rwa_data <- st_read("shapefile/rwa_adm3_2006_NISR_WGS1984_20181002.shp") %>%
  mutate(
    Sec_ID = row_number(),
    ADM3_EN = case_when(
      ADM3_EN == "Mageregere" ~ "Mageragere",
      ADM3_EN == "Shyrongi"   ~ "Shyorongi",
      ADM3_EN == "Ririma"     ~ "Rilima",
      TRUE ~ ADM3_EN
    )
  ) %>%
  st_make_valid()

# Build adjacency graph for INLA
nb_obj <- poly2nb(Rwa_data, queen = FALSE)
nb2INLA("Adj_Map.graph", nb_obj)
Rwa_adj <- file.path(getwd(), "Adj_Map.graph")

# Plot Rwanda sectors
ggplot(Rwa_data) +
  geom_sf(color = "blue", fill = "white") +
  coord_sf() + theme_bw()

# 4. LOAD CLINICAL & MALARIA DATA -------------------------------------------
U5_diarrhea <- read_excel("U_5_diarrhea_climate.xlsx")
Malaria_raw <- read_excel("malaria_modelling_Oslo.xlsx")

U5_diarrhea <- U5_diarrhea %>%
  mutate(
    Sector = str_to_sentence(str_replace(Sector, "\\s*\\([^\\)]+\\)", "")),
    District = str_to_sentence(District)
  )

# 5. CLEAN U5 & MALARIA DATA ------------------------------------------------
U5_diarrhea_clean <- U5_diarrhea %>%
  group_by(District, Year) %>%
  mutate(across(c(Population, U_5_Population, U_5_Ratio, Diarrhoea_cases),
                ~ if_else(is.na(.x), median(.x, na.rm = TRUE), .x))) %>%
  ungroup() %>%
  rename(district = District, sector = Sector) %>%
  mutate(across(c(district, sector), ~ str_to_lower(str_squish(.x))),
         Year = as.integer(Year), Month = as.integer(Month))

Malaria_sub <- Malaria_raw %>%
  select(District, Sector, Year, Month, `Malaria Cases`) %>%
  mutate(
    district = str_to_lower(str_squish(District)),
    sector   = str_to_lower(str_squish(Sector)),
    Malaria_Cases = `Malaria Cases`
  ) %>%
  select(district, sector, Year, Month, Malaria_Cases)

# 6. MERGE DISEASE DATASETS -------------------------------------------------
Merged <- left_join(U5_diarrhea_clean, Malaria_sub,
                    by = c("district", "sector", "Year", "Month")) %>%
  replace_na(list(Malaria_Cases = 0, Diarrhoea_cases = 0)) %>%
  mutate(
    district = str_to_sentence(district),
    sector   = str_to_sentence(sector)
  )

# Join with spatial polygons
Geo_data <- merge(Rwa_data, Merged,
                  by.x = c("ADM3_EN", "ADM2_EN"),
                  by.y = c("sector", "district"),
                  all.x = FALSE)

# 7. PREPARE FOR MODELLING --------------------------------------------------
dat <- Geo_data %>%
  arrange(Sec_ID, Year, Month) %>%
  mutate(
    ID              = Sec_ID,
    Malaria_Cases   = replace_na(Malaria_Cases, 0),
    Diarrhoea_cases = replace_na(Diarrhoea_cases, 0),
    ID.time         = rep(1:(10*12), times = n_distinct(Sec_ID)),
    ID.space.time   = row_number()
  ) %>%
  rename(
    Prec              = `Precipitation (ERA5-Land)`,
    Min_temperature   = `Min_ temperature`,
    Relative_humidity = `Relative humidity (ERA5-Land)`
  )

# 7.1 LAGGED COVARIATES ------------------------------------------------------
dat <- dat %>%
  arrange(Sec_ID, Year, Month) %>%
  group_by(Sec_ID) %>%
  mutate(
    Max_temp_lag1 = lag(Max_temperature, 1),
    Max_temp_lag2 = lag(Max_temperature, 2),
    Prec_lag1     = lag(Prec, 1),
    Prec_lag2     = lag(Prec, 2),
    Min_temp_lag1 = lag(Min_temperature, 1),
    Min_temp_lag2 = lag(Min_temperature, 2),
    RH_lag1       = lag(Relative_humidity, 1),
    RH_lag2       = lag(Relative_humidity, 2),
    Air_temp_lag1 = lag(Air_Temperature, 1),
    Air_temp_lag2 = lag(Air_Temperature, 2)
  ) %>%
  ungroup()

# 8. MULTICOLLINEARITY CHECK ------------------------------------------------
df_clim <- dat %>% st_drop_geometry() %>%
  select(Max_temperature, Prec, Min_temperature, Relative_humidity, Air_Temperature) %>%
  na.omit()

par(mar = c(0, 0, 2, 0))
corrplot(cor(df_clim), method = "color", addCoef.col = "black", tl.cex = 0.8)
title("Correlation Matrix of Climate Covariates")

# VIF diagnostics
df_num <- as.data.frame(lapply(df_clim, as.numeric))
vif_res <- usdm::vif(df_num)
print(vif_res)

# 2) Priors (PC priors commonly used for BYM2)
hyper_bym2 <- list(
  prec = list(prior = "pc.prec", param = c(1, 0.01)),  # P(1/sd > 1) = 0.01
  phi  = list(prior = "pc",      param = c(0.5, 2/3))  # P(phi < 0.5) = 2/3
)


formula_bym <- as.integer(Diarrhoea_cases) ~ 1 +
  f(ID, model = "bym", graph = Rwa_adj, scale.model = TRUE, constr = TRUE) +
  f(ID.time, model = "rw1", constr = TRUE, scale.model = TRUE,
    hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01)))) +
  f(ID.space.time, model = "iid", constr = TRUE,
    hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01))))

formula_bym_climate <- update(formula_bym,
                              . ~ . + scale(Max_temperature) + scale(Prec) +
                                scale(Min_temperature) + scale(Relative_humidity)
)

formula_bym_climate_lags <- update(formula_bym,
                                   . ~ . +
                                     scale(Max_temp_lag1) + scale(Max_temp_lag2) +
                                     scale(Prec_lag1) + scale(Prec_lag2) +
                                     scale(Min_temp_lag1) + scale(Min_temp_lag2) +
                                     scale(RH_lag1) + scale(RH_lag2)
)

formula_bym2_climate <- as.integer(Diarrhoea_cases) ~ 1 +
  scale(Max_temperature) + scale(Prec) +
  scale(Min_temperature) + scale(Relative_humidity) +
  f(ID, model = "bym2", graph = Rwa_adj, scale.model = TRUE, constr = TRUE,
    hyper = hyper_bym2) +
  f(ID.time, model = "rw1", constr = TRUE, scale.model = TRUE,
    hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01)))) +
  f(ID.space.time, model = "iid", constr = TRUE,
    hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01))))

# 10. FIT MODELS -------------------------------------------------------------
fit_inla_model <- function(formula, data, offset_var) {
  inla(
    formula = formula,
    family  = "poisson",
    data    = data,
    offset  = log(offset_var / 1000),
    control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
    control.predictor = list(compute = TRUE)
  )
}

spatial_model           <- fit_inla_model(formula_bym, dat, dat$U_5_Population)
spatial_model_clima     <- fit_inla_model(formula_bym_climate, dat, dat$U_5_Population)
spatial_model_lags      <- fit_inla_model(formula_bym_climate_lags, dat, dat$U_5_Population)
spatial_model_bym2      <- fit_inla_model(formula_bym2_climate, dat, dat$U_5_Population)

# 10.1 Summaries
summary(spatial_model)
FixedEffects(spatial_model)
######&&&&&&&&&&&&&&&&&&
summary(spatial_model_clima)
FixedEffects(spatial_model_clima)
FixedEffects(spatial_model_lags)
FixedEffects(spatial_model_bym2) 


# 11. EVALUATE MODELS --------------------------------------------------------
get_model_metrics <- function(model, observed) {
  pred <- model$summary.fitted.values$mean
  waic <- model$waic$waic
  dic  <- model$dic$dic
  mlcpo <- -mean(log(model$cpo$cpo), na.rm = TRUE)
  rmse <- sqrt(mean((observed - pred)^2))
  mae  <- mean(abs(observed - pred))
  tibble(WAIC = waic, DIC = dic, MeanLogCPO = mlcpo, RMSE = rmse, MAE = mae)
}

models <- list(
  NoClimate    = spatial_model,
  Climate      = spatial_model_clima,
  Climate_Lags = spatial_model_lags,
  Climate_BYM2 = spatial_model_bym2
)

metrics_df <- bind_rows(lapply(models, get_model_metrics, dat$Diarrhoea_cases), .id = "Model")
print(metrics_df)




# 13. TEMPORAL EFFECTS ------------------------------------------------------
n_time <- length(spatial_model_clima$marginals.random$ID.time)

RR_temp <- sapply(spatial_model_clima$marginals.random$ID.time, function(m)
  inla.emarginal(function(x) exp(x), m))

CI_temp <- t(sapply(spatial_model_clima$marginals.random$ID.time, function(m)
  c(
    lo = inla.qmarginal(0.025, inla.tmarginal(exp, m)),
    hi = inla.qmarginal(0.975, inla.tmarginal(exp, m))
  )
))

temporal_df <- tibble(
  Time = seq_len(n_time),
  RR   = RR_temp,
  Low  = CI_temp[,"lo"],
  High = CI_temp[,"hi"],
  Date = as.Date("2015-01-01") %m+% months(seq_len(n_time) - 1)
)

# Plot temporal trend
ggplot(temporal_df, aes(x = Date, y = RR)) +
  geom_line(color = "darkgreen") +
  geom_ribbon(aes(ymin = Low, ymax = High), alpha = 0.2) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
  labs(title = "Temporal Trend of Rate Ratios", x = "Date", y = "Rate Ratio") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
# Now build the dataframe

# Get number of spatial units
n_sectors <- length(unique(dat$Sec_ID))

# Extract only first n marginals (structured effects)
RR_spatial <- sapply(spatial_model_clima$marginals.random$ID[1:n_sectors],
                     function(m) inla.emarginal(function(x) exp(x), m))

PP_spatial <- sapply(spatial_model_clima$marginals.random$ID[1:n_sectors],
                     function(m) 1 - inla.pmarginal(0, m))

spatial_df <- tibble(
  Sec_ID = unique(dat$Sec_ID),
  RR     = RR_spatial,
  PP     = PP_spatial
) %>%
  mutate(
    RR_cat = cut(RR, breaks = c(0, 1, 3, 18), include.lowest = TRUE),
    PP_cat = cut(PP, breaks = c(0, 0.5, 0.95, 1), include.lowest = TRUE)
  )


# 14. SPATIAL MAPS (RR & PP) ------------------------------------------------
map_rr <- left_join(Rwa_data, spatial_df, by = "Sec_ID")



# RR Map
RR<-ggplot(map_rr) +
  geom_sf(aes(fill = RR_cat), color = NA) +
  scale_fill_brewer(palette = "PuOr", na.value = "grey90") +
  labs(title = "Spatial Posterior RR", fill = "RR Category") +
  theme_void() + theme(legend.position = "bottom")

# PP Map
PP<- ggplot(map_rr) +
  geom_sf(aes(fill = PP_cat), color = NA) +
  scale_fill_viridis_d(option = "plasma", direction = -1, na.value = "grey90") +
  labs(title = "Spatial Posterior Probability", fill = "PP Category") +
  theme_void() + theme(legend.position = "bottom")

RR|PP
# 15.1 Monthly mean climate and pop
climate_means <- dat %>%
  st_drop_geometry() %>%
  group_by(Sec_ID, Month) %>%
  summarise(
    Max_temperature   = mean(Max_temperature, na.rm = TRUE),
    Prec              = mean(Prec, na.rm = TRUE),
    Min_temperature   = mean(Min_temperature, na.rm = TRUE),
    Relative_humidity = mean(Relative_humidity, na.rm = TRUE),
    U_5_Population    = last(U_5_Population),
    .groups = "drop"
  )

# 15.2 Define next 6 months
last_obs_date <- as.Date(paste0(max(dat$Year), "-", sprintf("%02d", max(dat$Month)), "-01"))
future_months <- seq(from = last_obs_date %m+% months(1), by = "month", length.out = 6)

# 15.3 Create future data frame
future_df <- expand.grid(Sec_ID = unique(dat$Sec_ID), Date = future_months) %>%
  mutate(
    Year  = year(Date),
    Month = month(Date)
  ) %>%
  left_join(climate_means, by = c("Sec_ID", "Month")) %>%
  mutate(
    ADM3_EN = Rwa_data$ADM3_EN[match(Sec_ID, Rwa_data$Sec_ID)],
    ADM2_EN = Rwa_data$ADM2_EN[match(Sec_ID, Rwa_data$Sec_ID)],
    Diarrhoea_cases = NA,
    ID              = Sec_ID,
    ID.time         = max(dat$ID.time) + row_number(),
    ID.space.time   = max(dat$ID.space.time) + row_number(),
    offset          = log(U_5_Population / 1000)
  )

# 15.4 Combine past + future
dat_extended <- bind_rows(dat, future_df)

# 15.5 Forecast using fitted model
model_forecast <- inla(
  formula         = formula_bym2_climate,
  family          = "poisson",
  data            = dat_extended,
  offset          = dat_extended$offset,
  control.compute = list(dic = FALSE, waic = FALSE),
  control.predictor = list(compute = TRUE)
)

# 15.6 Extract forecast results
is_future <- is.na(dat_extended$Diarrhoea_cases)
pred_vals <- model_forecast$summary.fitted.values[is_future, c("mean", "0.025quant", "0.975quant")]

future_results <- future_df %>%
  bind_cols(pred_vals) %>%
  rename(
    Predicted_Mean  = mean,
    Lower_95_CI     = `0.025quant`,
    Upper_95_CI     = `0.975quant`
  )

# 15.7 Faceted maps of forecast (All Rwanda)
rwanda_grid <- Rwa_data %>%
  left_join(future_results, by = "Sec_ID") %>%
  mutate(MonthYear = format(Date, "%b %Y"))

ggplot(rwanda_grid) +
  geom_sf(aes(fill = Predicted_Mean), color = NA) +
  facet_wrap(~ MonthYear, ncol = 3) +
  scale_fill_viridis_c(option = "plasma", name = "Predicted Mean") +
  labs(title = "Forecasted Diarrhoea Cases Across Rwanda", subtitle = "Next 6 Months") +
  theme_void() +
  theme(
    strip.text    = element_text(size = 10, face = "bold"),
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    legend.title  = element_text(size = 11),
    legend.text   = element_text(size = 10)
  )

# 1. Aggregate total cases per month across all sectors
country_level_df <- dat %>%
  st_drop_geometry() %>%
  mutate(Predicted = spatial_model_clima$summary.fitted.values$mean) %>%
  mutate(Date = as.Date(paste0(Year, "-", sprintf("%02d", Month), "-01"))) %>%
  group_by(Date) %>%
  summarise(
    Observed = sum(Diarrhoea_cases, na.rm = TRUE),
    Predicted = sum(Predicted, na.rm = TRUE),
    .groups = "drop"
  )

# 2. Reshape for ggplot
plot_total_df <- country_level_df %>%
  pivot_longer(cols = c(Observed, Predicted),
               names_to = "Type", values_to = "Cases")

# 3. Plot
ggplot(plot_total_df, aes(x = Date, y = Cases, color = Type)) +
  geom_line(size = 1) +
  geom_point(size = 2.5) +
  geom_text(
    data = filter(plot_total_df, Type == "Observed"),
    aes(label = round(Cases, 0)),
    vjust = -0.7, size = 3, color = "black", show.legend = FALSE
  ) +
  geom_text(
    data = filter(plot_total_df, Type == "Predicted"),
    aes(label = round(Cases, 0)),
    vjust = 1.2, size = 3, color = "blue", show.legend = FALSE
  ) +
  scale_color_manual(values = c("Observed" = "red", "Predicted" = "blue")) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b %Y") +
  labs(
    title = "National Diarrhea Cases: Observed vs Predicted",
    subtitle = "Monthly Total (All Sectors)",
    x = "Month", y = "Number of Cases", color = ""
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.text.x   = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )


####################################################
# 1. Add predicted mean + 95% CI to dataset
dat_ci <- dat %>%
  st_drop_geometry() %>%
  mutate(
    Predicted_Mean = spatial_model_clima$summary.fitted.values$mean,
    Predicted_Low  = spatial_model_clima$summary.fitted.values$`0.025quant`,
    Predicted_High = spatial_model_clima$summary.fitted.values$`0.975quant`,
    Date           = as.Date(paste0(Year, "-", sprintf("%02d", Month), "-01"))
  )

# 2. Aggregate to country-level totals per month
country_level_ci <- dat_ci %>%
  group_by(Date) %>%
  summarise(
    Observed       = sum(Diarrhoea_cases, na.rm = TRUE),
    Predicted      = sum(Predicted_Mean, na.rm = TRUE),
    Predicted_Low  = sum(Predicted_Low, na.rm = TRUE),
    Predicted_High = sum(Predicted_High, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(year(Date) >= 2024 & year(Date) <= 2025)  # Restrict to 2024–2025

# 3. Reshape for plotting
plot_total_df <- country_level_ci %>%
  pivot_longer(cols = c(Observed, Predicted),
               names_to = "Type", values_to = "Cases")

# 4. Plot with confidence ribbon
ggplot() +
  # Confidence interval for predicted
  geom_ribbon(
    data = country_level_ci,
    aes(x = Date, ymin = Predicted_Low, ymax = Predicted_High),
    fill = "blue", alpha = 0.2
  ) +
  # Lines for predicted and observed
  geom_line(data = plot_total_df, aes(x = Date, y = Cases, color = Type), size = 1) +
  geom_point(data = plot_total_df, aes(x = Date, y = Cases, color = Type), size = 2.5) +
  # Labels
  geom_text(
    data = filter(plot_total_df, Type == "Observed"),
    aes(x = Date, y = Cases, label = round(Cases, 0)),
    vjust = -0.7, size = 3, color = "black", show.legend = FALSE
  ) +
  geom_text(
    data = filter(plot_total_df, Type == "Predicted"),
    aes(x = Date, y = Cases, label = round(Cases, 0)),
    vjust = 1.5, size = 3, color = "blue", show.legend = FALSE
  ) +
  scale_color_manual(values = c("Observed" = "red", "Predicted" = "blue")) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b %Y") +
  labs(
    title = "National Diarrhea Cases in Rwanda (2024–2025)",
    subtitle = "Observed vs Predicted with 95% Confidence Intervals",
    x = "Month", y = "Number of Cases", color = ""
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.text.x   = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )
##### to solve the iss of uge cI



# --- 1.1 Compute annual prevalence per sector ---
annual_prev <- dat %>%
  st_drop_geometry() %>%
  group_by(Sec_ID, Year) %>%
  summarise(
    Cases_U5 = sum(Diarrhoea_cases, na.rm = TRUE),
    Pop_U5   = sum(U_5_Population,   na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    Prev_per_1k = if_else(Pop_U5 > 0, 1000 * Cases_U5 / Pop_U5, NA_real_)
  )

# --- 1.2 Join to geometry; keep a consistent color scale across all years ---
annual_map_df <- Rwa_data %>%
  left_join(annual_prev, by = "Sec_ID")

# Robust limits (winsorize at 1st–99th percentiles to avoid extreme outliers)
lims <- quantile(annual_map_df$Prev_per_1k, probs = c(0.01, 0.99), na.rm = TRUE)
vmin <- as.numeric(lims[1]); vmax <- as.numeric(lims[2])

p_annual <- ggplot(annual_map_df) +
  geom_sf(aes(fill = Prev_per_1k), color = NA) +
  facet_wrap(~ Year, ncol = 4) +
  scale_fill_viridis(
    option = "plasma", direction = -1,
    na.value = "grey90",
    limits = c(vmin, vmax),
    name = "Prevalence\n(per 1,000)"
  ) +
  labs(
    title = "Under-5 Diarrhoea Prevalence by Sector (Annual, 2015–2024)",
    subtitle = "Prevalence = cases per 1,000 under-5 population",
    caption = "Source: HMIS (diarrhoea cases), sector U5 population; author’s calculations"
  ) +
  theme_void(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11),
    legend.position = "bottom"
  )

print(p_annual)


###########################Monthly 
# Choose a year to visualize monthly spatio-temporal changes
year_to_plot <- 2024

monthly_prev <- dat %>%
  st_drop_geometry() %>%
  filter(Year == year_to_plot) %>%
  group_by(Sec_ID, Year, Month) %>%
  summarise(
    Cases_U5 = sum(Diarrhoea_cases, na.rm = TRUE),
    Pop_U5   = sum(U_5_Population,   na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    Prev_per_1k = if_else(Pop_U5 > 0, 1000 * Cases_U5 / Pop_U5, NA_real_),
    MonthLab = factor(month.abb[Month], levels = month.abb)  # Jan ... Dec in order
  )

monthly_map_df <- Rwa_data %>%
  left_join(monthly_prev, by = "Sec_ID")

# Keep consistent color scale across months of the selected year
lims_m <- quantile(monthly_map_df$Prev_per_1k, probs = c(0.01, 0.99), na.rm = TRUE)
vmin_m <- as.numeric(lims_m[1]); vmax_m <- as.numeric(lims_m[2])

p_monthly <- ggplot(monthly_map_df) +
  geom_sf(aes(fill = Prev_per_1k), color = NA) +
  facet_wrap(~ MonthLab, ncol = 4) +
  scale_fill_viridis(
    option = "plasma", direction = -1,
    na.value = "grey90",
    limits = c(vmin_m, vmax_m),
    name = "Prevalence\n(per 1,000)"
  ) +
  labs(
    title = paste0("Under-5 Diarrhoea Prevalence by Sector (Monthly, ", year_to_plot, ")"),
    subtitle = "Prevalence = cases per 1,000 under-5 population",
    caption = "Source: HMIS (diarrhoea cases), sector U5 population; author’s calculations"
  ) +
  theme_void(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11),
    legend.position = "bottom"
  )

print(p_monthly)
ggsave(paste0("rwanda_prev_monthly_", year_to_plot, ".png"), p_monthly, width = 13, height = 9, dpi = 300)



library(dplyr)
library(purrr)
library(ggplot2)
library(sf)
library(viridis)

# --- 0) Basic sizes/mappings ---
n_sectors <- length(spatial_model_clima$marginals.random$ID)
# Confirm sectors align
stopifnot(n_sectors == n_distinct(dat$Sec_ID))

# Build a (Year, Month, time_index) mapping from your data order
time_map <- dat %>%
  st_drop_geometry() %>%
  arrange(Year, Month) %>%
  distinct(Year, Month, ID.time) %>%
  arrange(Year, Month)

# --- 1) Extract posterior MEANS of random effects on the LOG scale ---
# Spatial (by sector)
sp_log_mean <- sapply(
  spatial_model_clima$marginals.random$ID[1:n_sectors],
  function(m) inla.emarginal(function(x) x, m)  # mean of x, not exp(x)
)

# Temporal RW1 (by time index)
n_time <- length(spatial_model_clima$marginals.random$ID.time)
tm_log_mean <- sapply(
  spatial_model_clima$marginals.random$ID.time[1:n_time],
  function(m) inla.emarginal(function(x) x, m)
)

# --- 2) Collapse temporal effect to a YEAR-level mean (log scale) ---
year_time_eff <- time_map %>%
  mutate(t_log = tm_log_mean[ID.time]) %>%
  group_by(Year) %>%
  summarise(year_log_eff = mean(t_log, na.rm = TRUE), .groups = "drop")

# --- 3) Create per-year, per-sector RR = exp(spatial + year) ---
rr_year_sector <- expand.grid(
  Sec_ID = sort(unique(dat$Sec_ID)),
  Year   = sort(unique(dat$Year))
) %>%
  as_tibble() %>%
  left_join(year_time_eff, by = "Year") %>%
  mutate(
    sp_log = sp_log_mean[Sec_ID],
    log_rr = sp_log + year_log_eff,
    RR     = exp(log_rr)
  )

# --- 4) Categorise RR and join to geometry ---
rr_year_sector <- rr_year_sector %>%
  mutate(
    RR_cat = cut(RR, breaks = c(0, 1, 3, 18), include.lowest = TRUE)
  )

map_df <- Rwa_data %>%
  left_join(rr_year_sector1, by = "Sec_ID")

# --- 5) Plot: facets by Year (2015–2024) with a shared legend ---
p_rr_years <- ggplot(map_df) +
  geom_sf(aes(fill = RR_cat), color = NA) +
  facet_wrap(~ Year, ncol = 5) +
  scale_fill_brewer(palette = "PuOr", na.value = "grey90", drop = FALSE,
                    name = "Posterior RR") +
  labs(
    title = "Rwanda: Posterior Rate Ratio by Sector (Spatial + Year Mean Temporal Effect)",
    #subtitle = "BYM climate model; RR relative to national-average log scale via spatial + yearly mean RW1 effect",
    caption = "Note: Spatial effect is time-invariant; year specificity arises from the RW1 year-mean."
  ) +
  theme_void(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "bottom"
  )

print(p_rr_years)
 ggsave("rwanda_spatial_posterior_rr_by_year_2015_2024.png", p_rr_years, width = 14, height = 9, dpi = 300)


rr_year_sector1 <- rr_year_sector %>%
   mutate(
     RR_cat = cut(
       RR,
       breaks = c(0, 1, 3, 18),
       include.lowest = TRUE,
       labels = c("Low (≤1)", "Moderate (1–3)", "High (>3)")
     ),
     RR_col = case_when(
       RR_cat == "Low (≤1)"        ~ "#2C7FB8",  # Blue
       RR_cat == "Moderate (1–3)"  ~ "#FDAE61",  # Orange
       RR_cat == "High (>3)"       ~ "#D73027"   # Red
     )
   )
 
 
 
 
 
 
 
 
 library(dplyr)
 library(purrr)
 library(tibble)
 library(ggplot2)
 library(sf)
 library(viridis)
 library(stats)
 
 # --- Helpers to get posterior mean and variance from an INLA marginal ---
 inla_mean  <- function(m) inla.emarginal(function(x) x,   m)
 inla_mean2 <- function(m) inla.emarginal(function(x) x^2, m)
 inla_var   <- function(m) inla_mean2(m) - inla_mean(m)^2
 
 # --- Sizes and alignment checks ---
 n_sectors <- length(spatial_model_clima$marginals.random$ID)
 stopifnot(n_sectors == dplyr::n_distinct(dat$Sec_ID))
 
 # Map (Year, Month) -> ID.time
 time_map <- dat %>%
   st_drop_geometry() %>%
   arrange(Year, Month) %>%
   distinct(Year, Month, ID.time) %>%
   arrange(Year, Month)
 
 # --- 1) Spatial random effect: posterior mean & var (log scale), by sector ---
 sp_means <- sapply(spatial_model_clima$marginals.random$ID[1:n_sectors],  inla_mean)
 sp_vars  <- sapply(spatial_model_clima$marginals.random$ID[1:n_sectors],  inla_var)
 
 # --- 2) Temporal RW1 effect: posterior mean & var (log), by ID.time ---
 n_time <- length(spatial_model_clima$marginals.random$ID.time)
 tm_mean_vec <- sapply(spatial_model_clima$marginals.random$ID.time[1:n_time], inla_mean)
 tm_var_vec  <- sapply(spatial_model_clima$marginals.random$ID.time[1:n_time], inla_var)
 
 # --- 3) Collapse temporal effects to YEAR means (mean of means; variance = mean of variances) ---
 year_time_stats <- time_map %>%
   mutate(t_mean = tm_mean_vec[ID.time],
          t_var  = tm_var_vec[ID.time]) %>%
   group_by(Year) %>%
   summarise(
     year_log_mean = mean(t_mean, na.rm = TRUE),
     year_log_var  = mean(t_var,  na.rm = TRUE),   # NOTE: ignores RW1 covariances
     .groups = "drop"
   )
 
 # --- 4) Combine spatial + yearly temporal to get per-year, per-sector PP ---
 pp_year_sector <- expand.grid(
   Sec_ID = sort(unique(dat$Sec_ID)),
   Year   = sort(unique(dat$Year))
 ) %>%
   as_tibble() %>%
   left_join(year_time_stats, by = "Year") %>%
   mutate(
     sp_mean = sp_means[Sec_ID],
     sp_var  = sp_vars[Sec_ID],
     mu_log  = sp_mean + year_log_mean,                 # mean of sum
     var_log = pmax(sp_var + year_log_var, 1e-12),      # variance of sum (approx.)
     sd_log  = sqrt(var_log),
     PP      = 1 - pnorm(0, mean = mu_log, sd = sd_log) # P(log-risk > 0)
   ) %>%
   mutate(
     PP_cat = cut(PP, breaks = c(0, 0.5, 0.95, 1), include.lowest = TRUE,
                  labels = c("≤0.5", "0.5–0.95", ">0.95"))
   )
 
 # --- 5) Join to geometry and facet maps by Year ---
 map_pp_years <- Rwa_data %>%
   left_join(pp_year_sector, by = "Sec_ID")
 
 p_pp_years <- ggplot(map_pp_years) +
   geom_sf(aes(fill = PP_cat), color = NA) +
   facet_wrap(~ Year, ncol = 5) +
   scale_fill_viridis_d(option = "plasma", direction = -1, na.value = "grey90",
                        name = "Posterior P(RR>1)") +
   labs(
     title = "Posterior Probability that RR > 1 by Sector (2015–2024)",
     #subtitle = "Computed from spatial effect + yearly mean RW1; probabilities on the log scale",
     caption  = "Note: Yearly variance uses mean of monthly variances and ignores temporal autocorrelation."
   ) +
   theme_void(base_size = 11) +
   theme(
     strip.text = element_text(face = "bold"),
     plot.title = element_text(face = "bold", size = 14),
     legend.position = "bottom"
   )
 
 print(p_pp_years)
  ggsave("rwanda_posterior_probability_by_year_2015_2024.png", p_pp_years, width = 14, height = 9, dpi = 300)
 

  # --- RR over time (country level) from temporal RW1 effect -----------------
  library(dplyr)
  library(ggplot2)
  library(sf)
  library(lubridate)
  
  # Helper functions for INLA marginals
  inla_mean  <- function(m) inla.emarginal(function(x) x,   m)   # E[log-RR_t]
  inla_mean2 <- function(m) inla.emarginal(function(x) x^2, m)
  inla_var   <- function(m) inla_mean2(m) - inla_mean(m)^2       # Var[log-RR_t]
  
  # 1) Get mapping from ID.time to (Year, Month) in your dataset
  time_map <- dat %>%
    st_drop_geometry() %>%
    arrange(Year, Month) %>%
    distinct(Year, Month, ID.time) %>%
    arrange(Year, Month) %>%
    mutate(Date = as.Date(sprintf("%04d-%02d-01", Year, Month)))
  
  # 2) Extract posterior for temporal RW1 (log scale), then convert to RR
  n_time <- length(spatial_model_clima$marginals.random$ID.time)
  
  temp_log_mean <- sapply(spatial_model_clima$marginals.random$ID.time[1:n_time], inla_mean)
  temp_log_var  <- sapply(spatial_model_clima$marginals.random$ID.time[1:n_time], inla_var)
  temp_log_sd   <- sqrt(pmax(temp_log_var, 1e-12))
  
  # Monthly RR_t = exp(log-effect); 95% CI via normal approx on log-scale
  monthly_rr <- time_map %>%
    mutate(
      logRR_mean = temp_log_mean[ID.time],
      logRR_sd   = temp_log_sd[ID.time],
      RR         = exp(logRR_mean),
      RR_low95   = exp(logRR_mean - 1.96 * logRR_sd),
      RR_high95  = exp(logRR_mean + 1.96 * logRR_sd)
    )
  
  # 3) Aggregate to YEARLY national RR (geometric mean via mean of log effects)
  yearly_rr <- monthly_rr %>%
    group_by(Year) %>%
    summarise(
      mean_logRR = mean(logRR_mean, na.rm = TRUE),
      mean_var   = mean(logRR_sd^2,  na.rm = TRUE),  # approx; ignores RW1 covariances
      sd_logRR   = sqrt(pmax(mean_var, 1e-12)),
      RR         = exp(mean_logRR),
      RR_low95   = exp(mean_logRR - 1.96 * sd_logRR),
      RR_high95  = exp(mean_logRR + 1.96 * sd_logRR),
      .groups = "drop"
    )
  
  # 4) Plots ---------------------------------------------------------------
  
  # (a) Monthly RR time series with 95% CI (2015–2024)
  p_monthly <- ggplot(monthly_rr, aes(x = Date, y = RR)) +
    geom_ribbon(aes(ymin = RR_low95, ymax = RR_high95), alpha = 0.2) +
    geom_line(linewidth = 0.9) +
    scale_x_date(date_breaks = "6 months", date_labels = "%b %Y", expand = c(0.01, 0.01)) +
    labs(
      title = "Country-level Posterior Rate Ratio (Monthly)",
      subtitle = "Derived from temporal RW1 effect of the INLA model",
      x = NULL, y = "Rate Ratio (RR)"
    ) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # (b) Yearly RR (points + CI) 2015–2024
  p_yearly <- ggplot(yearly_rr, aes(x = factor(Year), y = RR)) +
    geom_pointrange(aes(ymin = RR_low95, ymax = RR_high95)) +
    geom_line(aes(group = 1)) +
    labs(
      title = "Country-level Posterior Rate Ratio (Yearly mean)",
      subtitle = "Geometric mean of monthly RW1 effects; 95% CI via log-normal approximation",
      x = "Year", y = "Rate Ratio (RR)"
    ) +
    theme_bw(base_size = 12)
  
  print(p_monthly)
  print(p_yearly)
  
  # Optionally save:
  ggsave("RR_country_monthly_2015_2024.png", p_monthly, width = 11, height = 6, dpi = 300)
  ggsave("RR_country_yearly_2015_2024.png",  p_yearly,  width = 9,  height = 5, dpi = 300)
  # ============================================================
  # Country-level Monthly RR by Month-of-Year (2015–2024)
  # ============================================================
  
  library(dplyr)
  library(ggplot2)
  library(lubridate)
  library(scales)
  
  # --- Assuming you already have `monthly_rr` from previous step ---
  # It should contain columns: Year, Month, Date, RR, RR_low95, RR_high95
  
  # Add Month label and ordering
  monthly_rr <- monthly_rr %>%
    mutate(
      MonthLab = factor(month.abb[Month], levels = month.abb),
      Year = as.factor(Year)
    )
  
  # --- Plot: Seasonal RR pattern (Jan–Dec) for each year ---
  p_season <- ggplot(monthly_rr, aes(x = MonthLab, y = RR, color = Year, group = Year)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    geom_ribbon(
      aes(ymin = RR_low95, ymax = RR_high95, fill = Year),
      color = NA, alpha = 0.15
    ) +
    scale_color_viridis_d(option = "plasma", end = 0.9) +
    scale_fill_viridis_d(option = "plasma", end = 0.9) +
    scale_y_continuous("Posterior Rate Ratio (RR)", labels = label_number(accuracy = 0.01)) +
    labs(
      title = "Seasonal Trend of Country-Level Under-5 Diarrhoea Risk (2015–2024)",
      subtitle = "Posterior rate ratio (RR) by month of year",
      #, colored by year,
      x = "Month of Year",
      y = "Rate Ratio (RR)",
      color = "Year",
      fill  = "Year",
      caption = "Derived from temporal RW1 effect of Bayesian INLA model"
    ) +
    theme_bw(base_size = 13) +
    theme(
      legend.position = "right",
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  print(p_season)
  
  # Optional: save as high-resolution PNG
   ggsave("RR_country_monthly_by_year.png", p_season, width = 11, height = 6, dpi = 300)
  
   
   # ============================================================
   # Interactive Monthly RR by Year (2015–2024)
   # ============================================================
   
   library(dplyr)
   library(lubridate)
   library(plotly)
   
   # Ensure month names and proper ordering
   monthly_rr <- monthly_rr %>%
     mutate(
       MonthLab = factor(month.abb[Month], levels = month.abb),
       Year = as.factor(Year)
     )
   
   # Create interactive plot with Plotly
   p_interactive <- plot_ly(
     data = monthly_rr,
     x = ~MonthLab,
     y = ~RR,
     color = ~Year,
     type = 'scatter',
     mode = 'lines+markers',
     line = list(width = 2),
     marker = list(size = 6),
     hovertemplate = paste(
       "<b>Year:</b> %{text}<br>",
       "<b>Month:</b> %{x}<br>",
       "<b>RR:</b> %{y:.2f}<extra></extra>"
     ),
     text = ~Year
   ) %>%
     layout(
       title = list(
         text = "Interactive Seasonal Trend of Under-5 Diarrhoea Risk in Rwanda (2015–2024)",
         x = 0.05,
         font = list(size = 18)
       ),
       xaxis = list(
         title = "Month of Year",
         tickmode = "array",
         tickvals = month.abb,
         tickangle = -45
       ),
       yaxis = list(
         title = "Posterior Rate Ratio (RR)",
         rangemode = "tozero"
       ),
       legend = list(
         title = list(text = "<b>Year</b>"),
         orientation = "v"
       )
     )
   
   # Display the interactive chart
   p_interactive
   
   ggsave("p_interactive.png", p_season, width = 11, height = 6, dpi = 300)
   
   