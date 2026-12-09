# load packages
library(tidyverse)
library(readxl)
library(openxlsx)

# import data
G80 <- read.csv(
  "~/Library/CloudStorage/Box-Box/NRES 746 Final Project/AIM_ProcessedData/80g_processed.csv"
) |>
  mutate(DateVisited = as.Date(DateVisited))
R13 <- read.csv(
  "~/Library/CloudStorage/Box-Box/NRES 746 Final Project/AIM_ProcessedData/13r_processed.csv"
) |>
  mutate(DateVisited = as.Date(DateVisited))
salinity <- read_excel("~/Library/CloudStorage/Box-Box/NRES 746 Final Project/salinxl.xls") |>
  select(PlotID, SALIN)
fires <- read_excel("~/Library/CloudStorage/Box-Box/NRES 746 Final Project/firexl.xls") |>
  select(PlotID, fire_name, fire_year)
climate <- read.csv(
  "~/Library/CloudStorage/Box-Box/NRES 746 Final Project/ClimateNA/Climate_2000-2025_Seasonal.csv"
) |>
  mutate(ID2 = trimws(ID2))

#salinity
G80_salin <- G80 |>
  mutate(PlotID = trimws(PlotID)) |>
  select(PlotID, DateVisited) |>
  left_join(salinity |> mutate(PlotID = trimws(PlotID)), by = "PlotID") |>
  mutate(region = "80G")

R13_salin <- R13 |>
  select(PlotID, DateVisited) |>
  left_join(salinity) |>
  mutate(region = "13R")

#fire
only_fire <- fires |>
  filter(!is.na(fire_year))

salin_fire <- R13_salin |>
  bind_rows(G80_salin) |>
  mutate(row_id = row_number(), VisitYear = year(DateVisited)) |>
  left_join(only_fire, by = "PlotID") |>
  mutate(eligible_fire = !is.na(fire_year) &
           fire_year < VisitYear) |>
  group_by(row_id) |>
  arrange(desc(eligible_fire), desc(fire_year)) |>
  slice_head(n = 1) |>
  ungroup() |>
  mutate(
    fire_year = if_else(eligible_fire, fire_year, NA_integer_),
    fire_name = if_else(eligible_fire, fire_name, NA_character_),
    yrs_since_fire = VisitYear - fire_year
  ) |>
  select(-row_id, -eligible_fire)

# winter climate
salin_fire <- salin_fire |>
  mutate(
    plot_row = row_number(),
    sample_month = month(DateVisited),
    winter_year = VisitYear,
    climate_end = if_else(sample_month >= 3, VisitYear - 1, VisitYear - 2),
    climate_start = climate_end - 9
  )

winter_clim <- clim_annual |>
  select(ID2, Year, PPT_wt, DD_0_wt)

salin_fire <- salin_fire |>
  left_join(winter_clim, by = c("PlotID" = "ID2", "winter_year" = "Year")) |>
  rename(winter_ppt = PPT_wt, winter_dd0 = DD_0_wt)


# 10 year climate
clim_annual <- climate |>
  mutate(cmd_annual = CMD_wt + CMD_sp + CMD_sm + CMD_at,
         tmean_annual = rowMeans(across(c(
           Tave_wt, Tave_sp, Tave_sm, Tave_at
         ))))

clim_10yr <- salin_fire |>
  select(plot_row, PlotID, climate_start, climate_end) |>
  left_join(
    clim_annual |>
      select(ID2, Year, cmd_annual, tmean_annual),
    by = join_by(PlotID == ID2, climate_start <= Year, climate_end >= Year)
  ) |>
  group_by(plot_row) |>
  summarise(
    mean_cmd_10yr = mean(cmd_annual),
    temp_sd_10yr = sd(tmean_annual),
    .groups = "drop"
  )

all_cov <- salin_fire |>
  left_join(clim_10yr, by = "plot_row") |>
  select(-plot_row,-sample_month,-winter_year,-climate_start,-climate_end) |>
  rename(salinity = SALIN) |>
  select(region, PlotID, DateVisited, salinity, yrs_since_fire, winter_ppt, winter_dd0, mean_cmd_10yr, temp_sd_10yr) |>
  write.xlsx("~/Library/CloudStorage/Box-Box/NRES 746 Final Project/env_predictors.xlsx")

