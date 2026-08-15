# 01_data_overview.R
#
# Purpose:
#   Explore the datasets used in analyses.
#
# Inputs:
#   data_interim/individual.rds
#   data_interim/Station_analysis.rds

# Outputs:
#   Saved under outputs/data_overview/


#Libraries

library(dplyr)
library(tidyr)
library(ggplot2)


# Load data

individual_analysis <- readRDS(
  "data_interim/individual_analysis.rds"
)


Station_analysis <- readRDS(
  "data_interim/Station_analysis.rds"
)


### Individual level dataset overview
View(individual_analysis)
table(individual_analysis$Gear)
summary(individual_analysis$length_cm)






### Station level dataset overview
View(Station_analysis)
table(Station_analysis)
nrow(Station_analysis)

summary(Station_analysis)

Station_analysis |>
  dplyr::count(Gear)


#Number of stations by gear

station_table <- Station_analysis |>
  group_by(Year, Gear) |>
  summarise(
    n_stations = n(),
    n_sites = n_distinct(Site),
    .groups = "drop"
  ) |>
  mutate(
    `Stations (sites)` = paste0(
      n_stations, " (", n_sites, ")"
    )
  ) |>
  select(
    Year,
    Gear,
    `Stations (sites)`
  ) |>
  pivot_wider(
    names_from = Gear,
    values_from = `Stations (sites)`
  )

station_table

#Save
readr::write_csv(
  station_table,
  "outputs/data_overview/stations_sites_by_year_and_gear.csv"
)





###Habitat and BRUV only data
# BRUV habitat composition ----


station_analysis |>
  filter(Gear == "BRUV") |>
  count(vegetation_station, sort = TRUE)

station_analysis |>
  filter(Gear == "BRUV") |>
  count(substrate_station, sort = TRUE)


# Relief distribution

station_analysis |>
  filter(Gear == "BRUV") |>
  count(relief) |>
  arrange(relief)

station_analysis |>
  filter(Gear == "BRUV") |>
  summarise(
    median_relief = median(relief, na.rm = TRUE),
    mean_relief = mean(relief, na.rm = TRUE)
  )


# Depth distribution

station_analysis |>
  filter(Gear == "BRUV") |>
  summarise(
    n = sum(!is.na(depth)),
    min = min(depth, na.rm = TRUE),
    q1 = quantile(depth, 0.25, na.rm = TRUE),
    median = median(depth, na.rm = TRUE),
    mean = mean(depth, na.rm = TRUE),
    q3 = quantile(depth, 0.75, na.rm = TRUE),
    max = max(depth, na.rm = TRUE)
  )

