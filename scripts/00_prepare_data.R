# 00_prepare_data.R
#
# Purpose: Clean and prepare data for analysis.
#
# Input:
#   data_interim/Station_level_final_with_zeros.rds
#   data_interim/garnruse_merged.rds
# Output:
#   data_analysis/station_analysis.rds
#   data_interim/individual_analysis.rds

# Packages ----

library(dplyr)


# Load data
#Station level
Station_level_final_with_zeros <- readRDS(
  "data_interim/Station_level_final_with_zeros.rds"
)

#Individual level
garnruse_merged <- readRDS(
  "data_interim/garnruse_merged.rds"
)



# Individual level 
# Exclude pelagic and crustaceans

crustaceans <- c(
  "Cancer pagurus",
  "Paguridae",
  "Majidae",
  "Homarus gammarus",
  "Cancridae",
  "Portunidae",
  "Carcinus maenas",
  "Lithodes maja"
)
pelagic_species <- c(
  "Clupea harengus",
  "Scomber scombrus"
)

individual_analysis <- garnruse_merged |>
  sf::st_drop_geometry() |>
  filter(
    !taxon %in% crustaceans,
    !(Gear == "BRUV" & taxon %in% pelagic_species)
  ) |>
  mutate(
    Gear = recode(
      Gear,
      "Garn" = "Trammel net",
      "Ruse" = "Fyke net"
    )
  )

#Save individual level analysis ready data
saveRDS(
  individual_analysis,
  "data_interim/individual_analysis.rds"
)



#Station level
# Exclude pelagic species from BRUV

pelagic_columns <- c(
  "C.harengus_biomass_kg",
  "C.harengus_abundance",
  "S.scombrus_biomass_kg",
  "S.scombrus_abundance"
)

station_analysis <- Station_level_final_with_zeros |>
  rename(
    Year = year
  ) |>
  mutate(
    Gear = recode(
      Gear,
      "Ruse" = "Fyke net",
      "Garn" = "Trammel net"
    ),
    across(
      all_of(pelagic_columns),
      ~ if_else(Gear == "BRUV", 0, .x)
    )
  )

# Recalculate station level metrics

species_cols <- grep(
  "_abundance$",
  names(station_analysis),
  value = TRUE
)

biomass_cols <- grep(
  "_biomass_kg$",
  names(station_analysis),
  value = TRUE
)

species_data <- station_analysis[, species_cols, drop = FALSE]
biomass_data <- station_analysis[, biomass_cols, drop = FALSE]

station_analysis <- station_analysis |>
  mutate(
    TotalAbund = rowSums(species_data, na.rm = TRUE),
    Total_Biomass_kg = rowSums(biomass_data, na.rm = TRUE),
    richness = vegan::specnumber(species_data),
    Shannon = vegan::diversity(species_data, index = "shannon"),
    Evenness = if_else(
      richness > 1,
      Shannon / log(richness),
      NA_real_
    )
  )


# Save station level analysis ready data

saveRDS(
  station_analysis,
  "data_interim/station_analysis.rds"
)

