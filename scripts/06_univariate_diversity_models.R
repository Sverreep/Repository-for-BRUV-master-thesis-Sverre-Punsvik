# 06_univariate_diversity_models.R
#
# Purpose: Model  BRUV habitat characteristics and  fish diversity metrics.
#
# Input:
#   data_interim/station_analysis.rds
#
# Outputs:
# Shannon, richness, and evenness models.

library(dplyr)
library(lme4)
library(lmerTest)


# Load data

station_analysis <- readRDS(
  "data_interim/station_analysis.rds"
)

dir.create(
  "outputs/univariate_analyses",
  recursive = TRUE,
  showWarnings = FALSE
)



# BRUV model data

diversity_data <- station_analysis |>
  sf::st_drop_geometry() |>
  filter(Gear == "BRUV") |>
  mutate(
    vegetation_station = relevel(
      factor(vegetation_station),
      ref = "No vegetation"
    ),
    substrate_station = relevel(
      factor(substrate_station),
      ref = "Sand/gravel"
    ),
    Site = factor(Site)
  ) |>
  droplevels()

#Save for later use (07)
saveRDS(
  diversity_data,
  "outputs/univariate_analyses/diversity_model_data.rds"
)

# Shannon diversity

model_shannon <- lmer(
  Shannon ~
    lat +
    substrate_station +
    vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_data
)

summary(model_shannon)

#Save shannon model
saveRDS(
  model_shannon,
  "outputs/univariate_analyses/model_shannon.rds"
)



# Species richness

model_richness <- lmer(
  richness ~
    lat +
    substrate_station +
    vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_data
)

summary(model_richness)


#Save richness model
saveRDS(
  model_richness,
  "outputs/univariate_analyses/model_richness.rds"
)


# Evenness, logit transformed and adjusted to avoid 0 and 1 values

eps <- 0.001

diversity_data <- diversity_data |>
  mutate(
    Evenness_adj = pmin(
      pmax(Evenness, eps),
      1 - eps
    ),
    Evenness_logit = qlogis(Evenness_adj)
  )


model_evenness <- lmer(
  Evenness_logit ~
    lat +
    substrate_station +
    vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_data
)

summary(model_evenness)

#Save evenness model
saveRDS(
  model_evenness,
  "outputs/univariate_analyses/model_evenness.rds"
)





