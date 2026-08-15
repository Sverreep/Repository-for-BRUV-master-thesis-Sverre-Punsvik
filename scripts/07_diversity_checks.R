# 07_univariate_checks.R
#
# Purpose: Check diversity models diagnostics and assumptions
#
# Inputs:
#   outputs/univariate_analyses/model_shannon.rds
#   outputs/univariate_analyses/model_richness.rds
#   outputs/univariate_analyses/model_evenness.rds
#   outputs/univariate_analyses/diversity_model_data.rds
#
# Outputs:
#   Diagnostic and sensitivity results.

library(dplyr)
library(lme4)
library(lmerTest)
library(car)
library(DHARMa)
library(glmmTMB)


# Load models and data

model_shannon <- readRDS(
  "outputs/univariate_analyses/model_shannon.rds"
)

model_richness <- readRDS(
  "outputs/univariate_analyses/model_richness.rds"
)

model_evenness <- readRDS(
  "outputs/univariate_analyses/model_evenness.rds"
)

diversity_data <- readRDS(
  "outputs/univariate_analyses/diversity_model_data.rds"
)

dir.create(
  "outputs/univariate_checks",
  recursive = TRUE,
  showWarnings = FALSE
)


# Collinearity

diversity_vif <- vif(
  lm(
    Shannon ~ lat + depth + relief,
    data = diversity_data
  )
)

diversity_vif


#Save vif
write.csv(
  data.frame(
    Predictor = names(diversity_vif),
    VIF = as.numeric(diversity_vif)
  ),
  "outputs/univariate_checks/diversity_vif.csv",
  row.names = FALSE
)



# Shannon diagnostics

par(mfrow = c(2, 2))
plot(model_shannon)
par(mfrow = c(1, 1))

sim_shannon <- simulateResiduals(
  model_shannon
)

plot(sim_shannon)


# Richness diagnostics

par(mfrow = c(2, 2))
plot(model_richness)
par(mfrow = c(1, 1))

sim_richness <- simulateResiduals(
  model_richness
)

plot(sim_richness)



# Evenness diagnostics, extra diagnostics performed based on initial results
# before logit transformation

par(mfrow = c(2, 2))
plot(model_evenness)
par(mfrow = c(1, 1))

qqnorm(
  resid(model_evenness)
)

qqline(
  resid(model_evenness)
)

sim_evenness <- simulateResiduals(
  model_evenness,
  n = 1000
)

plot(sim_evenness)

testUniformity(sim_evenness)
testDispersion(sim_evenness)
testOutliers(sim_evenness)



# Shannon habitat interaction sensitivity 

diversity_known <- diversity_data |>
  filter(
    substrate_station != "No substrate"
  ) |>
  droplevels()

model_shannon_interaction <- lmer(
  Shannon ~
    substrate_station * vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_known
)

summary(model_shannon_interaction)

#Compare models
model_shannon_add_ml <- lmer(
  Shannon ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_known,
  REML = FALSE
)

model_shannon_int_ml <- lmer(
  Shannon ~
    substrate_station * vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_known,
  REML = FALSE
)

shannon_interaction_test <- anova(
  model_shannon_add_ml,
  model_shannon_int_ml
)

shannon_interaction_test

#Save
write.csv(
  as.data.frame(shannon_interaction_test),
  "outputs/univariate_checks/shannon_interaction_comparison.csv",
  row.names = TRUE
)



# Visibility and obstruction effect

# Total abundance Poisson models

model_abundance_pois0 <- glmer(
  TotalAbund ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_data,
  family = poisson
)

model_abundance_pois1 <- glmer(
  TotalAbund ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    visibility +
    obstruction +
    (1 | Site),
  data = diversity_data,
  family = poisson
)

abundance_pois_comparison <- anova(
  model_abundance_pois0,
  model_abundance_pois1,
  test = "Chisq"
)

abundance_pois_comparison


# Check Poisson overdispersion

sim_abundance <- simulateResiduals(
  model_abundance_pois1
)

plot(sim_abundance)

abundance_dispersion <- testDispersion(
  sim_abundance
)

abundance_dispersion

# Total abundance poisson showed overdispersion
# Total abundance negative-binomial models

model_abundance_nb0 <- glmmTMB(
  TotalAbund ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_data,
  family = nbinom2
)

model_abundance_nb1 <- glmmTMB(
  TotalAbund ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    visibility +
    obstruction +
    (1 | Site),
  data = diversity_data,
  family = nbinom2
)

abundance_nb_comparison <- anova(
  model_abundance_nb0,
  model_abundance_nb1
)

abundance_nb_comparison

#save
write.csv(
  as.data.frame(abundance_nb_comparison),
  "outputs/univariate_checks/abundance_detection_comparison.csv",
  row.names = TRUE
)


# Shannon detection sensitivity

model_shannon_detect0 <- lmer(
  Shannon ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_data
)

model_shannon_detect1 <- lmer(
  Shannon ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    visibility +
    obstruction +
    (1 | Site),
  data = diversity_data
)

shannon_detection_comparison <- anova(
  model_shannon_detect0,
  model_shannon_detect1
)

shannon_detection_comparison

#Save
write.csv(
  as.data.frame(shannon_detection_comparison),
  "outputs/univariate_checks/shannon_detection_comparison.csv",
  row.names = TRUE
)


# Richness detection effect

model_richness_detect0 <- lmer(
  richness ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    (1 | Site),
  data = diversity_data
)

model_richness_detect1 <- lmer(
  richness ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    visibility +
    obstruction +
    (1 | Site),
  data = diversity_data
)

richness_detection_comparison <- anova(
  model_richness_detect0,
  model_richness_detect1
)

richness_detection_comparison

#Save
write.csv(
  as.data.frame(richness_detection_comparison),
  "outputs/univariate_checks/richness_detection_comparison.csv",
  row.names = TRUE
)


