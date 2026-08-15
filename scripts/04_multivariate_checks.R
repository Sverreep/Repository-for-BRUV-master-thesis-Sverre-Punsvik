# 04_multivariate_checks.R
#
# Purpose: Check main multivariate analyses.
#
# Inputs:
#   outputs/multivariate_analyses/multivariate_analyses_objects.rds
#   outputs/multivariate_analyses/rda_habitat_bruv.rds
#
# Outputs:
#   Diagnostic and sensitivity results.


# Packages

library(vegan)
library(permute)


# Load  objects

multivar <- readRDS(
  "outputs/multivariate_analyses/multivariate_analyses_objects.rds"
)

rda_habitat <- readRDS(
  "outputs/multivariate_analyses/rda_habitat_bruv.rds"
)


# Extract objects

dat_comp <- multivar$dat_comp
comm_sqrt <- multivar$comm_sqrt
comm_prop <- multivar$comm_prop
dist_abs <- multivar$dist_abs
dist_prop <- multivar$dist_prop
rda_data <- multivar$rda_data
rda_comm_hel <- multivar$rda_comm_hel


# Output folder

dir.create(
  "outputs/multivariate_checks",
  recursive = TRUE,
  showWarnings = FALSE
)




# PERMANOVA dispersion checks

# Absolute biomass
bd_abs <- betadisper(
  dist_abs,
  dat_comp$Gear
)

set.seed(42)

dispersion_abs <- permutest(
  bd_abs
)

dispersion_abs


# Proportional biomass
bd_prop <- betadisper(
  dist_prop,
  dat_comp$Gear
)

set.seed(42)

dispersion_prop <- permutest(
  bd_prop
)

dispersion_prop






# Depth sensitivity BRUV + Trammel net

# Subset metadata
depth_rows <- dat_comp$Gear %in% c(
  "BRUV",
  "Trammel net"
)

depth_data_all <- dat_comp[
  depth_rows,
  ,
  drop = FALSE
]

# Keep complete depth
keep_depth <- with(
  depth_data_all,
  complete.cases(
    depth,
    Gear,
    Site
  )
)

depth_data <- depth_data_all[
  keep_depth,
  ,
  drop = FALSE
]


# Absolute biomass

comm_sqrt_depth <- comm_sqrt[
  depth_rows,
  ,
  drop = FALSE
]

comm_sqrt_depth <- comm_sqrt_depth[
  keep_depth,
  ,
  drop = FALSE
]

dist_abs_depth <- vegdist(
  comm_sqrt_depth,
  method = "bray"
)

perm_depth <- how(
  blocks = depth_data$Site
)

set.seed(42)

permanova_abs_depth <- adonis2(
  dist_abs_depth ~ lat + depth + Gear,
  data = depth_data,
  permutations = perm_depth
)

permanova_abs_depth


# Absolute biomass dispersion

bd_abs_depth <- betadisper(
  dist_abs_depth,
  depth_data$Gear
)

set.seed(42)

dispersion_abs_depth <- permutest(
  bd_abs_depth
)

dispersion_abs_depth


# Proportional biomass

comm_prop_depth <- comm_prop[
  depth_rows,
  ,
  drop = FALSE
]

comm_prop_depth <- comm_prop_depth[
  keep_depth,
  ,
  drop = FALSE
]

dist_prop_depth <- vegdist(
  comm_prop_depth,
  method = "bray"
)

set.seed(42)

permanova_prop_depth <- adonis2(
  dist_prop_depth ~ lat + depth + Gear,
  data = depth_data,
  permutations = perm_depth
)

permanova_prop_depth


# Proportional biomass dispersion

bd_prop_depth <- betadisper(
  dist_prop_depth,
  depth_data$Gear
)

set.seed(42)

dispersion_prop_depth <- permutest(
  bd_prop_depth
)

dispersion_prop_depth



# Save depth results

saveRDS(
  permanova_abs_depth,
  "outputs/multivariate_checks/permanova_absolute_depth_check.rds"
)

saveRDS(
  permanova_prop_depth,
  "outputs/multivariate_checks/permanova_proportional_depth_check.rds"
)

write.csv(
  as.data.frame(permanova_abs_depth),
  "outputs/multivariate_checks/permanova_absolute_depth_check.csv",
  row.names = TRUE
)

write.csv(
  as.data.frame(permanova_prop_depth),
  "outputs/multivariate_checks/permanova_proportional_depth_check.csv",
  row.names = TRUE
)



#BRUV and habitat
#RDA
# RDA collinearity

rda_vif <- vif.cca(
  rda_habitat
)

rda_vif


write.csv(
  data.frame(
    Predictor = names(rda_vif),
    VIF = as.numeric(rda_vif)
  ),
  "outputs/multivariate_checks/rda_vif.csv",
  row.names = FALSE
)


# RDA detectability covariates sensitivity

rda_detection <- rda(
  rda_comm_hel ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    Condition(lat + visibility + obstruction),
  data = rda_data
)

perm_rda <- how(
  blocks = rda_data$Site
)


# Compare main and sensitivity models

rda_main_test <- anova(
  rda_habitat,
  permutations = perm_rda
)

rda_detection_test <- anova(
  rda_detection,
  permutations = perm_rda
)

rda_main_r2 <- RsquareAdj(
  rda_habitat
)

rda_detection_r2 <- RsquareAdj(
  rda_detection
)


rda_main_test
rda_detection_test

rda_main_r2
rda_detection_r2



# Save RDA detectability results

saveRDS(
  rda_detection,
  "outputs/multivariate_checks/rda_detection_sensitivity.rds"
)

write.csv(
  as.data.frame(rda_detection_test),
  "outputs/multivariate_checks/rda_detection_sensitivity.csv",
  row.names = TRUE
)

write.csv(
  data.frame(
    Model = c(
      "Main habitat RDA",
      "Visibility + obstruction sensitivity"
    ),
    R2 = c(
      rda_main_r2$r.squared,
      rda_detection_r2$r.squared
    ),
    adjusted_R2 = c(
      rda_main_r2$adj.r.squared,
      rda_detection_r2$adj.r.squared
    )
  ),
  "outputs/multivariate_checks/rda_sensitivity_r2.csv",
  row.names = FALSE
)




