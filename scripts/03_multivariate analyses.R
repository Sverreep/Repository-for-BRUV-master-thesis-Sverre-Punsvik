# 03_multivariate_analyses.R
#
# Purpose: Fit the statistical models used
#
# Inputs:
#   data_interim/station_analysis.rds

#
# Outputs:
#   Models and model results from multivariate analyses

# Packages
library(dplyr)
library(vegan)
library(permute)
library (tibble)
library (stringr)

# Load data

station_analysis <- readRDS(
  "data_interim/station_analysis.rds"
)




# Output folder

dir.create(
  "outputs/multivariate_analyses",
  recursive = TRUE,
  showWarnings = FALSE
)



#Community differences by gear
#PERMANOVAS and NMDS'

# Prepare data

comm_biomass <- station_analysis |>
  select(
    ends_with("_biomass_kg"),
    -Total_Biomass_kg
  )

# Retain taxa observed at three or more stations
taxon_occurrence <- colSums(comm_biomass > 0)

comm_biomass <- comm_biomass[
  ,
  taxon_occurrence >= 3,
  drop = FALSE
]

# Remove stations with no remaining 
keep_rows <- rowSums(comm_biomass) > 0

dat_comp <- station_analysis[keep_rows, ]
comm_comp <- comm_biomass[keep_rows, ]


# Permutation

perm <- how(
  blocks = dat_comp$Site
)

# Absolute biomass

# Square-root transformation
comm_sqrt <- sqrt(comm_comp)

# Bray-Curtis 
dist_abs <- vegdist(
  comm_sqrt,
  method = "bray"
)


# NMDS

set.seed(42)

nmds_abs <- metaMDS(
  dist_abs,
  k = 3,
  trymax = 999
)

nmds_abs$stress


# PERMANOVA

set.seed(42)

permanova_abs <- adonis2(
  dist_abs ~ lat + Gear,
  data = dat_comp,
  permutations = perm
)

permanova_abs


# Save absolute PERMANOVA results

saveRDS(
  permanova_abs,
  "outputs/multivariate_analyses/permanova_absolute_biomass.rds"
)

write.csv(
  as.data.frame(permanova_abs),
  "outputs/multivariate_analyses/permanova_absolute_biomass.csv",
  row.names = TRUE
)

# Proportional biomass

# Convert each station to proportional biomass composition
comm_prop <- decostand(
  comm_comp,
  method = "total"
)

# Bray-Curtis dissimilarity
dist_prop <- vegdist(
  comm_prop,
  method = "bray"
)


# NMDS

set.seed(42)

nmds_prop <- metaMDS(
  dist_prop,
  k = 2,
  trymax = 999
)

nmds_prop$stress


# PERMANOVA

set.seed(42)

permanova_prop <- adonis2(
  dist_prop ~ lat + Gear,
  data = dat_comp,
  permutations = perm
)

permanova_prop

#Save proportional PERMANOVA results

saveRDS(
  permanova_prop,
  "outputs/multivariate_analyses/permanova_proportional_biomass.rds"
)

write.csv(
  as.data.frame(permanova_prop),
  "outputs/multivariate_analyses/permanova_proportional_biomass.csv",
  row.names = TRUE
)

#Save both NMDS'
saveRDS(
  nmds_abs,
  "outputs/multivariate_analyses/nmds_absolute_biomass.rds"
)

saveRDS(
  nmds_prop,
  "outputs/multivariate_analyses/nmds_proportional_biomass.rds"
)



# Pairwise PERMANOVAs

pairwise_data <- dat_comp |>
  mutate(
    Gear = factor(
      Gear,
      levels = c(
        "BRUV",
        "Trammel net",
        "Fyke net"
      )
    ),
    Site = factor(Site)
  )

gear_pairs <- combn(
  levels(pairwise_data$Gear),
  2,
  simplify = FALSE
)

pair_names <- vapply(
  gear_pairs,
  paste,
  collapse = " vs ",
  FUN.VALUE = character(1)
)


# Absolute biomass

pairwise_abs <- lapply(
  gear_pairs,
  function(pair) {
    
    keep <- pairwise_data$Gear %in% pair
    
    dist_subset <- as.dist(
      as.matrix(dist_abs)[keep, keep]
    )
    
    perm_subset <- how(
      blocks = pairwise_data$Site[keep],
      nperm = 999
    )
    
    set.seed(42)
    
    adonis2(
      dist_subset ~ lat + Gear,
      data = droplevels(pairwise_data[keep, ]),
      permutations = perm_subset
    )
  }
)


# Proportional biomass

pairwise_prop <- lapply(
  gear_pairs,
  function(pair) {
    
    keep <- pairwise_data$Gear %in% pair
    
    dist_subset <- as.dist(
      as.matrix(dist_prop)[keep, keep]
    )
    
    perm_subset <- how(
      blocks = pairwise_data$Site[keep],
      nperm = 999
    )
    
    set.seed(42)
    
    adonis2(
      dist_subset ~ lat + Gear,
      data = droplevels(pairwise_data[keep, ]),
      permutations = perm_subset
    )
  }
)



# Pairwise PERMANOVA results

extract_pairwise_permanova <- function(
    models,
    comparisons,
    model_label
) {
  
  bind_rows(
    lapply(
      seq_along(models),
      function(i) {
        
        result <- as.data.frame(models[[i]])
        result$term <- rownames(result)
        
        gear_result <- result |>
          filter(term == "Gear")
        
        data.frame(
          Model = model_label,
          Comparison = comparisons[i],
          Df = gear_result$Df,
          `Sum of squares` = gear_result$SumOfSqs,
          R2 = gear_result$R2,
          F = gear_result$F,
          p_value = gear_result$`Pr(>F)`,
          check.names = FALSE
        )
      }
    )
  )
}


pairwise_permanova <- bind_rows(
  extract_pairwise_permanova(
    pairwise_abs,
    pair_names,
    "Absolute biomass (√ biomass; Bray–Curtis)"
  ),
  extract_pairwise_permanova(
    pairwise_prop,
    pair_names,
    "Proportional biomass (Bray–Curtis)"
  )
) |>
  group_by(Model) |>
  mutate(
    p_value_adj = p.adjust(
      p_value,
      method = "fdr"
    )
  ) |>
  ungroup()

pairwise_permanova

#Save pairwise PERMANOVA results
write.csv(
  pairwise_permanova,
  "outputs/multivariate_analyses/pairwise_permanova.csv",
  row.names = FALSE
)

saveRDS(
  list(
    absolute = pairwise_abs,
    proportional = pairwise_prop
  ),
  "outputs/multivariate_analyses/pairwise_permanova.rds"
)



# SIMPER

simper_abs <- simper(
  comm_sqrt,
  dat_comp$Gear
)

simper_prop <- simper(
  comm_prop,
  dat_comp$Gear
)

#Save SIMPER results
saveRDS(
  simper_abs,
  "outputs/multivariate_analyses/simper_absolute_biomass.rds"
)

saveRDS(
  simper_prop,
  "outputs/multivariate_analyses/simper_proportional_biomass.rds"
)





# Habitat RDA: BRUV stations

# BRUV stations only
rda_data <- station_analysis[
  station_analysis$Gear == "BRUV",
]


# Community matrixs
bio_cols <- names(rda_data)[
  grepl("_biomass_kg$", names(rda_data))
]

rda_comm <- rda_data[
  ,
  bio_cols,
  drop = FALSE
]


# Remove taxa never observed
rda_comm <- rda_comm[
  ,
  colSums(rda_comm) > 0,
  drop = FALSE
]


# Remove taxa observed at less than 3 stations
occ <- colSums(rda_comm > 0)

rare_species <- names(
  occ[occ < 3]
)

rda_comm <- rda_comm[
  ,
  occ >= 3,
  drop = FALSE
]

length(rare_species)
rare_species

# DCA gradient check

dca <- decorana(rda_comm)

summary(dca)



# environmental data

rda_vars <- c(
  "substrate_station",
  "vegetation_station",
  "depth",
  "relief",
  "Site",
  "Year"
)

sum(
  !complete.cases(
    rda_data[, rda_vars]
  )
)

keep_rda <- complete.cases(
  rda_data[, rda_vars]
)

rda_data <- rda_data[
  keep_rda,
]

rda_comm <- rda_comm[
  keep_rda,
]

stopifnot(
  nrow(rda_comm) == nrow(rda_data)
)


# Hellinger transformation

rda_comm_hel <- decostand(
  rda_comm,
  method = "hellinger"
)

rda_data <- as.data.frame(
  rda_data
)


# RDA

rda_habitat <- rda(
  rda_comm_hel ~
    substrate_station +
    vegetation_station +
    depth +
    relief +
    Condition(lat),
  data = rda_data
)

summary(rda_habitat)


# Factors used

rda_data$vegetation_station <- factor(
  rda_data$vegetation_station
)

rda_data$substrate_station <- factor(
  rda_data$substrate_station
)

rda_data$Site <- factor(
  rda_data$Site
)

rda_data$Year <- factor(
  rda_data$Year
)


# Permutation 

perm_rda <- how(
  blocks = rda_data$Site
)

# RDA results

rda_overall <- anova(
  rda_habitat,
  permutations = perm_rda
)

rda_r2 <- RsquareAdj(
  rda_habitat
)

rda_terms <- anova(
  rda_habitat,
  by = "margin",
  permutations = perm_rda
)

rda_axes <- anova(
  rda_habitat,
  by = "axis",
  permutations = perm_rda
)

rda_eigenvalues <- eigenvals(
  rda_habitat,
  model = "constrained"
)

rda_axis_variance <- rda_eigenvalues /
  sum(rda_eigenvalues)


rda_overall
rda_r2
rda_terms
rda_axes
rda_axis_variance





# Save RDA results

saveRDS(
  rda_habitat,
  "outputs/multivariate_analyses/rda_habitat_bruv.rds"
)

write.csv(
  as.data.frame(rda_overall),
  "outputs/multivariate_analyses/rda_habitat_overall.csv",
  row.names = TRUE
)

write.csv(
  as.data.frame(rda_terms),
  "outputs/multivariate_analyses/rda_habitat_terms.csv",
  row.names = TRUE
)

write.csv(
  as.data.frame(rda_axes),
  "outputs/multivariate_analyses/rda_habitat_axes.csv",
  row.names = TRUE
)

write.csv(
  data.frame(
    R2 = rda_r2$r.squared,
    adjusted_R2 = rda_r2$adj.r.squared
  ),
  "outputs/multivariate_analyses/rda_habitat_r2.csv",
  row.names = FALSE
)





# Save objects needed for multivariate checks

saveRDS(
  list(
    dat_comp = dat_comp,
    comm_sqrt = comm_sqrt,
    comm_prop = comm_prop,
    dist_abs = dist_abs,
    dist_prop = dist_prop,
    rda_data = rda_data,
    rda_comm_hel = rda_comm_hel
  ),
  "outputs/multivariate_analyses/multivariate_analyses_objects.rds"
)

