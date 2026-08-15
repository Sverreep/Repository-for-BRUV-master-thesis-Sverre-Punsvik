# 05_multivariate_visualization.R
#
# Purpose: Create final figures and result tables from the
# multivariate analyses.
#
# Inputs:
#   outputs/multivariate_analyses/multivariate_analyses_objects.rds
#   outputs/multivariate_analyses/nmds_absolute_biomass.rds
#   outputs/multivariate_analyses/nmds_proportional_biomass.rds
#   outputs/multivariate_analyses/rda_habitat_bruv.rds
#
# Outputs:
#   NMDS and RDA figures, associated result tables.


# Packages

library(dplyr)
library(vegan)
library(flextable)
library(officer)
library(stringr)
library(tibble)


# Load objects

multivar <- readRDS(
  "outputs/multivariate_analyses/multivariate_analyses_objects.rds"
)

nmds_abs <- readRDS(
  "outputs/multivariate_analyses/nmds_absolute_biomass.rds"
)

nmds_prop <- readRDS(
  "outputs/multivariate_analyses/nmds_proportional_biomass.rds"
)

rda_habitat <- readRDS(
  "outputs/multivariate_analyses/rda_habitat_bruv.rds"
)


# Extract

dat_comp <- multivar$dat_comp
rda_data <- multivar$rda_data


# Output folder

dir.create(
  "outputs/multivariate_visualization",
  recursive = TRUE,
  showWarnings = FALSE
)




# Absolute biomass NMDS

# Site scores
nmds_scores_abs <- as.data.frame(
  scores(
    nmds_abs,
    display = "sites"
  )
)

nmds_scores_abs$Gear <- dat_comp$Gear


# Gear colours
gear_cols <- c(
  "BRUV" = "#8da0cb",
  "Trammel net" = "#fc8d62",
  "Fyke net" = "#66c2a5"
)


# Save figure
png(
  "outputs/multivariate_visualization/NMDS_absolute_biomass.png",
  width = 2000,
  height = 2000,
  res = 300
)


# Empty plot
plot(
  nmds_scores_abs$NMDS1,
  nmds_scores_abs$NMDS2,
  type = "n",
  xlab = "NMDS1",
  ylab = "NMDS2"
)


# SD ellipses
ordiellipse(
  nmds_abs,
  groups = dat_comp$Gear,
  kind = "sd",
  draw = "polygon",
  col = gear_cols,
  alpha = 80,
  border = gear_cols,
  lwd = 2
)


# Station points
points(
  nmds_scores_abs$NMDS1,
  nmds_scores_abs$NMDS2,
  pch = 21,
  bg = gear_cols[nmds_scores_abs$Gear],
  col = "grey20",
  cex = 1.3
)


# Gear centroids
centroids_abs <- aggregate(
  cbind(NMDS1, NMDS2) ~ Gear,
  data = nmds_scores_abs,
  FUN = mean
)

points(
  centroids_abs$NMDS1,
  centroids_abs$NMDS2,
  pch = 23,
  bg = gear_cols[centroids_abs$Gear],
  col = "black",
  cex = 2
)

dev.off()



# Proportional biomass NMDS

# Extract site scores
nmds_scores_prop <- as.data.frame(
  scores(
    nmds_prop,
    display = "sites"
  )
)

nmds_scores_prop$Gear <- dat_comp$Gear


# Save figure
png(
  "outputs/multivariate_visualization/NMDS_proportional_biomass.png",
  width = 2000,
  height = 2000,
  res = 300
)


# Empty plot
plot(
  nmds_scores_prop$NMDS1,
  nmds_scores_prop$NMDS2,
  type = "n",
  xlab = "NMDS1",
  ylab = "NMDS2"
)


# Station points
points(
  nmds_scores_prop$NMDS1,
  nmds_scores_prop$NMDS2,
  pch = 21,
  bg = gear_cols[nmds_scores_prop$Gear],
  col = "grey20",
  cex = 1.3
)


# SD ellipses
ordiellipse(
  nmds_prop,
  groups = dat_comp$Gear,
  kind = "sd",
  draw = "polygon",
  col = gear_cols,
  alpha = 80,
  border = gear_cols,
  lwd = 2
)


# Gear centroids
centroids_prop <- aggregate(
  cbind(NMDS1, NMDS2) ~ Gear,
  data = nmds_scores_prop,
  FUN = mean
)

points(
  centroids_prop$NMDS1,
  centroids_prop$NMDS2,
  pch = 23,
  bg = gear_cols[centroids_prop$Gear],
  col = "black",
  cex = 2
)


# Legend
legend(
  "topleft",
  legend = c(
    "BRUV",
    "Trammel net",
    "Fyke net"
  ),
  pt.bg = gear_cols[
    c(
      "BRUV",
      "Trammel net",
      "Fyke net"
    )
  ],
  pch = 21,
  pt.cex = 1.5,
  cex = 1.1,
  col = "grey20",
  bty = "o",
  box.col = "#E6D7B8",
  bg = NA
)

dev.off()




# PERMANOVA results table

extract_permanova <- function(model, model_label) {
  
  result <- as.data.frame(model)
  result$term <- rownames(result)
  
  result |>
    filter(term %in% c("lat", "Gear")) |>
    transmute(
      Model = model_label,
      Factor = recode(
        term,
        "lat" = "Latitude",
        "Gear" = "Gear"
      ),
      Df = Df,
      `Sum of squares` = SumOfSqs,
      R2 = R2,
      F = F,
      p_raw = `Pr(>F)`
    )
}


permanova_table <- bind_rows(
  extract_permanova(
    permanova_abs,
    "Absolute biomass (√ biomass; Bray–Curtis)"
  ),
  extract_permanova(
    permanova_prop,
    "Proportional biomass (Bray–Curtis)"
  )
) |>
  mutate(
    across(
      c(`Sum of squares`, R2, F),
      ~ round(.x, 3)
    ),
    p_value = case_when(
      p_raw < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p_raw)
    ),
    sig = case_when(
      p_raw < 0.001 ~ "***",
      p_raw < 0.01 ~ "**",
      p_raw < 0.05 ~ "*",
      p_raw < 0.1 ~ "·",
      TRUE ~ ""
    )
  ) |>
  select(
    Model,
    Factor,
    Df,
    `Sum of squares`,
    R2,
    F,
    p_value,
    sig
  )

permanova_table



write.csv(
  permanova_table,
  "outputs/multivariate_visualization/permanova_comparison_table.csv",
  row.names = FALSE
)


# Format PERMANOVA table

ft_permanova <- flextable(
  permanova_table
) |>
  theme_booktabs() |>
  align(
    j = 1:2,
    align = "left",
    part = "all"
  ) |>
  align(
    j = 3:ncol(permanova_table),
    align = "center",
    part = "all"
  ) |>
  bold(part = "header") |>
  bold(
    i = ~ sig != "",
    bold = TRUE
  )

thin <- fp_border(
  color = "black",
  width = 0.5
)

ft_permanova <- ft_permanova |>
  border_outer(border = thin) |>
  border_inner_h(border = thin) |>
  border_inner_v(border = thin) |>
  hline(
    i = 1,
    border = fp_border(width = 1.2),
    part = "header"
  ) |>
  fontsize(
    size = 10,
    part = "all"
  ) |>
  padding(
    padding = 4,
    part = "all"
  ) |>
  autofit()

ft_permanova

save_as_image(
  ft_permanova,
  path = "outputs/multivariate_visualization/permanova_comparison_table.png"
)


# Pairwise PERMANOVA results

pairwise_permanova <- read.csv(
  "outputs/multivariate_analyses/pairwise_permanova.csv",
  check.names = FALSE
)


pairwise_table <- pairwise_permanova |>
  mutate(
    across(
      c(`Sum of squares`, R2, F),
      ~ round(.x, 3)
    ),
    p_value_raw = p_value,
    p_value = case_when(
      p_value_raw < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p_value_raw)
    ),
    p_value_adj_display = case_when(
      p_value_adj < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p_value_adj)
    ),
    sig = case_when(
      p_value_adj < 0.001 ~ "***",
      p_value_adj < 0.01 ~ "**",
      p_value_adj < 0.05 ~ "*",
      p_value_adj < 0.1 ~ "·",
      TRUE ~ ""
    )
  ) |>
  select(
    Model,
    Comparison,
    Df,
    `Sum of squares`,
    R2,
    F,
    p_value,
    `Adjusted p-value` = p_value_adj_display,
    sig
  )

pairwise_table

#Save csv
write.csv(
  pairwise_table,
  "outputs/multivariate_visualization/pairwise_permanova_table.csv",
  row.names = FALSE
)

#Make final table
ft_pairwise <- flextable(
  pairwise_table
) |>
  theme_booktabs() |>
  align(
    j = 1:2,
    align = "left",
    part = "all"
  ) |>
  align(
    j = 3:ncol(pairwise_table),
    align = "center",
    part = "all"
  ) |>
  bold(part = "header") |>
  bold(
    i = ~ sig != "",
    bold = TRUE
  )

thin <- fp_border(
  color = "black",
  width = 0.5
)

ft_pairwise <- ft_pairwise |>
  border_outer(border = thin) |>
  border_inner_h(border = thin) |>
  border_inner_v(border = thin) |>
  hline(
    i = 1,
    border = fp_border(width = 1.2),
    part = "header"
  ) |>
  fontsize(
    size = 10,
    part = "all"
  ) |>
  padding(
    padding = 4,
    part = "all"
  ) |>
  autofit()

ft_pairwise

#Save final table as PNG
save_as_image(
  ft_pairwise,
  path = "outputs/multivariate_visualization/pairwise_permanova_table.png"
)



# SIMPER results

simper_abs <- readRDS(
  "outputs/multivariate_analyses/simper_absolute_biomass.rds"
)

simper_prop <- readRDS(
  "outputs/multivariate_analyses/simper_proportional_biomass.rds"
)



# make SIMPER results table

latin_name_lookup <- c(
  "G.morhua" = "Gadus morhua",
  "P.pollachius" = "Pollachius pollachius",
  "P.virens" = "Pollachius virens",
  "M.molva" = "Molva molva",
  "R.clavata" = "Raja clavata",
  "C.rupestris" = "Ctenolabrus rupestris",
  "H.hippoglossus" = "Hippoglossus hippoglossus",
  "G.galeus" = "Galeorhinus galeus",
  "S.acanthias" = "Squalus acanthias",
  "L.limanda" = "Limanda limanda",
  "P.platessa" = "Pleuronectes platessa"
)


extract_simper_table <- function(
    simper_object,
    model_name,
    top_n = 5
) {
  
  bind_rows(
    lapply(
      names(simper_object),
      function(comparison) {
        
        as.data.frame(
          simper_object[[comparison]]
        ) |>
          rownames_to_column("Taxon") |>
          arrange(desc(average)) |>
          mutate(
            total_average = sum(
              average,
              na.rm = TRUE
            ),
            contribution_percent =
              average / total_average * 100,
            cumulative_percent =
              cumsum(contribution_percent)
          ) |>
          slice_head(n = top_n) |>
          mutate(
            Model = model_name,
            Comparison = comparison
          )
      }
    )
  ) |>
    mutate(
      Taxon = str_remove(
        Taxon,
        "_biomass_kg$"
      ),
      Taxon = str_replace_all(
        Taxon,
        "_",
        " "
      ),
      Taxon = recode(
        Taxon,
        !!!latin_name_lookup,
        .default = Taxon
      ),
      Comparison = str_replace_all(
        Comparison,
        "_",
        " vs "
      )
    )
}


simper_table <- bind_rows(
  extract_simper_table(
    simper_abs,
    "Absolute biomass",
    top_n = 5
  ),
  extract_simper_table(
    simper_prop,
    "Proportional biomass",
    top_n = 5
  )
) |>
  rename(
    `Gear comparison` = Comparison,
    `Average contribution` = average,
    `Average group A` = ava,
    `Average group B` = avb,
    `Contribution (%)` = contribution_percent,
    `Cumulative contribution (%)` = cumulative_percent
  ) |>
  mutate(
    group_A = str_trim(
      str_extract(
        `Gear comparison`,
        "^[^v]+"
      )
    ),
    group_B = str_trim(
      str_extract(
        `Gear comparison`,
        "(?<=vs ).+$"
      )
    ),
    `Higher in` = case_when(
      `Average group A` > `Average group B` ~ group_A,
      `Average group B` > `Average group A` ~ group_B,
      TRUE ~ "Similar"
    ),
    `Average contribution` = round(
      as.numeric(`Average contribution`),
      3
    ),
    `Contribution (%)` = round(
      `Contribution (%)`,
      1
    ),
    `Cumulative contribution (%)` = round(
      `Cumulative contribution (%)`,
      1
    )
  ) |>
  select(
    Model,
    `Gear comparison`,
    Taxon,
    `Contribution (%)`,
    `Cumulative contribution (%)`,
    `Higher in`,
    `Average contribution`
  )

simper_table



#Save as CSV
write.csv(
  simper_table,
  "outputs/multivariate_visualization/simper_results_table.csv",
  row.names = FALSE
)


# Format SIMPER table

ft_simper <- flextable(
  simper_table
) |>
  theme_booktabs() |>
  merge_v(
    j = c(
      "Model",
      "Gear comparison"
    )
  ) |>
  align(
    j = c(
      "Model",
      "Gear comparison",
      "Taxon"
    ),
    align = "left",
    part = "all"
  ) |>
  align(
    j = 4:ncol(simper_table),
    align = "center",
    part = "all"
  ) |>
  bold(part = "header")

thin <- fp_border(
  color = "black",
  width = 0.5
)

ft_simper <- ft_simper |>
  border_outer(border = thin) |>
  border_inner_h(border = thin) |>
  border_inner_v(border = thin) |>
  hline(
    i = 1,
    border = fp_border(width = 1.2),
    part = "header"
  )

#Comparison breaks for horizontal line

comparison_breaks <- which(
  paste(
    simper_table$Model[-1],
    simper_table$`Gear comparison`[-1]
  ) !=
    paste(
      simper_table$Model[-nrow(simper_table)],
      simper_table$`Gear comparison`[-nrow(simper_table)]
    )
)

if (length(comparison_breaks) > 0) {
  
  ft_simper <- hline(
    ft_simper,
    i = comparison_breaks,
    border = fp_border(
      color = "black",
      width = 1
    ),
    part = "body"
  )
}


#Separate absolute and prop
model_breaks <- which(
  simper_table$Model[-1] !=
    simper_table$Model[-nrow(simper_table)]
)

if (length(model_breaks) > 0) {
  
  ft_simper <- hline(
    ft_simper,
    i = model_breaks,
    border = fp_border(
      color = "black",
      width = 2
    ),
    part = "body"
  )
}


ft_simper <- ft_simper |>
  fontsize(
    size = 8.5,
    part = "all"
  ) |>
  padding(
    padding = 3,
    part = "all"
  ) |>
  autofit()

ft_simper

#Save final table
save_as_image(
  ft_simper,
  path = "outputs/multivariate_visualization/simper_results_table.png"
)




# Habitat RDA: BRUV stations

plot_rda_pub <- function(
    rda_model,
    df,
    group_var = "vegetation_station",
    cont_vars = c("depth", "relief", "Total_Biomass_kg"),
    scaling = 2,
    ellipse_kind = "sd",
    ellipse_conf = 0.95,
    show_species = FALSE,
    top_n_species = 0,
    top_species_symbols_n = 0,
    top_species_pch = c(21, 22, 24, 25),
    main = NULL
) {
  
  stopifnot(inherits(rda_model, "rda"))
  stopifnot(group_var %in% names(df))
  stopifnot(all(cont_vars %in% names(df)))
  
  # Grouping variable
  grp <- droplevels(
    factor(df[[group_var]])
  )
  
  # Vegetation colours
  veg_cols <- c(
    "Kelp" = "#66C2A5",
    "Low/mid profile vegetation" = "#8DA0CB",
    "No vegetation" = "#D9C8A9"
  )
  
  if (!all(levels(grp) %in% names(veg_cols))) {
    missing <- setdiff(
      levels(grp),
      names(veg_cols)
    )
    
    stop(
      "veg_cols is missing these group levels: ",
      paste(missing, collapse = ", ")
    )
  }
  
  cols <- veg_cols[levels(grp)]
  
  # Axis labels with constrained variance explained
  eig <- rda_model$CCA$eig
  
  if (is.null(eig) || length(eig) < 2) {
    
    xlab <- "RDA1"
    ylab <- "RDA2"
    
  } else {
    
    prop <- eig / sum(eig)
    
    xlab <- sprintf(
      "RDA1 (%.1f%%)",
      100 * prop[1]
    )
    
    ylab <- sprintf(
      "RDA2 (%.1f%%)",
      100 * prop[2]
    )
  }
  
  # Base ordination
  plot(
    rda_model,
    type = "n",
    scaling = scaling,
    main = main,
    xlab = xlab,
    ylab = ylab
  )
  
  # Vegetation ellipses
  ordiellipse(
    rda_model,
    groups = grp,
    display = "sites",
    scaling = scaling,
    kind = ellipse_kind,
    conf = ellipse_conf,
    draw = "lines",
    col = cols,
    lwd = 3
  )
  
  # Stations
  points(
    rda_model,
    display = "sites",
    scaling = scaling,
    pch = 21,
    bg = cols[grp],
    col = "grey20",
    cex = 1.25
  )
  
  # Continuous environmental vectors
  ef_data <- df[
    ,
    cont_vars,
    drop = FALSE
  ]
  
  names(ef_data) <- dplyr::recode(
    names(ef_data),
    "depth" = "Depth",
    "relief" = "Relief",
    "Total_Biomass_kg" = "Total biomass"
  )
  
  ef_cont <- vegan::envfit(
    rda_model,
    ef_data,
    permutations = 999
  )
  
  plot(
    ef_cont,
    col = "black"
  )
  
  # Strongest associated taxa
  if (top_species_symbols_n > 0) {
    
    sp <- vegan::scores(
      rda_model,
      display = "species",
      scaling = scaling
    )
    
    sp_df <- as.data.frame(sp)
    
    sp_strength <- sqrt(
      sp_df[, 1]^2 +
        sp_df[, 2]^2
    )
    
    keep <- order(
      sp_strength,
      decreasing = TRUE
    )[
      seq_len(
        min(
          top_species_symbols_n,
          nrow(sp_df)
        )
      )
    ]
    
    # Taxon labels
    sp_names <- rownames(sp_df)[keep]
    
    sp_names <- sub(
      "_biomass_kg$",
      "",
      sp_names
    )
    
    sp_names <- gsub(
      "_biomass_kg",
      "",
      sp_names
    )
    
    sp_names <- gsub(
      "_",
      " ",
      sp_names
    )
    
    sp_names <- gsub(
      "^([A-Z])\\.([a-z])",
      "\\1. \\2",
      sp_names
    )
    
    # Italicise species-level names
    sp_labels_txt <- ifelse(
      grepl(
        "^[A-Z]\\. [a-z]+$",
        sp_names
      ),
      paste0(
        "italic('",
        sp_names,
        "')"
      ),
      paste0(
        "'",
        sp_names,
        "'"
      )
    )
    
    sp_labels <- parse(
      text = sp_labels_txt
    )
    
    pchs <- rep(
      top_species_pch,
      length.out = length(keep)
    )
    
    # Taxon symbols
    points(
      sp_df[keep, 1],
      sp_df[keep, 2],
      pch = pchs,
      bg = "black",
      col = "black",
      cex = ifelse(
        pchs == 8,
        3.0,
        1.4
      )
    )
    
    # Taxon legend
    legend(
      "topleft",
      legend = sp_labels,
      pch = pchs,
      pt.bg = "black",
      col = "black",
      bty = "n",
      title = "Top associated taxa",
      cex = 0.8
    )
  }
  
  # Vegetation legend
  legend(
    "bottomright",
    legend = levels(grp),
    pt.bg = cols,
    pch = 21,
    pt.cex = 1.3,
    col = "grey20",
    bty = "n",
    title = "Vegetation",
    inset = 0.02,
    x.intersp = 0.8,
    y.intersp = 1.1,
    cex = 0.8
  )
  
  invisible(
    list(
      grp = grp,
      cols = cols,
      envfit = ef_cont
    )
  )
}


png(
  "outputs/multivariate_visualization/RDA_habitat_BRUV.png",
  width = 2000,
  height = 1600,
  res = 300
)

plot_rda_pub(
  rda_habitat,
  rda_data,
  group_var = "vegetation_station",
  cont_vars = c(
    "depth",
    "relief"
  ),
  scaling = 2,
  ellipse_kind = "sd",
  top_species_symbols_n = 4
)

dev.off()






# RDA results table

rda_overall_raw <- read.csv(
  "outputs/multivariate_analyses/rda_habitat_overall.csv",
  row.names = 1,
  check.names = FALSE
)

rda_terms_raw <- read.csv(
  "outputs/multivariate_analyses/rda_habitat_terms.csv",
  row.names = 1,
  check.names = FALSE
)

rda_r2 <- read.csv(
  "outputs/multivariate_analyses/rda_habitat_r2.csv"
)


# Overall model
rda_overall_table <- rda_overall_raw |>
  tibble::rownames_to_column("Factor") |>
  filter(Factor == "Model") |>
  transmute(
    Test = "Overall model",
    Factor = "Habitat model",
    Df = Df,
    Variance = Variance,
    F = F,
    p_raw = `Pr(>F)`
  )


# Marginal effects
rda_terms_table <- rda_terms_raw |>
  tibble::rownames_to_column("Factor") |>
  filter(Factor != "Residual") |>
  transmute(
    Test = "Marginal effect",
    Factor = recode(
      Factor,
      "substrate_station" = "Substrate",
      "vegetation_station" = "Vegetation",
      "depth" = "Depth",
      "relief" = "Relief"
    ),
    Df = Df,
    Variance = Variance,
    F = F,
    p_raw = `Pr(>F)`
  )


# Combine
rda_results_table <- bind_rows(
  rda_overall_table,
  rda_terms_table
) |>
  mutate(
    across(
      c(Variance, F),
      ~ round(.x, 3)
    ),
    p_value = case_when(
      p_raw < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p_raw)
    ),
    sig = case_when(
      p_raw < 0.001 ~ "***",
      p_raw < 0.01 ~ "**",
      p_raw < 0.05 ~ "*",
      p_raw < 0.1 ~ "·",
      TRUE ~ ""
    )
  ) |>
  select(
    Test,
    Factor,
    Df,
    Variance,
    F,
    p_value,
    sig
  )

rda_results_table



write.csv(
  rda_results_table,
  "outputs/multivariate_visualization/rda_habitat_results_table.csv",
  row.names = FALSE
)


# Format RDA results table

ft_rda <- flextable(
  rda_results_table
) |>
  theme_booktabs() |>
  align(
    j = 1:2,
    align = "left",
    part = "all"
  ) |>
  align(
    j = 3:ncol(rda_results_table),
    align = "center",
    part = "all"
  ) |>
  bold(part = "header") |>
  bold(
    i = ~ sig != "",
    bold = TRUE
  )

thin <- fp_border(
  color = "black",
  width = 0.5
)

ft_rda <- ft_rda |>
  border_outer(border = thin) |>
  border_inner_h(border = thin) |>
  border_inner_v(border = thin) |>
  hline(
    i = 1,
    border = fp_border(width = 1.2),
    part = "header"
  ) |>
  fontsize(
    size = 10,
    part = "all"
  ) |>
  padding(
    padding = 4,
    part = "all"
  ) |>
  autofit()

ft_rda




save_as_image(
  ft_rda,
  path = "outputs/multivariate_visualization/rda_habitat_results_table.png"
)




# RDA top taxa table

# Species scores
rda_species_scores <- scores(
  rda_habitat,
  display = "species",
  scaling = 2
)

# Strength of association with first two RDA axes
rda_species_strength <- sqrt(
  rda_species_scores[, 1]^2 +
    rda_species_scores[, 2]^2
)

# Create ranked table
rda_top_taxa <- data.frame(
  Species = rownames(rda_species_scores),
  RDA1 = rda_species_scores[, 1],
  RDA2 = rda_species_scores[, 2],
  Strength = rda_species_strength
) |>
  arrange(desc(Strength)) |>
  slice_head(n = 10) |>
  mutate(
    Taxon = gsub(
      "_biomass_kg$",
      "",
      Species
    ),
    Taxon = gsub(
      "_",
      " ",
      Taxon
    ),
    RDA1 = round(RDA1, 3),
    RDA2 = round(RDA2, 3),
    Strength = round(Strength, 3)
  ) |>
  select(
    Taxon,
    RDA1,
    RDA2,
    Strength
  )

rda_top_taxa



write.csv(
  rda_top_taxa,
  "outputs/multivariate_visualization/rda_top_taxa.csv",
  row.names = FALSE
)



# Format top taxa table

ft_rda_taxa <- flextable(
  rda_top_taxa
) |>
  theme_booktabs() |>
  autofit() |>
  bold(part = "header") |>
  align(
    j = 1,
    align = "left",
    part = "all"
  ) |>
  align(
    j = 2:4,
    align = "center",
    part = "all"
  ) |>
  fontsize(
    size = 10
  ) |>
  set_caption(
    caption = paste(
      "Taxa showing the strongest associations with",
      "constrained habitat gradients in the RDA."
    )
  )

ft_rda_taxa

#Save PNG
save_as_image(
  ft_rda_taxa,
  path = "outputs/multivariate_visualization/rda_top_taxa.png"
)

