# Packages

library(dplyr)
library(tidyr)
library(stringr)
library(readr)
library(ggplot2)
library(tidytext)
library (patchwork)

# Load data

station_analysis <- readRDS(
  "data_interim/station_analysis.rds"
)


# Output = descriptive results and visualization

# Gear summary

gear_summary <- station_analysis |>
  group_by(Gear) |>
  summarise(
    stations = n(),
    total_abundance = sum(TotalAbund, na.rm = TRUE),
    average_abundance = mean(TotalAbund, na.rm = TRUE),
    total_biomass_kg = sum(Total_Biomass_kg, na.rm = TRUE),
    average_biomass_kg = mean(Total_Biomass_kg, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    average_individual_weight_kg = if_else(
      total_abundance > 0,
      total_biomass_kg / total_abundance,
      NA_real_
    )
  )

# Depth by gear

depth_plot_data <- station_analysis |>
  sf::st_drop_geometry() |>
  filter(!is.na(depth)) |>
  mutate(
    Gear = factor(
      Gear,
      levels = c("BRUV", "Trammel net", "Fyke net")
    )
  )

gear_cols <- c(
  "BRUV" = "#8da0cb",
  "Trammel net" = "#fc8d62",
  "Fyke net" = "#66c2a5"
)


# Boxplot

depth_boxplot <- ggplot(
  depth_plot_data,
  aes(x = Gear, y = depth, fill = Gear)
) +
  geom_boxplot(
    width = 0.55,
    alpha = 0.85,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.4
  ) +
  geom_jitter(
    aes(colour = Gear),
    width = 0.15,
    size = 1.8,
    alpha = 0.45
  ) +
  scale_fill_manual(values = gear_cols) +
  scale_colour_manual(values = gear_cols) +
  scale_y_reverse() +
  labs(
    x = NULL,
    y = "Depth (m)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.title.y = element_text(
      size = 13,
      color = "black"
    ),
    axis.text.x = element_text(
      size = 12,
      color = "black",
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 11,
      color = "black"
    ),
    plot.margin = margin(8, 8, 8, 8)
  )

depth_boxplot


# Save plot

ggsave(
  "outputs/descriptive_results_visualization/depth_boxplot_by_gear.png",
  depth_boxplot,
  width = 7,
  height = 5,
  dpi = 300,
  bg = "white"
)



# Taxa observed by gear

taxa_columns <- names(station_analysis) |>
  str_subset("_abundance$")

gear_taxa_summary <- station_analysis |>
  select(Gear, all_of(taxa_columns)) |>
  pivot_longer(
    cols = -Gear,
    names_to = "taxon",
    values_to = "abundance"
  ) |>
  mutate(
    taxon = str_remove(taxon, "_abundance$")
  ) |>
  group_by(Gear, taxon) |>
  summarise(
    present = any(abundance > 0, na.rm = TRUE),
    .groups = "drop"
  ) |>
  filter(present) |>
  add_count(taxon, name = "n_gears") |>
  group_by(Gear) |>
  summarise(
    taxa_observed = n(),
    unique_taxa = sum(n_gears == 1),
    .groups = "drop"
  )


# Combined table

combined_gear_summary <- gear_summary |>
  left_join(gear_taxa_summary, by = "Gear") |>
  transmute(
    Gear = paste0(Gear, " (n = ", stations, ")"),
    `Tot. abundance` = round(total_abundance),
    `Avg. abundance` = round(average_abundance, 2),
    `Tot. biomass (kg)` = round(total_biomass_kg, 2),
    `Avg. biomass (kg)` = round(average_biomass_kg, 2),
    `Avg. indiv. weight (kg)` = round(average_individual_weight_kg, 2),
    `Taxa observed (unique)` = paste0(taxa_observed, " (", unique_taxa, ")")
  )

combined_gear_summary

View(combined_gear_summary)

# Save table

write_csv(
  combined_gear_summary,
  "outputs/descriptive_results_visualization/combined_gear_summary.csv"
)





# Site-equivalent catch summary
#
# Standardized sampling effort per site:
# BRUV = 12 stations
# Fyke net = 6 stations
# Trammel net = 4 stations


# Add site-equivalent sampling effort

station_site <- station_analysis |>
  mutate(
    site_effort = case_when(
      Gear == "BRUV" ~ 12,
      Gear == "Fyke net" ~ 6,
      Gear == "Trammel net" ~ 4,
      TRUE ~ NA_real_
    )
  )

stopifnot(!anyNA(station_site$site_effort))


# Site-equivalent abundance and biomass by gear

site_equiv_summary <- station_site |>
  group_by(Gear, site_effort) |>
  summarise(
    abundance = mean(TotalAbund, na.rm = TRUE) * first(site_effort),
    biomass_kg = mean(Total_Biomass_kg, na.rm = TRUE) * first(site_effort),
    .groups = "drop"
  )


# Identify taxon biomass and abundance columns

biomass_cols <- names(station_site) |>
  str_subset("_biomass_kg$")

abundance_cols <- str_replace(
  biomass_cols,
  "_biomass_kg$",
  "_abundance"
)

stopifnot(all(abundance_cols %in% names(station_site)))


# Top 3 taxa by site-equivalent biomass

top3_taxa <- station_site |>
  select(
    Gear,
    site_effort,
    all_of(biomass_cols),
    all_of(abundance_cols)
  ) |>
  pivot_longer(
    cols = -c(Gear, site_effort),
    names_to = c("taxon", ".value"),
    names_pattern = "^(.*)_(biomass_kg|abundance)$"
  ) |>
  mutate(
    biomass_kg = replace_na(biomass_kg, 0),
    abundance = replace_na(abundance, 0)
  ) |>
  group_by(Gear, site_effort, taxon) |>
  summarise(
    biomass_kg = mean(biomass_kg, na.rm = TRUE) * first(site_effort),
    abundance = mean(abundance, na.rm = TRUE) * first(site_effort),
    .groups = "drop"
  ) |>
  filter(biomass_kg > 0) |>
  group_by(Gear) |>
  slice_max(
    biomass_kg,
    n = 3,
    with_ties = FALSE
  ) |>
  arrange(Gear, desc(biomass_kg)) |>
  mutate(
    rank = row_number(),
    value = paste0(
      taxon,
      " (", round(biomass_kg, 2), " kg; ",
      round(abundance), " ind.)"
    )
  ) |>
  select(Gear, rank, value) |>
  pivot_wider(
    names_from = rank,
    values_from = value,
    names_prefix = "top_taxon_"
  ) |>
  ungroup()


# Combine table

site_equiv_table <- site_equiv_summary |>
  left_join(top3_taxa, by = "Gear") |>
  transmute(
    `Gear (effort)` = paste0(Gear, " (n = ", site_effort, ")"),
    Abundance = round(abundance, 2),
    `Biomass (kg)` = round(biomass_kg, 2),
    `Top taxon 1` = top_taxon_1,
    `Top taxon 2` = top_taxon_2,
    `Top taxon 3` = top_taxon_3
  )

site_equiv_table


# Save table

write_csv(
  site_equiv_table,
  "outputs/descriptive_results_visualization/site_equivalent_catch_table.csv"
)



# Top 4 biomass-contributing taxa by gear

gear_cols <- c(
  "BRUV" = "#8da0cb",
  "Trammel net" = "#fc8d62",
  "Fyke net" = "#66c2a5"
)


# Convert biomass data to long format

biomass_by_gear_long <- station_analysis |>
  select(
    Gear,
    ends_with("_biomass_kg")
  ) |>
  select(
    -Total_Biomass_kg
  ) |>
  pivot_longer(
    cols = ends_with("_biomass_kg"),
    names_to = "Taxon",
    values_to = "biomass_kg"
  ) |>
  mutate(
    Taxon = str_remove(Taxon, "_biomass_kg$"),
    Taxon = str_replace_all(Taxon, "_", " ")
  )


# Sum biomass per taxon within each gear

biomass_by_gear <- biomass_by_gear_long |>
  group_by(Gear, Taxon) |>
  summarise(
    total_biomass_kg = sum(biomass_kg, na.rm = TRUE),
    .groups = "drop"
  ) |>
  filter(total_biomass_kg > 0) |>
  group_by(Gear) |>
  mutate(
    percent_biomass = 100 * total_biomass_kg / sum(total_biomass_kg)
  ) |>
  ungroup()


# Keep top 4 taxa within each gear

latin_name_lookup <- c(
  "G.morhua" = "Gadus morhua",
  "P.pollachius" = "Pollachius pollachius",
  "P.virens" = "Pollachius virens",
  "M.molva" = "Molva molva",
  "R.clavata" = "Raja clavata",
  "C.rupestris" = "Ctenolabrus rupestris",
  "H.hippoglossus" = "Hippoglossus hippoglossus"
)

top4_biomass_by_gear <- biomass_by_gear |>
  group_by(Gear) |>
  slice_max(
    order_by = percent_biomass,
    n = 4,
    with_ties = FALSE
  ) |>
  arrange(Gear, desc(percent_biomass)) |>
  mutate(
    kg_label = paste0(round(total_biomass_kg, 1), " kg"),
    Taxon_full = recode(Taxon, !!!latin_name_lookup, .default = Taxon),
    Taxon_label_ordered = tidytext::reorder_within(
      Taxon_full,
      percent_biomass,
      Gear
    )
  ) |>
  ungroup()


# Save values

write_csv(
  top4_biomass_by_gear |>
    select(Gear, Taxon_full, total_biomass_kg, percent_biomass),
  "outputs/descriptive_results_visualization/top4_biomass_by_gear.csv"
)


# Plot

top4_biomass_by_gear_plot <- ggplot(
  top4_biomass_by_gear,
  aes(
    x = Taxon_label_ordered,
    y = percent_biomass,
    fill = Gear
  )
) +
  geom_col(
    width = 0.68
  ) +
  geom_text(
    aes(label = kg_label),
    hjust = -0.25,
    size = 3.6,
    colour = "black"
  ) +
  coord_flip() +
  facet_wrap(
    ~ Gear,
    scales = "free_y",
    nrow = 1
  ) +
  scale_fill_manual(values = gear_cols) +
  tidytext::scale_x_reordered(
    labels = function(x) {
      x_clean <- tidytext::reorder_func(x)
      parse(text = paste0("italic('", x_clean, "')"))
    }
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.4))
  ) +
  labs(
    x = NULL,
    y = "Contribution to gear-specific biomass (%)"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 12),
    strip.background = element_blank(),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(margin = margin(t = 8)),
    panel.spacing = unit(1.5, "lines"),
    plot.margin = margin(8, 20, 8, 8)
  )

top4_biomass_by_gear_plot


# Save plot

ggsave(
  filename = "outputs/descriptive_results_visualization/top4_biomass_by_gear.png",,
  plot = top4_biomass_by_gear_plot,
  width = 11,
  height = 5,
  dpi = 300,
  bg = "white"
)



# All taxa abundance and biomass by gear

# Identify taxon columns

taxa_abundance_cols <- names(station_analysis) |>
  str_subset("_abundance$")

taxa_biomass_cols <- names(station_analysis) |>
  str_subset("_biomass_kg$") |>
  setdiff("Total_Biomass_kg")


# Add abundance and biomass by taxon and gear

taxa_per_gear <- station_analysis |>
  select(
    Gear,
    all_of(taxa_abundance_cols),
    all_of(taxa_biomass_cols)
  ) |>
  pivot_longer(
    cols = -Gear,
    names_to = c("taxon", ".value"),
    names_pattern = "^(.*)_(abundance|biomass_kg)$"
  ) |>
  mutate(
    abundance = replace_na(abundance, 0),
    biomass_kg = replace_na(biomass_kg, 0),
    taxon_level = case_when(
      str_detect(taxon, fixed(".")) ~ "Species",
      taxon == "Pleuronectiformes" ~ "Order",
      TRUE ~ "Family"
    )
  ) |>
  group_by(Gear, taxon, taxon_level) |>
  summarise(
    total_abundance = sum(abundance, na.rm = TRUE),
    total_biomass_kg = sum(biomass_kg, na.rm = TRUE),
    .groups = "drop"
  ) |>
  filter(
    total_abundance > 0 | total_biomass_kg > 0
  )


# Create final table

taxa_per_gear_table <- taxa_per_gear |>
  mutate(
    gear_value = paste0(
      round(total_abundance),
      " (",
      round(total_biomass_kg, 2),
      " kg)"
    )
  ) |>
  select(
    taxon,
    taxon_level,
    Gear,
    gear_value
  ) |>
  pivot_wider(
    names_from = Gear,
    values_from = gear_value,
    values_fill = "Not observed"
  ) |>
  arrange(taxon_level, taxon)

taxa_per_gear_table

#Save
write_csv(
  taxa_per_gear_table,
  "outputs/descriptive_results_visualization/taxa_per_gear_abundance_biomass.csv"
)

# Length distributions with bin annotations


# Prepare data

plot_data <- individual_analysis |>
  filter(!is.na(length_cm)) |>
  mutate(
    Gear = factor(
      Gear,
      levels = c("BRUV", "Trammel net", "Fyke net")
    )
  )


# Colours

gear_cols <- c(
  "BRUV" = "#8da0cb",
  "Trammel net" = "#fc8d62",
  "Fyke net" = "#66c2a5"
)


# x-axis limit

x_max <- ceiling(
  max(plot_data$length_cm, na.rm = TRUE) / 10
) * 10


# Length bin boundaries and labels

length_breaks <- c(
  0, 5, 15, 25, 35, 45, 55, Inf
)

length_bin_info <- tibble(
  xmin = c(0, 5, 15, 25, 35, 45, 55),
  xmax = c(5, 15, 25, 35, 45, 55, Inf),
  bin_label = c(
    "<5 cm",
    "5–15 cm",
    "15–25 cm",
    "25–35 cm",
    "35–45 cm",
    "45–55 cm",
    ">55 cm"
  )
)


# Plotting function

make_hist_plot_with_bins <- function(df, plot_title) {
  
  # Assign length bins
  
  df_binned <- df |>
    mutate(
      length_bin = cut(
        length_cm,
        breaks = length_breaks,
        labels = length_bin_info$bin_label,
        right = FALSE,
        include.lowest = TRUE
      )
    )
  
  
  # Maximum histogram count per gear
  
  hist_max <- df_binned |>
    mutate(
      one_cm_bin = floor(length_cm)
    ) |>
    count(
      Gear,
      one_cm_bin,
      name = "hist_count"
    ) |>
    group_by(Gear) |>
    summarise(
      ymax = max(hist_count, na.rm = TRUE),
      .groups = "drop"
    )
  
  
  # Count and percentage per length class
  
  bin_labels <- df_binned |>
    count(
      Gear,
      length_bin,
      name = "count"
    ) |>
    filter(count > 0) |>
    group_by(Gear) |>
    mutate(
      percent = count / sum(count) * 100
    ) |>
    ungroup() |>
    left_join(
      length_bin_info,
      by = c("length_bin" = "bin_label")
    ) |>
    left_join(
      hist_max,
      by = "Gear"
    ) |>
    mutate(
      xmid = case_when(
        is.infinite(xmax) ~ 55 + (x_max - 55) * 0.25,
        TRUE ~ (xmin + xmax) / 2
      ),
      xmid = if_else(
        length_bin == "<5 cm",
        xmid - 2,
        xmid
      ),
      y = ymax * 1.12,
      label = paste0(
        count,
        "\n(",
        round(percent),
        "%)"
      )
    )
  
  
  # Range and median per gear
  
  panel_stats <- df_binned |>
    group_by(Gear) |>
    summarise(
      min_length = min(length_cm, na.rm = TRUE),
      max_length = max(length_cm, na.rm = TRUE),
      median_length = median(length_cm, na.rm = TRUE),
      .groups = "drop"
    ) |>
    left_join(
      hist_max,
      by = "Gear"
    ) |>
    mutate(
      label = paste0(
        "Range: ",
        round(min_length, 1),
        "–",
        round(max_length, 1),
        " cm",
        "\nMedian: ",
        round(median_length, 1),
        " cm"
      ),
      x = x_max,
      y = ymax * 1.38
    )
  
  
  # Plot
  
  ggplot(
    df_binned,
    aes(x = length_cm)
  ) +
    geom_histogram(
      aes(fill = Gear),
      binwidth = 1,
      boundary = 0,
      color = NA,
      linewidth = 0.2
    ) +
    geom_density(
      aes(y = after_stat(count)),
      colour = "black",
      linewidth = 0.5,
      adjust = 1.2
    ) +
    geom_vline(
      xintercept = c(5, 15, 25, 35, 45, 55),
      linetype = "dashed",
      linewidth = 0.3,
      colour = "grey35"
    ) +
    geom_text(
      data = bin_labels,
      aes(
        x = xmid,
        y = y,
        label = label
      ),
      inherit.aes = FALSE,
      size = 4.2,
      lineheight = 0.85
    ) +
    geom_text(
      data = panel_stats,
      aes(
        x = x,
        y = y,
        label = label
      ),
      inherit.aes = FALSE,
      hjust = 1,
      vjust = 1,
      size = 4.5,
      lineheight = 0.9
    ) +
    facet_wrap(
      ~ Gear,
      ncol = 1,
      scales = "free_y",
      strip.position = "right"
    ) +
    scale_fill_manual(
      values = gear_cols
    ) +
    scale_x_continuous(
      limits = c(0, x_max),
      breaks = seq(0, x_max, by = 10)
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.01))
    ) +
    labs(
      title = plot_title,
      x = "Length (cm)",
      y = "Count"
    ) +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = 12
      ),
      axis.title.x = element_text(
        color = "black",
        size = 13
      ),
      axis.title.y = element_text(
        color = "black",
        size = 13
      ),
      axis.text.x = element_text(
        color = "black",
        size = 10
      ),
      axis.text.y = element_text(
        color = "black",
        size = 10
      ),
      panel.spacing = grid::unit(
        0.7,
        "lines"
      ),
      plot.margin = margin(
        8, 8, 8, 8
      )
    )
}


# Total catch and focal species

plot_total <- plot_data

plot_gm <- plot_data |>
  filter(
    taxon == "Gadus morhua"
  )

plot_pp <- plot_data |>
  filter(
    taxon == "Pollachius pollachius"
  )

plot_pv <- plot_data |>
  filter(
    taxon == "Pollachius virens"
  )


# Create plots

p1_bins <- make_hist_plot_with_bins(
  plot_total,
  "Total catch"
)

p2_bins <- make_hist_plot_with_bins(
  plot_gm,
  expression(
    "Atlantic cod (" *
      italic("Gadus morhua") *
      ")"
  )
)

p3_bins <- make_hist_plot_with_bins(
  plot_pp,
  expression(
    "Pollock (" *
      italic("Pollachius pollachius") *
      ")"
  )
)

p4_bins <- make_hist_plot_with_bins(
  plot_pv,
  expression(
    "Saithe (" *
      italic("Pollachius virens") *
      ")"
  )
)


# Combine 

length_histograms <- (
  p1_bins + p2_bins
) / (
  p3_bins + p4_bins
)

length_histograms


# Save 

ggsave(
  filename = "outputs/descriptive_results_visualization/length_histograms_with_bin_annotations.png",
  plot = length_histograms,
  width = 13,
  height = 9.5,
  dpi = 300,
  bg = "white"
)






###Habitat and BRUV data
#Make plot of habitat categories
station_habitat_counts <- station_analysis |>
  filter(Gear == "BRUV") |>
  mutate(
    vegetation_station = trimws(as.character(vegetation_station)),
    substrate_station = trimws(as.character(substrate_station)),
    vegetation_station = if_else(
      is.na(vegetation_station) | vegetation_station == "",
      "No vegetation",
      vegetation_station
    ),
    substrate_station = if_else(
      is.na(substrate_station) | substrate_station == "",
      "Unknown substrate",
      substrate_station
    )
  ) |>
  select(
    vegetation_station,
    substrate_station
  ) |>
  pivot_longer(
    cols = everything(),
    names_to = "habitat_component",
    values_to = "habitat_category"
  ) |>
  mutate(
    habitat_component = recode(
      habitat_component,
      "vegetation_station" = "Vegetation",
      "substrate_station" = "Substrate"
    )
  ) |>
  count(
    habitat_component,
    habitat_category,
    name = "station_count"
  ) |>
  group_by(habitat_component) |>
  arrange(
    desc(station_count),
    .by_group = TRUE
  ) |>
  mutate(
    habitat_category = factor(
      habitat_category,
      levels = rev(unique(habitat_category))
    )
  ) |>
  ungroup()


# Colours

habitat_cols_academic <- c(
  "Kelp" = "#1B7837",
  "Low/mid profile vegetation" = "#8CC665",
  "No vegetation" = "#D8C7A3",
  "Unknown substrate" = "#BDBDBD",
  "Boulder/Cobble" = "#9C6B1E",
  "Sand/gravel" = "#D8A300",
  "Bedrock" = "#4D4D4D"
)


# Plot

habitat_lollipop <- ggplot(
  station_habitat_counts,
  aes(
    x = station_count,
    y = habitat_category
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend = station_count,
      y = habitat_category,
      yend = habitat_category
    ),
    colour = "grey70",
    linewidth = 0.8
  ) +
  geom_point(
    aes(fill = habitat_category),
    shape = 21,
    size = 5,
    colour = "black",
    stroke = 0.35
  ) +
  geom_text(
    aes(label = station_count),
    hjust = -0.6,
    size = 4,
    colour = "black"
  ) +
  facet_wrap(
    ~ habitat_component,
    scales = "free_y",
    nrow = 1
  ) +
  scale_fill_manual(
    values = habitat_cols_academic
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.22))
  ) +
  labs(
    x = "Number of BRUV stations",
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12,
      colour = "black"
    ),
    axis.title.x = element_text(
      size = 12,
      colour = "black",
      margin = margin(t = 8)
    ),
    axis.text.x = element_text(
      size = 10,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = 11,
      colour = "black"
    ),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(
      colour = "grey90",
      linewidth = 0.3
    ),
    panel.grid.minor.x = element_blank(),
    panel.spacing = grid::unit(2.2, "lines"),
    plot.margin = margin(8, 25, 8, 8),
    plot.background = element_rect(
      fill = "white",
      colour = "grey70",
      linewidth = 0.6
    )
  )

habitat_lollipop


# Save plot

ggsave(
  "outputs/descriptive_results_visualization/habitat_lollipop.png",
  habitat_lollipop,
  width = 9,
  height = 4.8,
  dpi = 300,
  bg = "white"
)
