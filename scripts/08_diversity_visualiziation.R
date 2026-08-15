# 08_diversity_visualization.R
#
# Purpose: Create final result tables and visualizations for the 
# BRUV diversity models.
#
# Inputs:
#   outputs/univariate_analyses/model_shannon.rds
#   outputs/univariate_analyses/model_richness.rds
#   outputs/univariate_analyses/model_evenness.rds
#
# Outputs:
#   Combined diversity-model results table and figures.

library(dplyr)
library(stringr)
library(broom.mixed)
library(flextable)
library(officer)


# Load models

model_shannon <- readRDS(
  "outputs/univariate_analyses/model_shannon.rds"
)

model_richness <- readRDS(
  "outputs/univariate_analyses/model_richness.rds"
)

model_evenness <- readRDS(
  "outputs/univariate_analyses/model_evenness.rds"
)


dir.create(
  "outputs/diversity_visualization",
  recursive = TRUE,
  showWarnings = FALSE
)



# Diversity model results table

pretty_terms <- function(df) {
  
  df |>
    mutate(
      Predictor = term,
      
      Predictor = case_when(
        Predictor == "lat" ~ "Latitude",
        Predictor == "depth" ~ "Depth",
        Predictor == "relief" ~ "Relief",
        TRUE ~ Predictor
      ),
      
      Predictor = str_replace(
        Predictor,
        "^vegetation_station(.+)$",
        "Vegetation: \\1"
      ),
      
      Predictor = str_replace(
        Predictor,
        "^substrate_station(.+)$",
        "Substrate: \\1"
      ),
      
      Predictor = str_replace_all(
        Predictor,
        "\\.",
        " "
      ),
      
      Predictor = str_replace_all(
        Predictor,
        "_",
        " "
      ),
      
      Predictor = str_squish(Predictor)
    )
}


#Extract
tab_shannon <- tidy(
  model_shannon,
  effects = "fixed"
) |>
  filter(term != "(Intercept)") |>
  mutate(
    Response = "Shannon"
  )


tab_richness <- tidy(
  model_richness,
  effects = "fixed"
) |>
  filter(term != "(Intercept)") |>
  mutate(
    Response = "Richness"
  )


tab_evenness <- tidy(
  model_evenness,
  effects = "fixed"
) |>
  filter(term != "(Intercept)") |>
  mutate(
    Response = "Evenness (logit)"
  )



#Combin and format
diversity_results_table <- bind_rows(
  tab_shannon,
  tab_richness,
  tab_evenness
) |>
  pretty_terms() |>
  transmute(
    Response,
    Predictor,
    Estimate = estimate,
    SE = std.error,
    df,
    `t-value` = statistic,
    p_raw = p.value,
    sig = case_when(
      p_raw < 0.001 ~ "***",
      p_raw < 0.01 ~ "**",
      p_raw < 0.05 ~ "*",
      p_raw < 0.1 ~ "·",
      TRUE ~ ""
    )
  ) |>
  mutate(
    across(
      c(
        Estimate,
        SE,
        `t-value`
      ),
      ~ round(.x, 3)
    ),
    df = round(df, 1),
    `p-value` = case_when(
      p_raw < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p_raw)
    )
  ) |>
  select(
    Response,
    Predictor,
    Estimate,
    SE,
    df,
    `t-value`,
    `p-value`,
    sig
  ) |>
  arrange(
    Response,
    Predictor
  )

diversity_results_table

#Save 
write.csv(
  diversity_results_table,
  "outputs/diversity_visualization/diversity_model_results.csv",
  row.names = FALSE
)



# Format table

ft_diversity <- flextable(
  diversity_results_table
) |>
  theme_booktabs() |>
  align(
    j = 1:2,
    align = "left",
    part = "all"
  ) |>
  align(
    j = 3:ncol(diversity_results_table),
    align = "center",
    part = "all"
  ) |>
  bold(
    part = "header"
  ) |>
  bold(
    i = ~ sig != "",
    bold = TRUE
  )

thin <- fp_border(
  color = "black",
  width = 0.5
)

ft_diversity <- ft_diversity |>
  border_outer(
    border = thin
  ) |>
  border_inner_h(
    border = thin
  ) |>
  border_inner_v(
    border = thin
  )


#Separators
group_breaks <- which(
  diversity_results_table$Response[-1] !=
    diversity_results_table$Response[
      -nrow(diversity_results_table)
    ]
)

if (length(group_breaks) > 0) {
  
  ft_diversity <- hline(
    ft_diversity,
    i = group_breaks,
    border = fp_border(
      color = "black",
      width = 1.5
    ),
    part = "body"
  )
}

ft_diversity <- ft_diversity |>
  hline(
    i = 1,
    border = fp_border(
      width = 1.2
    ),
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


ft_diversity

save_as_image(
  ft_diversity,
  path = "outputs/diversity_visualization/diversity_model_results.png"
)





