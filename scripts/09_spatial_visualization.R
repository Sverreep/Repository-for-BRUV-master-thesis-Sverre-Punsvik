# 09_spatial_visualization.R

library(dplyr)
library(sf)
library(ggplot2)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggspatial)
library(grid)


# Load data

station_analysis <- readRDS(
  "data_interim/station_analysis.rds"
)

dir.create(
  "outputs/spatial_visualization",
  recursive = TRUE,
  showWarnings = FALSE
)



# Study area map 

# Create spatial station points

stations_sf <- station_analysis |>
  filter(
    !is.na(lon),
    !is.na(lat)
  ) |>
  st_as_sf(
    coords = c("lon", "lat"),
    crs = 4326
  )


# Create site centroids

site_centroids <- stations_sf |>
  group_by(Site, Year) |>
  summarise(
    geometry = st_combine(geometry),
    .groups = "drop"
  ) |>
  st_centroid()


site_centroids <- st_transform(
  site_centroids,
  4326
)


mean_lon <- mean(
  st_coordinates(site_centroids)[, 1],
  na.rm = TRUE
)

utm_zone <- floor((mean_lon + 180) / 6) + 1
crs_map <- 32600 + utm_zone


sites_proj <- st_transform(
  site_centroids,
  crs_map
)

# Land polygons
land <- ne_countries(
  scale = "large",
  returnclass = "sf"
) |>
  st_transform(crs_map) |>
  st_make_valid()

# Study area extent with paddingl
bb <- st_bbox(sites_proj)

pad <- 35000
xmin <- bb["xmin"] - pad
xmax <- bb["xmax"] + pad
ymin <- bb["ymin"] - pad
ymax <- bb["ymax"] + pad


# Build map
study_area_map <- ggplot() +
  theme_void() +
  theme(
    panel.background = element_rect(
      fill = "#dbe9f4",
      colour = NA
    ),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  ) +
  geom_sf(
    data = land,
    fill = "grey94",
    color = "grey45",
    linewidth = 0.25
  ) +
  geom_sf(
    data = sites_proj,
    aes(color = factor(Year)),
    size = 2.8,
    alpha = 0.95
  ) +
  coord_sf(
    xlim = c(xmin, xmax),
    ylim = c(ymin, ymax),
    expand = FALSE,
    crs = st_crs(crs_map),
    datum = st_crs(4326),
    label_axes = list(
      bottom = "E",
      left = "N"
    )
  ) +
  scale_color_manual(
    values = c(
      "2024" = "#6A3D9A",
      "2025" = "#FDB863"
    ),
    name = "Survey year",
    guide = guide_legend(
      override.aes = list(
        shape = 16,
        size = 3.5,
        alpha = 1
      )
    )
  ) +
  annotation_scale(
    location = "bl",
    width_hint = 0.25,
    bar_cols = c("black", "white"),
    line_width = 0.7,
    text_cex = 0.7,
    height = unit(0.10, "cm"),
    pad_x = unit(0.35, "cm"),
    pad_y = unit(0.35, "cm")
  ) +
  annotation_north_arrow(
    location = "tl",
    which_north = "grid",
    style = north_arrow_nautical,
    height = unit(1.3, "cm"),
    width = unit(1.3, "cm"),
    pad_x = unit(0.35, "cm"),
    pad_y = unit(0.35, "cm")
  ) +
  theme(
    legend.position = "none",
    panel.grid.major = element_line(
      colour = "grey70",
      linewidth = 0.25,
      linetype = "dashed"
    ),
    axis.text = element_text(
      size = 9,
      colour = "grey30"
    ),
    axis.ticks = element_line(
      colour = "grey50"
    ),
    axis.title = element_blank()
  )

study_area_map


# Save map
ggsave(
  filename = "outputs/spatial_visualization/study_area_map.png",
  plot = study_area_map,
  width = 8,
  height = 6,
  dpi = 400,
  bg = "white"
)
