library(dplyr)
library(ggplot2)
library(sf)
library(countrycode)
library(rnaturalearth)
library(scales)
library(tidyr)
library(viridisLite)

setwd("C:/Users/skyun/Desktop/Research-Michelmore/01.Bremia_genotypeXphenotype/Publication/01.Final_data_list")

# -----------------------------
# Input file
# -----------------------------

metadata_file <- "00.isolate_metadata.txt"

# -----------------------------
# Load metadata
# -----------------------------

meta <- read.delim(metadata_file, stringsAsFactors = FALSE)

# -----------------------------
# World map: isolate counts by country
# -----------------------------

country_counts <- meta %>%
  filter(!is.na(Country), Country != "") %>%
  mutate(
    iso3 = countrycode(
      Country,
      origin = "country.name",
      destination = "iso3c"
    )
  ) %>%
  filter(!is.na(iso3)) %>%
  count(iso3, name = "n_isolates")

world_counts <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(name != "Antarctica") %>%
  left_join(country_counts, by = c("iso_a3" = "iso3")) %>%
  mutate(
    plot_count = case_when(
      is.na(n_isolates) ~ NA_real_,
      n_isolates > 20 ~ 21,
      TRUE ~ as.numeric(n_isolates)
    )
  )

# Colors for isolate-count bins:
# 1–20 use viridis; >20 is black.
isolate_colors <- c(
  rev(viridisLite::viridis(20, option = "viridis")),
  "black"
)

p_world <- ggplot() +
  geom_sf(
    data = world_counts,
    fill = "grey90",
    color = "grey70",
    linewidth = 0.15
  ) +
  geom_sf(
    data = filter(world_counts, !is.na(plot_count)),
    aes(fill = plot_count),
    color = "grey20",
    linewidth = 0.55
  ) +
  scale_fill_gradientn(
    colours = isolate_colors,
    values = scales::rescale(c(1:20, 21)),
    breaks = c(1, 5, 10, 15, 20, 21),
    labels = c("1", "5", "10", "15", "20", ">20"),
    limits = c(1, 21),
    na.value = "grey90",
    name = "Number of isolates"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank()
  )

print(p_world)

# -----------------------------
# Helper functions for collection-year plots
# -----------------------------

make_5yr_bins <- function(start_year = 1960, end_year = 2025) {
  paste0(
    seq(start_year, end_year, by = 5),
    "-",
    seq(start_year + 4, end_year + 4, by = 5)
  )
}

add_5yr_period <- function(data, year_col = Year, start_year = 1960) {
  data %>%
    mutate(
      period_5yr = case_when(
        is.na({{ year_col }}) ~ "Unknown",
        {{ year_col }} < start_year ~ paste0("<", start_year),
        TRUE ~ paste0(
          start_year + 5 * floor(({{ year_col }} - start_year) / 5),
          "-",
          start_year + 5 * floor(({{ year_col }} - start_year) / 5) + 4
        )
      )
    )
}

plot_collection_periods <- function(data, title, y_max = 35,
                                    start_year = 1960, end_year = 2025) {
  all_bins <- make_5yr_bins(start_year, end_year)
  period_levels <- c(paste0("<", start_year), all_bins, "Unknown")
  
  period_counts <- data %>%
    add_5yr_period(start_year = start_year) %>%
    count(period_5yr) %>%
    complete(period_5yr = period_levels, fill = list(n = 0)) %>%
    mutate(period_5yr = factor(period_5yr, levels = period_levels))
  
  ggplot(period_counts, aes(x = period_5yr, y = n)) +
    geom_col(fill = "#3F4788") +
    geom_text(aes(label = n), vjust = -0.3, size = 3) +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_minimal(base_size = 12) +
    labs(
      x = "Collection period (5-year bins)",
      y = "Number of isolates",
      title = title
    ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# -----------------------------
# Collection-year plots
# -----------------------------

latam_meta <- meta %>%
  filter(Country %in% c("Brazil", "Mexico", "Chile"))

p_latam <- plot_collection_periods(
  latam_meta,
  title = "Brazil, Mexico, and Chile isolate collection over time"
)

print(p_latam)

europe_meta <- meta %>%
  filter(Continent == "Europe")

p_europe <- plot_collection_periods(
  europe_meta,
  title = "Europe isolate collection over time"
)

print(p_europe)
