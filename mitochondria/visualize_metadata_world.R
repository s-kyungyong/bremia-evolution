################################################################################
# visualize_metadata_USA.R
#
# A script used to visualize data associated with global isolates
################################################################################

library(dplyr)
library(ggplot2)
library(sf)
library(countrycode)
library(rnaturalearth)
library(scales)
library(tidyr)
library(viridisLite)

# -----------------------------
# Input file
# -----------------------------

metadata_file <- "genotype_metadata.txt"

# -----------------------------
# Load metadata
# -----------------------------

meta <- read.delim(metadata_file, stringsAsFactors = FALSE)

# -----------------------------
# World map: isolate counts by country
# -----------------------------

observed_counts <- c("1", "2", "3", "5", "7", "15", "21", "24", "106")

country_counts <- meta %>%
  filter(!is.na(Country), Country != "") %>%
  mutate(
    iso3 = countrycode(
      Country,
      origin = "country.name",
      destination = "iso3c"
    )
  ) %>%
  count(iso3, name = "n_isolates")

world_counts <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(name != "Antarctica") %>%
  left_join(country_counts, by = c("adm0_a3" = "iso3")) %>%
  mutate(
    count_bin = case_when(
      is.na(n_isolates) ~ NA_character_,
      TRUE ~ as.character(n_isolates)
    ),
    count_bin = factor(count_bin, levels = observed_counts)
  )

isolate_colors <- setNames(
  viridisLite::viridis(
    length(observed_counts),
    option = "viridis",
    direction = -1
  ),
  observed_counts
)

p_world <- ggplot() +
  geom_sf(
    data = world_counts,
    fill = "grey90",
    color = "grey70",
    linewidth = 0.15
  ) +
  geom_sf(
    data = filter(world_counts, !is.na(count_bin)),
    aes(fill = count_bin),
    color = "grey20",
    linewidth = 0.15
  ) +
  scale_fill_manual(
    values = isolate_colors,
    breaks = observed_counts,
    drop = FALSE,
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

add_5yr_period <- function(data, year_col = Year.listed, start_year = 1960) {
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
 #   geom_text(aes(label = n), vjust = -0.3, size = 3) +
    coord_cartesian(ylim = c(0, 40)) +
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
  filter(Continent == "South America")

p_latam <- plot_collection_periods(
  latam_meta,
  title = "South America isolate collection over time"
)

print(p_latam)

europe_meta <- meta %>%
  filter(Continent == "Europe")

p_europe <- plot_collection_periods(
  europe_meta,
  title = "Europe isolate collection over time"
)

print(p_europe)
