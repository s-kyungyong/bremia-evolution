################################################################################
# visualize_metadata_USA.R
#
# A script used to visualize data associated with US isolates
################################################################################

library(dplyr)
library(ggplot2)
library(maps)
library(stringr)
library(tigris)
library(sf)
library(tidyr)

# -----------------------------
# Input file
# -----------------------------

metadata_file <- "genotype_metadata.txt"

# -----------------------------
# Load metadata
# -----------------------------

meta <- read.delim(metadata_file, stringsAsFactors = FALSE)

usa_names <- c("United States")

us_meta <- meta %>%
  filter(Country %in% usa_names)

# -----------------------------
# Clean state and county names
# -----------------------------

clean_state <- function(state) {
  state <- state %>%
    str_trim() %>%
    str_replace_all("\\.", "")
  
  case_when(
    state %in% c("CA", "Calif", "California") ~ "California",
    state %in% c("AZ", "Arizona") ~ "Arizona",
    state %in% c("MA", "Massachusetts") ~ "Massachusetts",
    is.na(state) | state == "" ~ "Unknown",
    TRUE ~ state
  )
}

clean_state_abbrev <- function(state) {
  state <- state %>%
    str_trim() %>%
    str_replace_all("\\.", "")
  
  case_when(
    state %in% c("CA", "Calif", "California") ~ "CA",
    state %in% c("AZ", "Arizona") ~ "AZ",
    state %in% c("MA", "Massachusetts") ~ "MA",
    TRUE ~ NA_character_
  )
}

clean_county <- function(county) {
  county %>%
    str_trim() %>%
    str_replace_all("\\.", "") %>%
    str_replace_all(regex(" County$", ignore_case = TRUE), "") %>%
    str_to_title()
}

us_meta <- us_meta %>%
  mutate(
    state_clean = clean_state(State),
    state_abbrev = clean_state_abbrev(State),
    county_clean = clean_county(County)
  )

# -----------------------------
# State-level USA map
# -----------------------------

state_counts <- us_meta %>%
  filter(!is.na(state_clean), state_clean != "Unknown") %>%
  mutate(state_clean = str_to_lower(state_clean)) %>%
  count(state_clean, name = "n_isolates")

us_map_counts <- map_data("state") %>%
  left_join(state_counts, by = c("region" = "state_clean")) %>%
  mutate(
    plot_count = if_else(is.na(n_isolates) | n_isolates == 0, NA_real_, as.numeric(n_isolates))
  )

p_state <- ggplot(us_map_counts, aes(x = long, y = lat, group = group)) +
  geom_polygon(
    aes(fill = plot_count),
    color = "white",
    linewidth = 0.2
  ) +
  coord_fixed(1.3) +
  scale_fill_gradientn(
    colours = c("#EBEBBC", "#fed976", "#fd8d3c", "#bd0026"),
    trans = "log1p",
    na.value = "#f0f0f0",
    name = "Number of isolates"
  ) +
  theme_void() +
  labs(
    title = "State-level distribution of USA isolates"
  )

print(p_state)

ggsave(
  filename = "us_state_isolate_map.pdf",
  plot = p_state,
  width = 10,
  height = 6
)

# -----------------------------
# County-level map for California and Arizona
# -----------------------------

county_counts <- us_meta %>%
  filter(state_abbrev %in% c("CA", "AZ")) %>%
  filter(!is.na(county_clean), county_clean != "") %>%
  count(state_abbrev, county_clean, name = "n_isolates")

county_map <- bind_rows(
  counties(state = "CA", cb = TRUE, class = "sf"),
  counties(state = "AZ", cb = TRUE, class = "sf")
) %>%
  st_transform(4326) %>%
  mutate(
    state_abbrev = recode(STATEFP, `04` = "AZ", `06` = "CA"),
    county_clean = NAME
  ) %>%
  left_join(county_counts, by = c("state_abbrev", "county_clean")) %>%
  mutate(
    n_isolates = replace_na(n_isolates, 0),
    isolate_bin = case_when(
      n_isolates == 0 ~ "0",
      n_isolates <= 4 ~ "1–4",
      n_isolates <= 7 ~ "5–7",
      n_isolates == 11 ~ "11",
      n_isolates == 19 ~ "19",
      n_isolates == 35 ~ "35"
    ),
    isolate_bin = factor(
      isolate_bin,
      levels = c("0", "1–4", "5–7", "11", "19", "35")
    )
  )

county_colors <- c(
  "0"   = "#f0f0f0",
  "1–4" = "#FFFFB2",
  "5–7" = "#FECC5C",
  "11"  = "#FD8D3C",
  "19"  = "#F03B20",
  "35"  = "#BD0026"
)

state_boundaries <- states(cb = TRUE, class = "sf") %>%
  filter(STUSPS %in% c("CA", "AZ")) %>%
  st_transform(4326)

p_county <- ggplot(county_map) +
  geom_sf(aes(fill = isolate_bin), color = "white", linewidth = 0.2) +
  geom_sf(
    data = state_boundaries,
    fill = NA,
    color = "black",
    linewidth = 0.15
  ) +
  scale_fill_manual(
    values = county_colors,
    breaks = c("0", "1–4", "5–7", "11", "19", "35"),
    drop = FALSE,
    name = "Isolates per county"
  ) +
  coord_sf(xlim = c(-125, -108), ylim = c(31, 42)) +
  theme_void(base_size = 12) +
  labs(
    title = "County-level distribution of isolates in California and Arizona"
  )

print(p_county)


# -----------------------------
# Collection years: 5-year bins (USA)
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
#    geom_text(aes(label = n), vjust = -0.3, size = 3) +
    coord_cartesian(ylim = c(0, 40)) +
    theme_minimal(base_size = 12) +
    labs(
      x = "Collection period (5-year bins)",
      y = "Number of isolates",
      title = title
    ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

p_us_years <- plot_collection_periods(
  us_meta,
  title = "USA isolate collection over time"
)

print(p_us_years)


# -----------------------------
# Collection years: 5-year bins (North America)
# -----------------------------
north_america_meta <- meta %>%
  filter(Continent == "North America")


p_north_america_years <- plot_collection_periods(
  north_america_meta,
  title = "North America isolate collection over time"
)

print(p_us_years)
