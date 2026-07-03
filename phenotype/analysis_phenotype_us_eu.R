################################################################################
# analysis_phenotype_us_eu.R
#
# Phenotype analysis of Bremia lactucae isolates from the USA and Europe.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(stringr)
  library(forcats)
  library(cluster)
  library(Rtsne)
  library(sf)
  library(tigris)
  library(rnaturalearth)
  library(rnaturalearthdata)
  library(viridis)
  library(plotly)
  library(htmlwidgets)
  library(htmltools)
})

options(tigris_use_cache = TRUE)

################################################################################
# Input
################################################################################

input_file <- "Phenotype_metadata.txt"

data <- read.csv(
  file = input_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

names(data) <- make.names(names(data))

score_map <- c("-" = 0, "(-)" = 1, "%" = 2, "(+)" = 3, "+" = 4)
valid_states <- names(score_map)

pheno_cols <- 8:94
meta_cols  <- c(1:7, 95:103)

pheno_raw <- data[, pheno_cols, drop = FALSE]
metadata  <- data[, meta_cols, drop = FALSE]

rownames(metadata) <- data$Unique.ID

metadata <- metadata %>%
  mutate(
    isolate_id = rownames(.),
    region = case_when(
      Country == "United States" ~ "USA",
      Continent == "Europe" ~ "Europe",
      TRUE ~ NA_character_
    )
  )

################################################################################
# QC and phenotype conversion
################################################################################

observed_states_raw <- sort(unique(na.omit(as.character(as.matrix(pheno_raw)))))
print(observed_states_raw)

pheno_mat <- as.matrix(pheno_raw)
pheno_mat[!pheno_mat %in% valid_states] <- NA

observed_states_clean <- sort(unique(na.omit(as.character(pheno_mat))))
print(observed_states_clean)

numeric_data <- matrix(
  score_map[as.character(pheno_mat)],
  nrow = nrow(pheno_mat),
  ncol = ncol(pheno_mat),
  dimnames = dimnames(pheno_mat)
)

storage.mode(numeric_data) <- "numeric"
rownames(numeric_data) <- data$Unique.ID

################################################################################
# Continent counts
################################################################################

continent_counts <- metadata %>%
  filter(!is.na(Continent), Continent != "") %>%
  count(Continent) %>%
  mutate(Continent = fct_reorder(Continent, n))

p_continent_counts <- ggplot(continent_counts, aes(x = n, y = Continent)) +
  geom_col(fill = "grey45", alpha = 0.65, width = 0.65) +
  theme_classic(base_size = 7) +
  labs(x = "No. isolates", y = NULL)

print(p_continent_counts)

################################################################################
# Maps
################################################################################

plot_ca_az_county_frequency <- function(metadata) {
  
  county_freq <- metadata %>%
    filter(Country == "United States") %>%
    filter(State %in% c("CA", "AZ")) %>%
    filter(!is.na(County), County != "") %>%
    group_by(State, County) %>%
    summarise(n_total = n(), .groups = "drop") %>%
    mutate(freq = n_total / sum(n_total))
  
  county_map <- bind_rows(
    counties(state = "CA", cb = TRUE, class = "sf"),
    counties(state = "AZ", cb = TRUE, class = "sf")
  ) %>%
    st_transform(4326) %>%
    mutate(
      State = recode(STATEFP, `04` = "AZ", `06` = "CA"),
      County = NAME
    ) %>%
    left_join(county_freq, by = c("State", "County")) %>%
    mutate(
      n_total = replace_na(n_total, 0),
      freq = replace_na(freq, 0)
    )
  
  state_boundaries <- states(cb = TRUE, class = "sf") %>%
    filter(STUSPS %in% c("CA", "AZ")) %>%
    st_transform(4326)
  
  ggplot(county_map) +
    geom_sf(aes(fill = freq), color = "grey80", linewidth = 0.2, alpha = 0.85) +
    geom_sf(data = state_boundaries, fill = NA, color = "black", linewidth = 0.15) +
    scale_fill_viridis_c(
      option = "viridis",
      direction = -1,
      limits = c(1e-12, 0.50),
      name = "Frequency"
    ) +
    coord_sf(xlim = c(-125, -108), ylim = c(31, 42)) +
    theme_void() +
    labs(title = "County-level isolate frequency in California and Arizona")
}

plot_europe_country_frequency <- function(metadata) {
  
  country_freq <- metadata %>%
    filter(Continent == "Europe", Country != "Turkey") %>%
    filter(!is.na(Country), Country != "") %>%
    group_by(Country) %>%
    summarise(n_total = n(), .groups = "drop") %>%
    mutate(
      freq = n_total / sum(n_total),
      Country_map = recode(Country, "Czech Republic" = "Czechia", .default = Country)
    )
  
  europe_map <- ne_countries(
    continent = "Europe",
    scale = "medium",
    returnclass = "sf"
  ) %>%
    left_join(country_freq, by = c("name" = "Country_map")) %>%
    mutate(
      n_total = replace_na(n_total, 0),
      freq = replace_na(freq, 0)
    )
  
  ggplot(europe_map) +
    geom_sf(aes(fill = freq), color = "grey80", linewidth = 0.2, alpha = 0.85) +
    scale_fill_viridis_c(
      option = "viridis",
      direction = -1,
      limits = c(1e-12, 0.36),
      name = "Frequency"
    ) +
    coord_sf(xlim = c(-12, 35), ylim = c(35, 72)) +
    theme_void() +
    labs(title = "Country-level isolate frequency in Europe")
}

p_county <- plot_ca_az_county_frequency(metadata)
print(p_county)

p_europe_map <- plot_europe_country_frequency(metadata)
print(p_europe_map)

################################################################################
# Temporal collection distributions
################################################################################

make_5yr_bins <- function(start_year = 1960, end_year = 2025) {
  paste0(
    seq(start_year, end_year, by = 5),
    "-",
    seq(start_year + 4, end_year + 4, by = 5)
  )
}

add_5yr_period <- function(df, year_col = Year.listed, start_year = 1960) {
  df %>%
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

plot_collection_periods <- function(df, title, y_max = NULL,
                                    start_year = 1960, end_year = 2025) {
  
  all_bins <- make_5yr_bins(start_year, end_year)
  period_levels <- c(paste0("<", start_year), all_bins, "Unknown")
  
  period_counts <- df %>%
    add_5yr_period(year_col = Year.listed, start_year = start_year) %>%
    count(period_5yr) %>%
    complete(period_5yr = period_levels, fill = list(n = 0)) %>%
    mutate(period_5yr = factor(period_5yr, levels = period_levels))
  
  p <- ggplot(period_counts, aes(x = period_5yr, y = n)) +
    geom_col(fill = "#3F4788") +
    theme_minimal(base_size = 12) +
    labs(x = "Collection period", y = "Number of isolates", title = title) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  if (!is.null(y_max)) {
    p <- p + coord_cartesian(ylim = c(0, y_max))
  }
  
  p
}

usa_meta <- metadata %>% filter(region == "USA")
europe_meta <- metadata %>% filter(region == "Europe")

p_usa_years <- plot_collection_periods(
  usa_meta,
  title = "USA isolate collection over time",
  y_max = 750
)

p_europe_years <- plot_collection_periods(
  europe_meta,
  title = "European isolate collection over time",
  y_max = 2000
)

p_europe_years_1960_1990 <- plot_collection_periods(
  europe_meta,
  title = "European isolate collection over time, 1960–1990",
  y_max = 20,
  start_year = 1960,
  end_year = 1990
)

print(p_usa_years)
print(p_europe_years)
print(p_europe_years_1960_1990)

################################################################################
# Pathotype composition over time
################################################################################

classify_pathotype_by_year <- function(df, region_name, min_per_year = 20) {
  
  df <- df %>%
    filter(!is.na(Year.listed)) %>%
    filter(!is.na(Pathotype), Pathotype != "") %>%
    mutate(is_novel = str_detect(str_to_lower(Pathotype), "novel"))
  
  valid_years <- df %>%
    count(Year.listed, name = "year_n") %>%
    filter(year_n >= min_per_year)
  
  df <- df %>%
    semi_join(valid_years, by = "Year.listed")
  
  dominant_races <- df %>%
    filter(!is_novel) %>%
    count(Year.listed, Pathotype, name = "race_n") %>%
    group_by(Year.listed) %>%
    slice_max(race_n, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(Year.listed, dominant_pathotype = Pathotype)
  
  df %>%
    left_join(dominant_races, by = "Year.listed") %>%
    mutate(
      category = case_when(
        is_novel ~ "Novel",
        Pathotype == dominant_pathotype ~ "Dominant race",
        TRUE ~ "Minor races"
      ),
      region = region_name
    ) %>%
    count(region, Year.listed, category, name = "n") %>%
    group_by(region, Year.listed) %>%
    mutate(freq = n / sum(n)) %>%
    ungroup()
}

plot_pathotype_year <- function(df, title) {
  ggplot(df, aes(x = Year.listed, y = freq, fill = category)) +
    geom_col(width = 0.9, color = "white", linewidth = 0.15) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    scale_fill_manual(
      values = c(
        "Novel" = "#BD0026",
        "Dominant race" = "#3F4788",
        "Minor races" = "#BDBDBD"
      ),
      name = NULL
    ) +
    theme_minimal(base_size = 12) +
    labs(x = "Year", y = "Fraction of isolates", title = title) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right"
    )
}

usa_pathotype_year <- classify_pathotype_by_year(
  usa_meta,
  region_name = "USA",
  min_per_year = 20
)

europe_pathotype_year <- classify_pathotype_by_year(
  europe_meta,
  region_name = "Europe",
  min_per_year = 20
)

p_usa_pathotypes <- plot_pathotype_year(
  usa_pathotype_year,
  "USA pathotype composition over time"
)

p_europe_pathotypes <- plot_pathotype_year(
  europe_pathotype_year,
  "European pathotype composition over time"
)

print(p_usa_pathotypes)
print(p_europe_pathotypes)

################################################################################
# USA-Europe phenotype distance matrix
################################################################################

meta_all <- metadata %>%
  filter(region %in% c("USA", "Europe"))

ids_use <- intersect(meta_all$isolate_id, rownames(numeric_data))

X_all <- numeric_data[ids_use, , drop = FALSE]

meta_all <- meta_all %>%
  filter(isolate_id %in% ids_use)

meta_all <- meta_all[match(rownames(X_all), meta_all$isolate_id), , drop = FALSE]
rownames(meta_all) <- meta_all$isolate_id

obs <- !is.na(X_all)
shared_n <- obs %*% t(obs)
diag(shared_n) <- NA

median_shared <- apply(shared_n, 1, median, na.rm = TRUE)
keep_overlap <- median_shared >= 13

n_before_filtering <- nrow(X_all)

X_all <- X_all[keep_overlap, , drop = FALSE]
meta_all <- meta_all[rownames(X_all), , drop = FALSE]

D_all <- daisy(X_all, metric = "gower")
Dmat_all <- as.matrix(D_all)

obs <- !is.na(X_all)
shared_n <- obs %*% t(obs)

print(summary(as.vector(shared_n[upper.tri(shared_n)])))

hist(
  shared_n[upper.tri(shared_n)],
  breaks = 40,
  xlab = "Shared cultivars",
  main = ""
)

cat("Number of isolates before filtering:", n_before_filtering, "\n")
cat("Number of isolates retained:", nrow(X_all), "\n")
cat("Number of cultivars:", ncol(X_all), "\n")
print(table(meta_all$region))

################################################################################
# tSNE visualization: USA vs Europe
################################################################################

set.seed(1)

perp <- min(45, floor((nrow(Dmat_all) - 1) / 3))

tsne_all <- Rtsne(
  as.dist(Dmat_all),
  is_distance = TRUE,
  perplexity = perp,
  theta = 0.5,
  check_duplicates = FALSE
)$Y

tsne_all_df <- data.frame(
  tSNE1 = tsne_all[, 1],
  tSNE2 = tsne_all[, 2],
  ID = rownames(Dmat_all),
  meta_all,
  check.names = FALSE
)

p_tsne_region <- ggplot(tsne_all_df, aes(tSNE1, tSNE2, color = region)) +
  geom_point(size = 1.5, alpha = 0.8) +
  scale_color_manual(
    values = c("USA" = "#3F4788", "Europe" = "#BD0026")
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = "tSNE1",
    y = "tSNE2",
    color = NULL,
    title = "Phenotype-based tSNE of USA and European isolates"
  )

print(p_tsne_region)


################################################################################
# interactive tSNE visualization: USA vs Europe
################################################################################

tsne_all_df$hover_text <- paste0(
  "ID: ", tsne_all_df$ID,
  "<br>Region: ", tsne_all_df$region,
  "<br>Country: ", tsne_all_df$Country,
  "<br>State: ", tsne_all_df$State,
  "<br>County: ", tsne_all_df$County,
  "<br>Year listed: ", tsne_all_df$Year.listed,
  "<br>Mating type: ", tsne_all_df$Mating.type,
  "<br>Pathotype: ", tsne_all_df$Pathotype
)

p_tsne_interactive <- plot_ly(
  data = tsne_all_df,
  x = ~tSNE1,
  y = ~tSNE2,
  color = ~region,
  colors = c("USA" = "#3F4788", "Europe" = "#BD0026"),
  type = "scatter",
  mode = "markers",
  text = ~hover_text,
  customdata = ~ID,
  hoverinfo = "text",
  marker = list(size = 6, opacity = 0.8)
) %>%
  layout(
    title = "Phenotype-based tSNE of USA and European isolates",
    xaxis = list(title = "tSNE1"),
    yaxis = list(title = "tSNE2")
  )

search_box <- tags$div(
  style = "margin-bottom:10px; font-family:Arial;",
  tags$label("Search isolate ID: "),
  tags$input(
    id = "search_id",
    type = "text",
    placeholder = "e.g. C25E2860",
    style = "width:220px; padding:4px;"
  ),
  tags$button(
    "Highlight",
    onclick = "highlightPoint()",
    style = "margin-left:5px; padding:4px;"
  ),
  tags$span(id = "search_result", style = "margin-left:10px;")
)

p_tsne_interactive <- prependContent(p_tsne_interactive, search_box)

p_tsne_interactive <- onRender(
  p_tsne_interactive,
  "
  function(el, x) {
    window.highlightPoint = function() {
      var query = document.getElementById('search_id').value.trim();
      var result = document.getElementById('search_result');

      if (!query) {
        result.innerHTML = 'Type an isolate ID.';
        return;
      }

      var plot = document.getElementById(el.id);
      var found = false;

      for (var i = 0; i < plot.data.length; i++) {
        var ids = plot.data[i].customdata;
        if (!ids) continue;

        var sizes = new Array(ids.length).fill(6);
        var opacities = new Array(ids.length).fill(0.25);
        var lineWidths = new Array(ids.length).fill(0);

        for (var j = 0; j < ids.length; j++) {
          if (String(ids[j]).toLowerCase() === query.toLowerCase()) {
            sizes[j] = 18;
            opacities[j] = 1;
            lineWidths[j] = 3;
            found = true;

            Plotly.relayout(plot, {
              'xaxis.range': [plot.data[i].x[j] - 10, plot.data[i].x[j] + 10],
              'yaxis.range': [plot.data[i].y[j] - 10, plot.data[i].y[j] + 10]
            });
          }
        }

        Plotly.restyle(plot, {
          'marker.size': [sizes],
          'marker.opacity': [opacities],
          'marker.line.width': [lineWidths],
          'marker.line.color': ['black']
        }, [i]);
      }

      if (found) {
        result.innerHTML = 'Matched: ' + query;
      } else {
        result.innerHTML = 'No exact match found.';
      }
    }
  }
  "
)

saveWidget(
  p_tsne_interactive,
  file = "tsne_USA_Europe_interactive_search.html",
  selfcontained = TRUE
)

################################################################################
# Supplemental tSNE plots
################################################################################

# Make sure Year.listed is numeric
tsne_all_df <- tsne_all_df %>%
  mutate(
    Year.listed = as.numeric(Year.listed)
  )

################################################################################
# A. Europe, CA, AZ, MA
################################################################################

tsne_all_df <- tsne_all_df %>%
  mutate(
    region_state = case_when(
      region == "Europe" ~ "Europe",
      region == "USA" & State == "CA" ~ "CA",
      region == "USA" & State == "AZ" ~ "AZ",
      region == "USA" & State == "MA" ~ "MA",
      TRUE ~ "Other US"
    ),
    region_state = factor(
      region_state,
      levels = c("Europe", "CA", "AZ", "MA", "Other US")
    )
  )

p_tsne_region_state <- ggplot(
  tsne_all_df,
  aes(tSNE1, tSNE2, color = region_state)
) +
  geom_point(size = 1.5, alpha = 0.8) +
  scale_color_manual(
    values = c(
      "Europe" = "grey70",
      "CA" = "#3F4788",
      "AZ" = "#BD0026",
      "MA" = "#238B45",
      "Other US" = "grey30"
    )
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = "tSNE1",
    y = "tSNE2",
    color = NULL,
    title = "Phenotype-based tSNE: Europe and selected US states"
  )

print(p_tsne_region_state)

################################################################################
# B. France, Netherlands, Spain, Germany, Italy, other Europe, USA
################################################################################

tsne_all_df <- tsne_all_df %>%
  mutate(
    country_group = case_when(
      region == "USA" ~ "USA",
      Country == "France" ~ "France",
      Country == "Netherlands" ~ "Netherlands",
      Country == "Spain" ~ "Spain",
      Country == "Germany" ~ "Germany",
      Country == "Italy" ~ "Italy",
      region == "Europe" ~ "Other Europe",
      TRUE ~ NA_character_
    ),
    country_group = factor(
      country_group,
      levels = c(
        "France",
        "Netherlands",
        "Spain",
        "Germany",
        "Italy",
        "Other Europe",
        "USA"
      )
    )
  )

p_tsne_country_group <- ggplot(
  filter(tsne_all_df, !is.na(country_group)),
  aes(tSNE1, tSNE2, color = country_group)
) +
  geom_point(size = 1.5, alpha = 0.8) +
  scale_color_manual(
    values = c(
      "France" = "#1B9E77",
      "Netherlands" = "#D95F02",
      "Spain" = "#7570B3",
      "Germany" = "#E7298A",
      "Italy" = "#66A61E",
      "Other Europe" = "grey70",
      "USA" = "grey25"
    )
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = "tSNE1",
    y = "tSNE2",
    color = NULL,
    title = "Phenotype-based tSNE: European countries and USA"
  )

print(p_tsne_country_group)

################################################################################
# C. Europe colored by 5-year bins
################################################################################

tsne_all_df <- tsne_all_df %>%
  mutate(
    year_bin_eu = case_when(
      region != "Europe" ~ NA_character_,
      is.na(Year.listed) ~ "Unknown",
      Year.listed < 2000 ~ "Before 2000",
      Year.listed >= 2000 & Year.listed <= 2004 ~ "2000-2004",
      Year.listed >= 2005 & Year.listed <= 2009 ~ "2005-2009",
      Year.listed >= 2010 & Year.listed <= 2014 ~ "2010-2014",
      Year.listed >= 2015 & Year.listed <= 2019 ~ "2015-2019",
      Year.listed >= 2020 & Year.listed <= 2025 ~ "2020-2025",
      TRUE ~ "Other"
    ),
    year_bin_eu = factor(
      year_bin_eu,
      levels = c(
        "Before 2000",
        "2000-2004",
        "2005-2009",
        "2010-2014",
        "2015-2019",
        "2020-2025",
        "Unknown",
        "Other"
      )
    )
  )

p_tsne_eu_year <- ggplot() +
  geom_point(
    data = filter(tsne_all_df, region == "USA"),
    aes(tSNE1, tSNE2),
    color = "grey85",
    size = 1.2,
    alpha = 0.45
  ) +
  geom_point(
    data = filter(tsne_all_df, region == "Europe"),
    aes(tSNE1, tSNE2, color = year_bin_eu),
    size = 1.6,
    alpha = 0.85
  ) +
  scale_color_viridis_d(
    option = "plasma",
    direction = -1,
    na.value = "grey70"
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = "tSNE1",
    y = "tSNE2",
    color = "Collection period",
    title = "Phenotype-based tSNE: European isolates by collection period"
  )

print(p_tsne_eu_year)

################################################################################
# D. USA colored by 5-year bins
################################################################################

tsne_all_df <- tsne_all_df %>%
  mutate(
    year_bin_us = case_when(
      region != "USA" ~ NA_character_,
      is.na(Year.listed) ~ "Unknown",
      Year.listed < 1980 ~ "Before 1980",
      Year.listed >= 1980 & Year.listed <= 1984 ~ "1980-1984",
      Year.listed >= 1985 & Year.listed <= 1989 ~ "1985-1989",
      Year.listed >= 1990 & Year.listed <= 1994 ~ "1990-1994",
      Year.listed >= 1995 & Year.listed <= 1999 ~ "1995-1999",
      Year.listed >= 2000 & Year.listed <= 2004 ~ "2000-2004",
      Year.listed >= 2005 & Year.listed <= 2009 ~ "2005-2009",
      Year.listed >= 2010 & Year.listed <= 2014 ~ "2010-2014",
      Year.listed >= 2015 & Year.listed <= 2019 ~ "2015-2019",
      Year.listed >= 2020 & Year.listed <= 2025 ~ "2020-2025",
      TRUE ~ "Other"
    ),
    year_bin_us = factor(
      year_bin_us,
      levels = c(
        "Before 1980",
        "1980-1984",
        "1985-1989",
        "1990-1994",
        "1995-1999",
        "2000-2004",
        "2005-2009",
        "2010-2014",
        "2015-2019",
        "2020-2025",
        "Unknown",
        "Other"
      )
    )
  )

p_tsne_us_year <- ggplot() +
  geom_point(
    data = filter(tsne_all_df, region == "Europe"),
    aes(tSNE1, tSNE2),
    color = "grey85",
    size = 1.2,
    alpha = 0.45
  ) +
  geom_point(
    data = filter(tsne_all_df, region == "USA"),
    aes(tSNE1, tSNE2, color = year_bin_us),
    size = 1.6,
    alpha = 0.85
  ) +
  scale_color_viridis_d(
    option = "viridis",
    direction = -1,
    na.value = "grey70"
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = "tSNE1",
    y = "tSNE2",
    color = "Collection period",
    title = "Phenotype-based tSNE: USA isolates by collection period"
  )

print(p_tsne_us_year)

################################################################################
# Cultivar-level USA-Europe contrasts
################################################################################

X <- numeric_data
meta_x <- metadata[rownames(X), , drop = FALSE]

cultivar_diff <- map_dfr(colnames(X), function(cult) {
  
  df <- data.frame(
    isolate = rownames(X),
    score = X[, cult],
    region = meta_x$region
  ) %>%
    filter(region %in% c("Europe", "USA"), !is.na(score))
  
  if (length(unique(df$region)) < 2) return(NULL)
  if (sum(df$region == "Europe") < 20 || sum(df$region == "USA") < 20) return(NULL)
  
  eu <- df$score[df$region == "Europe"]
  us <- df$score[df$region == "USA"]
  
  tibble(
    cultivar = cult,
    n_Europe = length(eu),
    n_USA = length(us),
    mean_Europe = mean(eu),
    mean_USA = mean(us),
    delta_Europe_minus_USA = mean(eu) - mean(us),
    p = wilcox.test(score ~ region, data = df)$p.value
  )
}) %>%
  mutate(FDR = p.adjust(p, method = "BH")) %>%
  arrange(desc(abs(delta_Europe_minus_USA)))

print(head(cultivar_diff, 20))

top_cultivars <- cultivar_diff %>%
  filter(FDR < 0.05) %>%
  slice_max(abs(delta_Europe_minus_USA), n = 20)

p_cultivar_diff <- ggplot(
  top_cultivars,
  aes(
    x = reorder(cultivar, delta_Europe_minus_USA),
    y = delta_Europe_minus_USA
  )
) +
  geom_col() +
  coord_flip() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    x = "Differential cultivar",
    y = "Mean phenotype difference: Europe - USA",
    title = "Cultivars driving Europe-USA phenotypic differences"
  ) +
  theme_classic()

print(p_cultivar_diff)

################################################################################
# Temporal phenotype shifts: top differential cultivars
################################################################################

focus_cultivars <- cultivar_diff %>%
  filter(FDR < 0.05) %>%
  slice_max(abs(delta_Europe_minus_USA), n = 16) %>%
  pull(cultivar)

pheno_long <- as.data.frame(numeric_data[, focus_cultivars, drop = FALSE]) %>%
  mutate(
    ID = rownames(.),
    Year = metadata[ID, "Year.listed"],
    Region = metadata[ID, "region"]
  ) %>%
  pivot_longer(
    cols = all_of(focus_cultivars),
    names_to = "Cultivar",
    values_to = "Score"
  ) %>%
  filter(!is.na(Score), !is.na(Region), !is.na(Year))

year_region <- pheno_long %>%
  group_by(Cultivar, Year, Region) %>%
  summarise(
    n = n(),
    mean_score = mean(Score),
    se = sd(Score) / sqrt(n),
    .groups = "drop"
  ) %>%
  filter(n >= 5)

valid_region <- year_region %>%
  group_by(Cultivar, Region) %>%
  summarise(
    n_years = n_distinct(Year),
    total_n = sum(n),
    .groups = "drop"
  ) %>%
  filter(n_years >= 4, total_n >= 20)

year_region_plot <- year_region %>%
  semi_join(valid_region, by = c("Cultivar", "Region"))

cultivar_direction <- cultivar_diff %>%
  mutate(
    Direction = ifelse(
      delta_Europe_minus_USA > 0,
      "Europe more virulent",
      "USA more virulent"
    )
  ) %>%
  select(Cultivar = cultivar, Direction)

year_region_plot <- year_region_plot %>%
  left_join(cultivar_direction, by = "Cultivar")

p_temporal_top <- ggplot(
  year_region_plot,
  aes(x = Year, y = mean_score, color = Region, fill = Region)
) +
  geom_smooth(
    method = "gam",
    formula = y ~ s(x, k = 4),
    se = TRUE,
    linewidth = 0.9,
    alpha = 0.18
  ) +
  geom_point(aes(size = n), alpha = 0.75) +
  facet_wrap(Direction ~ Cultivar, ncol = 4) +
  coord_cartesian(ylim = c(0, 4)) +
  theme_classic() +
  labs(
    x = "Year",
    y = "Mean infection score",
    color = NULL,
    fill = NULL,
    size = "n isolates"
  )

print(p_temporal_top)

################################################################################
# Temporal phenotype shifts: all cultivars
################################################################################

focus_cultivars_all <- colnames(numeric_data)

pheno_long_all <- as.data.frame(numeric_data[, focus_cultivars_all, drop = FALSE]) %>%
  mutate(
    ID = rownames(.),
    Year = metadata[ID, "Year.listed"],
    Region = metadata[ID, "region"]
  ) %>%
  pivot_longer(
    cols = all_of(focus_cultivars_all),
    names_to = "Cultivar",
    values_to = "Score"
  ) %>%
  filter(!is.na(Score), !is.na(Region), !is.na(Year))

year_region_all <- pheno_long_all %>%
  group_by(Cultivar, Year, Region) %>%
  summarise(
    n = n(),
    mean_score = mean(Score),
    se = sd(Score) / sqrt(n),
    .groups = "drop"
  )

valid_region_all <- year_region_all %>%
  filter(n >= 5) %>%
  group_by(Cultivar, Region) %>%
  summarise(
    n_years = n_distinct(Year),
    total_n = sum(n),
    year_min = min(Year),
    year_max = max(Year),
    .groups = "drop"
  ) %>%
  filter(n_years >= 4, total_n >= 20)

valid_cultivars_all <- valid_region_all %>%
  count(Cultivar, name = "n_regions") %>%
  filter(n_regions == 2) %>%
  pull(Cultivar)

year_region_plot_all <- year_region_all %>%
  filter(n >= 5, Cultivar %in% valid_cultivars_all)

cultivar_direction_all <- cultivar_diff %>%
  mutate(
    Direction = case_when(
      FDR < 0.05 & delta_Europe_minus_USA > 0 ~ "Europe more virulent",
      FDR < 0.05 & delta_Europe_minus_USA < 0 ~ "USA more virulent",
      TRUE ~ "No strong continental difference"
    )
  ) %>%
  select(Cultivar = cultivar, Direction, delta_Europe_minus_USA, FDR)

year_region_plot_all <- year_region_plot_all %>%
  left_join(cultivar_direction_all, by = "Cultivar") %>%
  mutate(Direction = replace_na(Direction, "Not tested / sparse"))

p_temporal_all <- ggplot(
  year_region_plot_all,
  aes(x = Year, y = mean_score, color = Region, fill = Region)
) +
  geom_smooth(
    method = "loess",
    se = TRUE,
    linewidth = 0.75,
    alpha = 0.15,
    span = 0.8
  ) +
  geom_point(aes(size = n), alpha = 0.75) +
  facet_wrap(Direction ~ Cultivar, ncol = 6) +
  coord_cartesian(ylim = c(0, 4)) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 7),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  ) +
  labs(
    x = "Year",
    y = "Mean infection score",
    color = NULL,
    fill = NULL,
    size = "n isolates"
  )

print(p_temporal_all)
