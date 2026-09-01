#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# Plot ADMIXTURE ancestry proportions by continent
#
# Description:
#   This script reads an ADMIXTURE Q matrix, PLINK .fam sample order, and isolate
#   metadata, then generates a stacked bar plot of ancestry proportions for K = 5.
#   Isolates are ordered within continents by a weighted ancestry score and exported
#   as a table for reproducibility.
#
# Inputs:
#   1. ADMIXTURE Q matrix
#   2. PLINK .fam file matching the Q matrix sample order
#   3. Metadata table containing at least:
#        sample, Continent, Country, Year
#
# Outputs:
#   1. ADMIXTURE_K5_ancestry_by_continent.pdf
#   2. ADMIXTURE_K5_ordered_isolates_by_continent.tsv
#
# Author:
#   This script was cleaned up with ChatGPT
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
})

# ------------------------------------------------------------------------------
# User-defined input/output paths
# ------------------------------------------------------------------------------

q_file <- "nuclear.filtered.ldpruned.5.Q"
fam_file <- "nuclear.filtered.ldpruned.fam"
metadata_file <- "../data/genotype_metadata.txt"

plot_file <- "ADMIXTURE_K5_ancestry_by_continent.pdf"
ordered_table_file <- "ADMIXTURE_K5_ordered_isolates_by_continent.tsv"

# ------------------------------------------------------------------------------
# Plot settings
# ------------------------------------------------------------------------------

K <- 5

# Component order used for plotting.
# Modify this if you want a different stacking order.
component_order <- paste0("K", 1:K)

# Weighted ordering of isolates by ancestry composition.
# This controls the order of isolates within each continent.
# Modify this vector if you want ancestry components sorted differently.
ancestry_component_weights <- c(
  K3 = 1,
  K2 = 2,
  K5 = 3,
  K1 = 4,
  K4 = 5
)

# Optional continent order.
# Set to NULL to use alphabetical order.
continent_order <- NULL
# Example:
# continent_order <- c("Europe", "North America", "South America", "Asia", "Oceania")

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

check_file_exists <- function(file_path) {
  if (!file.exists(file_path)) {
    stop("Input file not found: ", file_path, call. = FALSE)
  }
}

check_required_columns <- function(df, required_cols, df_name) {
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(
      df_name, " is missing required column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
}

# ------------------------------------------------------------------------------
# Check input files
# ------------------------------------------------------------------------------

check_file_exists(q_file)
check_file_exists(fam_file)
check_file_exists(metadata_file)

# ------------------------------------------------------------------------------
# Read ADMIXTURE Q matrix
# ------------------------------------------------------------------------------

Q <- read.table(q_file, header = FALSE)

if (ncol(Q) != K) {
  stop(
    "Expected ", K, " ancestry components, but Q matrix has ",
    ncol(Q), " columns.",
    call. = FALSE
  )
}

K_cols <- paste0("K", seq_len(K))
colnames(Q) <- K_cols

# ------------------------------------------------------------------------------
# Read sample order from PLINK .fam file
# ------------------------------------------------------------------------------

fam <- read.table(fam_file, header = FALSE)

if (nrow(fam) != nrow(Q)) {
  stop(
    "The number of samples in the .fam file does not match the number of rows ",
    "in the Q matrix.\n",
    "fam rows: ", nrow(fam), "\n",
    "Q rows: ", nrow(Q),
    call. = FALSE
  )
}

samples <- tibble(sample = fam$V2)

# ------------------------------------------------------------------------------
# Read metadata
# ------------------------------------------------------------------------------

meta <- read.delim(metadata_file, header = TRUE, stringsAsFactors = FALSE)

# Use the repository Identifier column as the sample identifier.
if ("Identifier" %in% colnames(meta)) {
  meta <- meta %>% rename(sample = Identifier)
} else {
  colnames(meta)[1] <- "sample"
}

if (!"Year" %in% colnames(meta) && "Year listed" %in% colnames(meta)) {
  meta$Year <- meta[["Year listed"]]
}

check_required_columns(
  meta,
  required_cols = c("sample", "Continent", "Country", "Year"),
  df_name = "Metadata"
)

# ------------------------------------------------------------------------------
# Combine ADMIXTURE results with metadata
# ------------------------------------------------------------------------------

admix <- bind_cols(samples, Q) %>%
  left_join(meta, by = "sample")

# Check for samples missing metadata
missing_metadata <- admix %>%
  filter(is.na(Continent) | is.na(Country) | is.na(Year)) %>%
  select(sample, Continent, Country, Year)

if (nrow(missing_metadata) > 0) {
  warning(
    "Some samples are missing metadata. See printed table below.",
    call. = FALSE
  )
  print(missing_metadata)
}

# ------------------------------------------------------------------------------
# Order isolates
# ------------------------------------------------------------------------------

# Check that all weighted components are present in the Q matrix
missing_weight_components <- setdiff(names(ancestry_component_weights), K_cols)

if (length(missing_weight_components) > 0) {
  stop(
    "The following ancestry components are listed in ancestry_component_weights ",
    "but are absent from the Q matrix: ",
    paste(missing_weight_components, collapse = ", "),
    call. = FALSE
  )
}

admix_ordered <- admix %>%
  mutate(
    ancestry_score = rowSums(
      sweep(
        select(., all_of(names(ancestry_component_weights))),
        MARGIN = 2,
        STATS = ancestry_component_weights,
        FUN = "*"
      ),
      na.rm = TRUE
    )
  )

if (!is.null(continent_order)) {
  admix_ordered <- admix_ordered %>%
    mutate(Continent = factor(Continent, levels = continent_order))
}

admix_ordered <- admix_ordered %>%
  arrange(
    Continent,
    ancestry_score,
    Country,
    Year,
    sample
  ) %>%
  mutate(sample = factor(sample, levels = sample))

# ------------------------------------------------------------------------------
# Convert to long format for plotting
# ------------------------------------------------------------------------------

admix_long <- admix_ordered %>%
  pivot_longer(
    cols = all_of(K_cols),
    names_to = "ancestry_component",
    values_to = "proportion"
  ) %>%
  mutate(
    ancestry_component = factor(
      ancestry_component,
      levels = component_order
    )
  )

# ------------------------------------------------------------------------------
# Plot ADMIXTURE ancestry proportions
# ------------------------------------------------------------------------------

admix_plot <- ggplot(
  admix_long,
  aes(x = sample, y = proportion, fill = ancestry_component)
) +
  geom_bar(stat = "identity", width = 1, linewidth = 0) +
  facet_grid(
    ~ Continent,
    scales = "free_x",
    space = "free_x"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.spacing.x = unit(0.1, "lines"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    strip.background = element_rect(fill = "grey90", color = "grey50"),
    legend.position = "right"
  ) +
  labs(
    x = "Isolates ordered by ADMIXTURE ancestry profile within continent",
    y = "Ancestry proportion",
    fill = "Component",
    title = paste0("ADMIXTURE ancestry proportions, K = ", K)
  )

print(admix_plot)

ggsave(
  filename = plot_file,
  plot = admix_plot,
  width = 12,
  height = 4,
  units = "in"
)

# ------------------------------------------------------------------------------
# Export ordered isolate table
# ------------------------------------------------------------------------------

ordered_isolate_table <- admix_ordered %>%
  mutate(sample = as.character(sample)) %>%
  group_by(Continent) %>%
  mutate(order_within_continent = row_number()) %>%
  ungroup() %>%
  select(
    Continent,
    order_within_continent,
    sample,
    Country,
    Year,
    all_of(K_cols),
    ancestry_score
  )

write.table(
  ordered_isolate_table,
  ordered_table_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Also print a compact summary of isolate order by continent
ordered_isolates_by_continent <- ordered_isolate_table %>%
  group_by(Continent) %>%
  summarise(
    ordered_isolates = paste(sample, collapse = ", "),
    .groups = "drop"
  )

print(ordered_isolates_by_continent)

message("Done.")
message("Plot written to: ", plot_file)
message("Ordered isolate table written to: ", ordered_table_file)
