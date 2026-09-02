#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# Plot ADMIXTURE ancestry proportions across K = 2-10
#
# Description:
#   This script reads ADMIXTURE Q matrices, a PLINK .fam sample order file,
#   isolate metadata, and ADMIXTURE cross-validation log files. It generates:
#
#     1. Individual ancestry bar plots for each K
#     2. A combined K = 2-10 ancestry plot
#     3. Ordered isolate tables for each K
#     4. A cross-validation error plot
#
# Notes:
#   - Isolate order is determined from a reference K, by default K = 5.
#   - This makes the K-series visually comparable across plots.
#   - ADMIXTURE component labels are arbitrary across K, so K1 at K = 5 is not
#     necessarily equivalent to K1 at K = 6.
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

setwd("C:/Users/skyun/Desktop/Research-Michelmore/01.Bremia_genotypeXphenotype/Publication/03.Nuclear_genome_FINAL/Admixture_FINAL")

# ADMIXTURE Q files should look like:
# inclusive.filtered.ldpruned.2.Q
# inclusive.filtered.ldpruned.3.Q
# ...
# inclusive.filtered.ldpruned.10.Q
q_file_pattern <- "admixture/nuclear.filtered.ldpruned.%d.Q"

fam_file <- "admixture/nuclear.filtered.ldpruned.fam"
metadata_file <- "../data/genotype_metadata.txt"

# ADMIXTURE log files should contain lines like:
# CV error (K=5): 0.208
#
# If your logs are named differently, modify this pattern.
# For example, if they are named admixture_K5.log, use:
# cv_log_pattern <- "admixture_K%d.log"
cv_log_pattern <- "admixture/log%d.out"

output_dir <- "admixture/plots_K2_to_K10"

# ------------------------------------------------------------------------------
# Plot settings
# ------------------------------------------------------------------------------

K_values <- 2:10

# Use this K to determine isolate order for all plots.
# This should usually be your main-text K.
reference_K <- 5

# Weighted ordering of isolates by ancestry composition for the reference K.
# This controls the order of isolates within each continent.
# These weights are specific to K = 5 in your current analysis.
reference_ancestry_component_weights <- c(
  K3 = 1,
  K2 = 2,
  K5 = 3,
  K1 = 4,
  K4 = 5
)

# Optional continent order.
# Set to NULL to use alphabetical order.
plot_group_order <- c("Europe", "United States", "Brazil")

us_country_labels <- c("United States")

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

read_q_matrix <- function(K, q_file_pattern) {
  q_file <- sprintf(q_file_pattern, K)
  check_file_exists(q_file)
  
  Q <- read.table(q_file, header = FALSE)
  
  if (ncol(Q) != K) {
    stop(
      "Expected ", K, " ancestry components for file ", q_file,
      ", but Q matrix has ", ncol(Q), " columns.",
      call. = FALSE
    )
  }
  
  colnames(Q) <- paste0("K", seq_len(K))
  
  Q
}

read_cv_error_from_log <- function(K, cv_log_pattern) {
  log_file <- sprintf(cv_log_pattern, K)
  
  if (!file.exists(log_file)) {
    warning("CV log file not found for K = ", K, ": ", log_file, call. = FALSE)
    return(tibble(K = K, CV_error = NA_real_))
  }
  
  log_lines <- readLines(log_file, warn = FALSE)
  
  cv_line <- log_lines[str_detect(log_lines, "CV error")]
  
  if (length(cv_line) == 0) {
    warning("No CV error line found in: ", log_file, call. = FALSE)
    return(tibble(K = K, CV_error = NA_real_))
  }
  
  # Usually ADMIXTURE writes:
  # CV error (K=5): 0.208
  cv_line <- cv_line[length(cv_line)]
  
  cv_error <- str_match(cv_line, "CV error \\(K=[0-9]+\\):\\s*([0-9.eE+-]+)")[, 2]
  
  if (is.na(cv_error)) {
    # Fallback: take the final numeric value on the line.
    cv_error <- str_extract(cv_line, "[0-9]+\\.[0-9.eE+-]+$")
  }
  
  tibble(
    K = K,
    CV_error = as.numeric(cv_error)
  )
}

make_admixture_plot <- function(admix_long, K) {
  ggplot(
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
      x = paste0(
        "Isolates ordered by ADMIXTURE ancestry profile at K = ",
        reference_K,
        " within continent"
      ),
      y = "Ancestry proportion",
      fill = "Component",
      title = paste0("ADMIXTURE ancestry proportions, K = ", K)
    )
}


add_plot_group <- function(df) {
  df %>%
    mutate(
      Continent_clean = str_squish(as.character(Continent)),
      Country_clean = str_squish(as.character(Country)),
      plot_group = case_when(
        Continent_clean == "Europe" ~ "Europe",
        Country_clean %in% us_country_labels ~ "United States",
        Country_clean == "Brazil" ~ "Brazil",
        TRUE ~ NA_character_
      ),
      plot_group = factor(plot_group, levels = plot_group_order)
    ) %>%
    filter(!is.na(plot_group))
}

# ------------------------------------------------------------------------------
# Create output directory
# ------------------------------------------------------------------------------

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Check input files
# ------------------------------------------------------------------------------

check_file_exists(fam_file)
check_file_exists(metadata_file)

# ------------------------------------------------------------------------------
# Read sample order from PLINK .fam file
# ------------------------------------------------------------------------------

fam <- read.table(fam_file, header = FALSE)
samples <- tibble(sample = fam$V2)

# ------------------------------------------------------------------------------
# Read metadata
# ------------------------------------------------------------------------------

meta <- read.delim(metadata_file, header = TRUE, stringsAsFactors = FALSE)

# Rename first metadata column to sample if needed.
# This assumes the first column contains isolate/sample identifiers.
colnames(meta)[1] <- "sample"

check_required_columns(
  meta,
  required_cols = c("sample", "Continent", "Country", "Year"),
  df_name = "Metadata"
)

# ------------------------------------------------------------------------------
# Read reference K and determine isolate order
# ------------------------------------------------------------------------------

reference_Q <- read_q_matrix(reference_K, q_file_pattern)

if (nrow(reference_Q) != nrow(samples)) {
  stop(
    "The number of samples in the .fam file does not match the number of rows ",
    "in the reference Q matrix.\n",
    "fam rows: ", nrow(samples), "\n",
    "Q rows: ", nrow(reference_Q),
    call. = FALSE
  )
}

reference_K_cols <- paste0("K", seq_len(reference_K))

missing_weight_components <- setdiff(
  names(reference_ancestry_component_weights),
  reference_K_cols
)

if (length(missing_weight_components) > 0) {
  stop(
    "The following ancestry components are listed in ",
    "reference_ancestry_component_weights but are absent from the reference Q matrix: ",
    paste(missing_weight_components, collapse = ", "),
    call. = FALSE
  )
}

reference_admix_all <- bind_cols(samples, reference_Q) %>%
  left_join(meta, by = "sample")

missing_metadata <- reference_admix_all %>%
  filter(is.na(Continent) | is.na(Country) | is.na(Year)) %>%
  select(sample, Continent, Country, Year)

if (nrow(missing_metadata) > 0) {
  warning(
    "Some samples are missing metadata. See printed table below.",
    call. = FALSE
  )
  print(missing_metadata)
}

reference_admix <- reference_admix_all %>%
  add_plot_group()


reference_order <- reference_admix %>%
  mutate(
    ancestry_score = rowSums(
      sweep(
        select(., all_of(names(reference_ancestry_component_weights))),
        MARGIN = 2,
        STATS = reference_ancestry_component_weights,
        FUN = "*"
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(
    plot_group,
    ancestry_score,
    Country,
    Year,
    sample
  ) %>%
  select(sample, plot_group, Continent, Country, Year, ancestry_score) %>%
  mutate(global_order = row_number())

sample_levels <- reference_order$sample

write.table(
  reference_order,
  file = file.path(
    output_dir,
    paste0("ADMIXTURE_K", reference_K, "_reference_ordered_isolates.tsv")
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# Read, plot, and export ADMIXTURE results for K = 2-10
# ------------------------------------------------------------------------------

all_admix_long <- list()
all_ordered_tables <- list()

for (K in K_values) {
  message("Processing K = ", K)
  
  Q <- read_q_matrix(K, q_file_pattern)
  
  if (nrow(Q) != nrow(samples)) {
    stop(
      "The number of samples in the .fam file does not match the number of rows ",
      "in the Q matrix for K = ", K, ".\n",
      "fam rows: ", nrow(samples), "\n",
      "Q rows: ", nrow(Q),
      call. = FALSE
    )
  }
  
  K_cols <- paste0("K", seq_len(K))
  
  admix <- bind_cols(samples, Q) %>%
    left_join(meta, by = "sample") %>%
    left_join(
      reference_order %>%
        select(
          sample,
          plot_group,
          reference_ancestry_score = ancestry_score,
          global_order
        ),
      by = "sample"
    ) %>%
    filter(!is.na(global_order)) %>%
    mutate(
      plot_group = factor(plot_group, levels = plot_group_order)
    )
 
  
  admix_ordered <- admix %>%
    arrange(global_order) %>%
    mutate(sample = factor(sample, levels = sample_levels))
  
  admix_long <- admix_ordered %>%
    pivot_longer(
      cols = all_of(K_cols),
      names_to = "ancestry_component",
      values_to = "proportion"
    ) %>%
    mutate(
      K_value = paste0("K = ", K),
      ancestry_component = factor(
        ancestry_component,
        levels = K_cols
      )
    )
  
  all_admix_long[[as.character(K)]] <- admix_long
  
  # Individual plot for this K
  admix_plot <- make_admixture_plot(admix_long, K)
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0("ADMIXTURE_K", K, "_ancestry_by_continent.pdf")
    ),
    plot = admix_plot,
    width = 12,
    height = 4,
    units = "in"
  )
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0("ADMIXTURE_K", K, "_ancestry_by_continent.png")
    ),
    plot = admix_plot,
    width = 12,
    height = 4,
    units = "in",
    dpi = 300
  )
  
  # Ordered table for this K
  ordered_isolate_table <- admix_ordered %>%
    mutate(sample = as.character(sample)) %>%
    group_by(Continent) %>%
    arrange(global_order, .by_group = TRUE) %>%
    mutate(order_within_continent = row_number()) %>%
    ungroup() %>%
    select(
      Continent,
      order_within_continent,
      sample,
      Country,
      Year,
      all_of(K_cols),
      reference_ancestry_score,
      global_order
    )
  
  all_ordered_tables[[as.character(K)]] <- ordered_isolate_table
  
  write.table(
    ordered_isolate_table,
    file = file.path(
      output_dir,
      paste0("ADMIXTURE_K", K, "_ordered_isolates_by_continent.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

# ------------------------------------------------------------------------------
# Combined K = 2-10 ancestry plot
# ------------------------------------------------------------------------------

combined_admix_long <- bind_rows(all_admix_long)

combined_admix_plot <- ggplot(
  combined_admix_long,
  aes(x = sample, y = proportion, fill = ancestry_component)
) +
  geom_bar(stat = "identity", width = 1, linewidth = 0) +
  facet_grid(
    ~ plot_group,
    scales = "free_x",
    space = "free_x"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.spacing.x = unit(0.08, "lines"),
    panel.spacing.y = unit(0.12, "lines"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    strip.background = element_rect(fill = "grey90", color = "grey50"),
    legend.position = "right"
  ) +
  labs(
    x = paste0(
      "Isolates from Europe, United States, and Brazil ordered by ADMIXTURE profile at K = ",
      reference_K
    ),
    y = "Ancestry proportion",
    fill = "Component",
    title = "ADMIXTURE ancestry proportions across K = 2-10"
  )

ggsave(
  filename = file.path(
    output_dir,
    "ADMIXTURE_K2_to_K10_ancestry_by_continent.pdf"
  ),
  plot = combined_admix_plot,
  width = 12,
  height = 14,
  units = "in"
)

ggsave(
  filename = file.path(
    output_dir,
    "ADMIXTURE_K2_to_K10_ancestry_by_continent.png"
  ),
  plot = combined_admix_plot,
  width = 12,
  height = 14,
  units = "in",
  dpi = 300
)

# ------------------------------------------------------------------------------
# Cross-validation error plot
# ------------------------------------------------------------------------------

cv_errors <- map_dfr(
  K_values,
  read_cv_error_from_log,
  cv_log_pattern = cv_log_pattern
)

write.table(
  cv_errors,
  file = file.path(output_dir, "ADMIXTURE_CV_errors.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (all(is.na(cv_errors$CV_error))) {
  warning(
    "No CV errors were parsed. Check cv_log_pattern and make sure logs contain ",
    "lines like: CV error (K=5): 0.208",
    call. = FALSE
  )
} else {
  best_K <- cv_errors %>%
    filter(!is.na(CV_error)) %>%
    slice_min(CV_error, n = 1, with_ties = FALSE) %>%
    pull(K)
  
  cv_plot <- ggplot(
    cv_errors,
    aes(x = K, y = CV_error)
  ) +
    geom_line(linewidth = 0.7, na.rm = TRUE) +
    geom_point(size = 2, na.rm = TRUE) +
    geom_point(
      data = cv_errors %>% filter(K == best_K),
      aes(x = K, y = CV_error),
      size = 3,
      na.rm = TRUE
    ) +
    scale_x_continuous(breaks = K_values) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank()
    ) +
    labs(
      x = "Number of ancestry components, K",
      y = "Cross-validation error",
      title = "ADMIXTURE cross-validation error",
      subtitle = paste0("Lowest CV error at K = ", best_K)
    )
  
  ggsave(
    filename = file.path(output_dir, "ADMIXTURE_CV_error_K2_to_K10.pdf"),
    plot = cv_plot,
    width = 5,
    height = 4,
    units = "in"
  )
  
  ggsave(
    filename = file.path(output_dir, "ADMIXTURE_CV_error_K2_to_K10.png"),
    plot = cv_plot,
    width = 5,
    height = 4,
    units = "in",
    dpi = 300
  )
  
  print(cv_plot)
}

# ------------------------------------------------------------------------------
# Print compact summary
# ------------------------------------------------------------------------------

ordered_isolates_by_continent <- reference_order %>%
  group_by(Continent) %>%
  summarise(
    ordered_isolates = paste(sample, collapse = ", "),
    .groups = "drop"
  )

print(ordered_isolates_by_continent)

message("Done.")
message("Output directory: ", output_dir)