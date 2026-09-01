#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# Plot PCA of nuclear SNP genotypes
#
# Description:
#   This script reads PLINK PCA output files generated from LD-pruned nuclear SNPs,
#   merges the PCA coordinates with isolate metadata, calculates variance explained
#   by each PC, and generates publication-ready PCA plots.
#
# Inputs:
#   1. PLINK eigenvector file: *.eigenvec
#   2. PLINK eigenvalue file: *.eigenval
#   3. Metadata table containing isolate identifiers and geographic metadata
#
# Required metadata columns:
#   Identifier, Continent, Country
#
# Optional metadata columns:
#   Year, Group
#
# Outputs:
#   1. Nuclear_SNP_PCA_PC1_PC2.pdf
#   2. Nuclear_SNP_PCA_PC1_PC2.tsv
#   3. Optional subset PCA plots
#   4. Optional interactive HTML plot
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

pca_file <- "nuclear.filtered.ldpruned.pca.eigenvec"
eig_file <- "nuclear.filtered.ldpruned.pca.eigenval"
metadata_file <- "../data/genotype_metadata.txt"

output_prefix <- "Nuclear_SNP_PCA"

plot_file <- paste0(output_prefix, "_PC1_PC2.pdf")
pca_table_file <- paste0(output_prefix, "_PC_coordinates_with_metadata.tsv")

# Set to TRUE if you want to generate an interactive HTML PCA plot.
make_interactive_plot <- TRUE
interactive_plot_file <- paste0(output_prefix, "_interactive.html")

# Set to TRUE if you want to export subset PCA plots.
make_subset_plots <- TRUE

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

replace_missing_character <- function(x, replacement = "Unknown") {
  x <- as.character(x)
  if_else(is.na(x) | x == "", replacement, x)
}

# ------------------------------------------------------------------------------
# Check input files
# ------------------------------------------------------------------------------

check_file_exists(pca_file)
check_file_exists(eig_file)
check_file_exists(metadata_file)

# ------------------------------------------------------------------------------
# Load PCA results
# ------------------------------------------------------------------------------

pca <- read.table(pca_file, header = FALSE, stringsAsFactors = FALSE)
eig <- scan(eig_file, quiet = TRUE)

if (ncol(pca) < 4) {
  stop(
    "PCA eigenvector file must contain at least FID, IID, PC1, and PC2.",
    call. = FALSE
  )
}

if (length(eig) < 2) {
  stop(
    "Eigenvalue file must contain at least two eigenvalues.",
    call. = FALSE
  )
}

colnames(pca) <- c("FID", "IID", paste0("PC", seq_len(ncol(pca) - 2)))

pca <- pca %>%
  mutate(IID = as.character(IID))

# ------------------------------------------------------------------------------
# Load metadata
# ------------------------------------------------------------------------------

meta <- readr::read_tsv(metadata_file, show_col_types = FALSE)

check_required_columns(
  meta,
  required_cols = c("Identifier", "Continent", "Country"),
  df_name = "Metadata"
)

meta <- meta %>%
  mutate(
    Identifier = as.character(Identifier),
    Continent = replace_missing_character(Continent),
    Country = replace_missing_character(Country)
  )

# Add optional columns if absent, so downstream plotting/export does not fail.
if (!"Year" %in% colnames(meta)) {
  meta$Year <- if ("Year listed" %in% colnames(meta)) meta[["Year listed"]] else NA
}

if (!"Group" %in% colnames(meta)) {
  meta$Group <- if ("Lineage" %in% colnames(meta)) meta[["Lineage"]] else NA
}

# ------------------------------------------------------------------------------
# Merge PCA coordinates with metadata
# ------------------------------------------------------------------------------

pca_meta <- pca %>%
  left_join(meta, by = c("IID" = "Identifier"))

missing_metadata <- pca_meta %>%
  filter(is.na(Continent) | is.na(Country)) %>%
  select(IID, Continent, Country, Year, Group)

if (nrow(missing_metadata) > 0) {
  warning(
    "Some PCA samples are missing metadata. See printed table below.",
    call. = FALSE
  )
  print(missing_metadata)
}

pca_meta <- pca_meta %>%
  mutate(
    Continent = replace_missing_character(Continent),
    Country = replace_missing_character(Country),
    Group = replace_missing_character(Group)
  )

# ------------------------------------------------------------------------------
# Calculate variance explained
# ------------------------------------------------------------------------------

var_explained <- eig / sum(eig) * 100

pc1_label <- paste0("PC1 (", round(var_explained[1], 2), "%)")
pc2_label <- paste0("PC2 (", round(var_explained[2], 2), "%)")

# ------------------------------------------------------------------------------
# Reusable PCA plotting function
# ------------------------------------------------------------------------------

plot_pca <- function(data, title = NULL) {
  ggplot(data, aes(x = PC1, y = PC2, color = Continent)) +
    geom_point(size = 2.5, alpha = 0.9) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "right"
    ) +
    labs(
      x = pc1_label,
      y = pc2_label,
      color = "Continent",
      title = title
    )
}

# ------------------------------------------------------------------------------
# Full PCA plot
# ------------------------------------------------------------------------------

p_full <- plot_pca(
  pca_meta,
  title = "Nuclear SNP PCA"
)

print(p_full)

ggsave(
  filename = plot_file,
  plot = p_full,
  width = 6,
  height = 5,
  units = "in"
)

# ------------------------------------------------------------------------------
# Export PCA coordinates with metadata
# ------------------------------------------------------------------------------

write.table(
  pca_meta,
  pca_table_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# Optional subset PCA plots
# ------------------------------------------------------------------------------

if (make_subset_plots) {
  group1_pca_meta <- pca_meta %>%
    filter(PC1 < -0.2)
  
  if (nrow(group1_pca_meta) > 0) {
    p_group1 <- plot_pca(
      group1_pca_meta,
      title = "Nuclear SNP PCA: PC1 < -0.2 subset"
    )
    
    ggsave(
      filename = paste0(output_prefix, "_PC1_less_than_minus_0.2.pdf"),
      plot = p_group1,
      width = 6,
      height = 5,
      units = "in"
    )
  }
  
  group2_pca_meta <- pca_meta %>%
    filter(PC1 > -0.15, PC2 < 0.05)
  
  if (nrow(group2_pca_meta) > 0) {
    p_group2 <- plot_pca(
      group2_pca_meta,
      title = "Nuclear SNP PCA: PC1 > -0.15 and PC2 < 0.05 subset"
    )
    
    ggsave(
      filename = paste0(output_prefix, "_PC1_greater_than_minus_0.15_PC2_less_than_0.05.pdf"),
      plot = p_group2,
      width = 6,
      height = 5,
      units = "in"
    )
  }
}

# ------------------------------------------------------------------------------
# Optional interactive PCA plot
# ------------------------------------------------------------------------------

if (make_interactive_plot) {
  if (!requireNamespace("plotly", quietly = TRUE)) {
    warning(
      "Package 'plotly' is not installed. Skipping interactive plot.",
      call. = FALSE
    )
  } else if (!requireNamespace("htmlwidgets", quietly = TRUE)) {
    warning(
      "Package 'htmlwidgets' is not installed. Skipping interactive plot.",
      call. = FALSE
    )
  } else {
    p_interactive <- ggplot(
      pca_meta,
      aes(
        x = PC1,
        y = PC2,
        color = Continent,
        text = paste0(
          "IID: ", IID,
          "<br>Continent: ", Continent,
          "<br>Country: ", Country,
          "<br>Group: ", Group,
          "<br>Year: ", Year,
          "<br>PC1: ", round(PC1, 4),
          "<br>PC2: ", round(PC2, 4)
        )
      )
    ) +
      geom_point(size = 2.5, alpha = 0.9) +
      theme_bw(base_size = 12) +
      labs(
        x = pc1_label,
        y = pc2_label,
        color = "Continent",
        title = "Nuclear SNP PCA"
      )
    
    interactive_plot <- plotly::ggplotly(p_interactive, tooltip = "text")
    
    htmlwidgets::saveWidget(
      interactive_plot,
      file = interactive_plot_file,
      selfcontained = TRUE
    )
  }
}

message("Done.")
message("Main PCA plot written to: ", plot_file)
message("PCA coordinate table written to: ", pca_table_file)

if (make_interactive_plot) {
  message("Interactive PCA plot written to: ", interactive_plot_file)
}
