#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# PCA and clustering of per-sample allele-balance distributions
#
# Description:
#   This script reads per-sample allele-balance tables generated from biallelic
#   heterozygous SNPs, summarizes each sample as a normalized allele-balance
#   histogram, performs PCA on those histogram features, clusters samples using
#   k-means in PC space, and generates summary plots/tables.
#
# Input allele-balance files must contain a column:
#   allele_balance
#
# Expected input filename pattern:
#   <sample>.biallelic_het_snps.AD10.allele_balance.tsv
#
# Outputs:
#   1. PCA coordinates and cluster assignments
#   2. Histogram feature matrix
#   3. Per-sample summary statistics
#   4. PCA plots colored by metadata
#   5. Histogram heatmap
#   6. Per-sample allele-balance density plot
#
# Author:
#   This script was cleaned up with chatgpt
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

# ------------------------------------------------------------------------------
# User settings
# ------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

input_dir <- if (length(args) >= 1) args[[1]] else "allele_balance"
file_pattern <- "*.biallelic_het_snps.AD10.allele_balance.tsv"

metadata_file <- if (length(args) >= 2) args[[2]] else "../data/genotype_metadata.txt"

out_prefix <- if (length(args) >= 3) args[[3]] else "allele_balance_distribution_pca"

# Histogram bins across full allele-balance range.
# bin_width = 0.02 gives 50 bins from 0 to 1.
breaks <- seq(0, 1, by = 0.02)

# Minimum number of heterozygous SNPs required per sample.
min_sites <- 100

# Number of k-means clusters.
k_clusters <- 2

# Maximum number of PCs used for clustering.
max_pcs_for_clustering <- 5

# Whether to create an interactive HTML plot if plotly/htmlwidgets are available.
make_interactive_plot <- FALSE

# Metadata columns used for plotting, if present.
metadata_sample_col <- "sample"
mating_type_col <- "Mating.type"
karyon_col <- "Karyon"
continent_col <- "Continent"
heterozygosity_col <- "Heterozygosity"
year_col <- "Year"

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

check_file_exists <- function(file_path) {
  if (!file.exists(file_path)) {
    stop("Input file not found: ", file_path, call. = FALSE)
  }
}

clean_sample_name <- function(file) {
  x <- basename(file)
  x <- sub("\\.biallelic_het_snps\\.AD10\\.allele_balance\\.tsv$", "", x)
  return(x)
}

read_ab_file <- function(file) {
  df <- read.table(
    file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    comment.char = "",
    quote = ""
  )
  
  if (!"allele_balance" %in% colnames(df)) {
    stop("Missing allele_balance column in: ", file, call. = FALSE)
  }
  
  ab <- suppressWarnings(as.numeric(df$allele_balance))
  ab <- ab[!is.na(ab)]
  ab <- ab[ab >= 0 & ab <= 1]
  
  return(ab)
}

make_hist_features <- function(ab, breaks) {
  h <- hist(
    ab,
    breaks = breaks,
    plot = FALSE,
    include.lowest = TRUE,
    right = FALSE
  )
  
  total <- sum(h$counts)
  
  if (total == 0) {
    return(rep(NA_real_, length(h$counts)))
  }
  
  freq <- h$counts / total
  return(freq)
}

safe_numeric_metadata <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

replace_missing_character <- function(x, replacement = "Unknown") {
  x <- as.character(x)
  x[is.na(x) | x == ""] <- replacement
  return(x)
}

save_plot_pdf_png <- function(plot, prefix, width = 6, height = 5, dpi = 300) {
  ggsave(
    filename = paste0(prefix, ".pdf"),
    plot = plot,
    width = width,
    height = height,
    units = "in"
  )
  
  ggsave(
    filename = paste0(prefix, ".png"),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi
  )
}

# ------------------------------------------------------------------------------
# Read allele-balance files
# ------------------------------------------------------------------------------

files <- Sys.glob(file.path(input_dir, file_pattern))

if (length(files) == 0) {
  stop("No input files found matching: ", file.path(input_dir, file_pattern), call. = FALSE)
}

message("Found ", length(files), " allele-balance files.")

allele_balance_list <- lapply(files, read_ab_file)
names(allele_balance_list) <- vapply(files, clean_sample_name, character(1))

site_counts <- vapply(allele_balance_list, length, integer(1))

keep <- site_counts >= min_sites

if (sum(keep) < 3) {
  stop(
    "Fewer than 3 samples have at least ",
    min_sites,
    " allele-balance values.",
    call. = FALSE
  )
}

allele_balance_list <- allele_balance_list[keep]
site_counts <- site_counts[keep]

message(
  "Keeping ",
  length(allele_balance_list),
  " samples with at least ",
  min_sites,
  " allele-balance values."
)

# ------------------------------------------------------------------------------
# Make histogram feature matrix
# ------------------------------------------------------------------------------

feature_matrix <- do.call(
  rbind,
  lapply(allele_balance_list, make_hist_features, breaks = breaks)
)

rownames(feature_matrix) <- names(allele_balance_list)

bin_labels <- paste0(
  head(breaks, -1),
  "-",
  tail(breaks, -1)
)

colnames(feature_matrix) <- bin_labels

if (any(is.na(feature_matrix))) {
  stop("Histogram feature matrix contains NA values.", call. = FALSE)
}

# Keep only allele-balance bins within the heterozygous-compatible range
# Here, bins are defined by the original breaks vector.
bin_left <- head(breaks, -1)
bin_right <- tail(breaks, -1)

keep_ab_range <- bin_left >= 0.20 & bin_right <= 0.80

feature_matrix <- feature_matrix[, keep_ab_range, drop = FALSE]

# Renormalize rows so retained bins sum to 1 within the 0.2–0.8 range
row_sums <- rowSums(feature_matrix)

if (any(row_sums == 0)) {
  stop(
    "At least one sample has zero allele-balance sites in the selected 0.2–0.8 range.",
    call. = FALSE
  )
}

feature_matrix <- sweep(feature_matrix, 1, row_sums, "/")

# Remove zero-variance bins
nonzero_var <- apply(feature_matrix, 2, var) > 0
feature_matrix <- feature_matrix[, nonzero_var, drop = FALSE]

if (ncol(feature_matrix) < 2) {
  stop("Fewer than 2 non-zero-variance histogram bins remain.", call. = FALSE)
}

# ------------------------------------------------------------------------------
# PCA
# ------------------------------------------------------------------------------

pca <- prcomp(
  feature_matrix,
  center = TRUE,
  scale. = TRUE
)

var_explained <- summary(pca)$importance[2, ] * 100

pca_df <- data.frame(
  sample = rownames(feature_matrix),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  n_sites = site_counts[rownames(feature_matrix)],
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# K-means clustering in PC space
# ------------------------------------------------------------------------------

n_pcs <- min(max_pcs_for_clustering, ncol(pca$x), nrow(pca$x) - 1)

if (n_pcs < 1) {
  stop("No PCs available for clustering.", call. = FALSE)
}

if (k_clusters >= nrow(pca$x)) {
  stop(
    "k_clusters must be smaller than the number of retained samples.",
    call. = FALSE
  )
}

set.seed(1)

km <- kmeans(
  pca$x[, seq_len(n_pcs), drop = FALSE],
  centers = k_clusters,
  nstart = 50
)

pca_df$cluster <- factor(km$cluster)

# ------------------------------------------------------------------------------
# Read and merge metadata
# ------------------------------------------------------------------------------

check_file_exists(metadata_file)

metadata <- read.table(
  metadata_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  comment.char = "",
  quote = ""
)

if (!metadata_sample_col %in% colnames(metadata)) {
  stop(
    "Metadata file must contain sample column: ",
    metadata_sample_col,
    call. = FALSE
  )
}

metadata[[metadata_sample_col]] <- as.character(metadata[[metadata_sample_col]])
pca_df$sample <- as.character(pca_df$sample)

pca_df <- merge(
  pca_df,
  metadata,
  by.x = "sample",
  by.y = metadata_sample_col,
  all.x = TRUE,
  sort = FALSE
)

# Restore original PCA/sample order after merge.
pca_df <- pca_df[match(rownames(feature_matrix), pca_df$sample), ]

if (!identical(pca_df$sample, rownames(feature_matrix))) {
  stop("pca_df sample order does not match feature_matrix row order.", call. = FALSE)
}

# Fill missing optional categorical metadata if present.
for (col in c(mating_type_col, karyon_col, continent_col)) {
  if (col %in% colnames(pca_df)) {
    pca_df[[col]] <- replace_missing_character(pca_df[[col]])
  }
}

# Handle heterozygosity column robustly.
# If exact heterozygosity_col is absent, try common merge-generated alternatives.
if (!heterozygosity_col %in% colnames(pca_df)) {
  candidate_het_cols <- grep("^Heterozygosity", colnames(pca_df), value = TRUE)
  
  if (length(candidate_het_cols) > 0) {
    heterozygosity_col <- candidate_het_cols[1]
    message("Using heterozygosity column: ", heterozygosity_col)
  }
}

# Accept either unsuffixed metadata names or names created by a previous merge.
continent_candidates <- c(continent_col, paste0(continent_col, ".x"))
continent_col <- continent_candidates[continent_candidates %in% colnames(pca_df)][1]

year_candidates <- c(year_col, paste0(year_col, ".x"))
year_col <- year_candidates[year_candidates %in% colnames(pca_df)][1]

# ------------------------------------------------------------------------------
# Output tables
# ------------------------------------------------------------------------------

write.table(
  pca_df,
  paste0(out_prefix, ".pca_clusters_with_metadata.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  feature_matrix,
  paste0(out_prefix, ".histogram_features.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# ------------------------------------------------------------------------------
# PCA plot: colored by cluster
# ------------------------------------------------------------------------------

p_cluster <- ggplot(
  pca_df,
  aes(x = PC1, y = PC2, color = cluster, size = n_sites)
) +
  geom_point(alpha = 0.85) +
  theme_bw(base_size = 14) +
  labs(
    title = "PCA of allele-balance distributions",
    x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2], 1), "%)"),
    color = "Cluster",
    size = "Het SNPs"
  )

save_plot_pdf_png(
  p_cluster,
  paste0(out_prefix, ".PCA_by_cluster"),
  width = 6,
  height = 5
)

# ------------------------------------------------------------------------------
# PCA plot: colored by continent, if available
# ------------------------------------------------------------------------------

if (!is.na(continent_col)) {
  p_continent <- ggplot(
    pca_df,
    aes(x = PC1, y = PC2, color = .data[[continent_col]], size = n_sites)
  ) +
    geom_point(alpha = 0.85) +
    theme_bw(base_size = 14) +
    labs(
      title = "PCA of allele-balance distributions by Continent",
      x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
      y = paste0("PC2 (", round(var_explained[2], 1), "%)"),
      color = "Continent",
      size = "Het SNPs"
    )
  
  save_plot_pdf_png(
    p_continent,
    paste0(out_prefix, ".PCA_by_Continent"),
    width = 6,
    height = 5
  )
} else {
  warning("Continent metadata column not found; skipping continent PCA plot.")
}

# ------------------------------------------------------------------------------
# PCA plot: colored by karyon, if available
# ------------------------------------------------------------------------------

if (karyon_col %in% colnames(pca_df)) {
  p_karyon <- ggplot(
    pca_df,
    aes_string(x = "PC1", y = "PC2", color = karyon_col, size = "n_sites")
  ) +
    geom_point(alpha = 0.85) +
    theme_bw(base_size = 14) +
    labs(
      title = "PCA of allele-balance distributions by karyon status",
      x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
      y = paste0("PC2 (", round(var_explained[2], 1), "%)"),
      color = "Karyon",
      size = "Het SNPs"
    )
  
  save_plot_pdf_png(
    p_karyon,
    paste0(out_prefix, ".PCA_by_karyon"),
    width = 6,
    height = 5
  )
} else {
  warning("Metadata column not found; skipping karyon PCA plot: ", karyon_col)
}

# ------------------------------------------------------------------------------
# PCA plot: colored by heterozygosity, if available
# ------------------------------------------------------------------------------
# Add collection-year bins
pca_df <- pca_df %>%
  mutate(
    Year = as.numeric(.data[[year_col]]),
    year_bin = case_when(
      is.na(Year) ~ "Unknown",
      Year >= 1960 & Year <= 1969 ~ "1960s",
      Year >= 1970 & Year <= 1979 ~ "1970s",
      Year >= 1980 & Year <= 1989 ~ "1980s",
      Year >= 1990 & Year <= 1999 ~ "1990s",
      Year >= 2000 ~ paste0(
        floor(Year / 5) * 5, "–", floor(Year / 5) * 5 + 4
      ),
      TRUE ~ "Unknown"
    ),
    year_bin = factor(
      year_bin,
      levels = c(
        "1960s", "1970s", "1980s", "1990s",
        paste0(seq(2000, max(Year, na.rm = TRUE), by = 5), "–",
               seq(2000, max(Year, na.rm = TRUE), by = 5) + 4),
        "Unknown"
      )
    )
  )

p_year <- ggplot(
  pca_df,
  aes(x = PC1, y = PC2, color = year_bin, size = n_sites)
) +
  geom_point(alpha = 0.85) +
  scale_color_viridis_d(
    option = "turbo",
    na.value = "grey70"
  ) +
  theme_bw(base_size = 14) +
  labs(
    title = "PCA of allele-balance distributions by collection year",
    x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2], 1), "%)"),
    color = "Collection year",
    size = "Het SNPs"
  )
save_plot_pdf_png(
  p_year,
  paste0(out_prefix, ".PCA_by_collection_year"),
  width = 7,
  height = 5
)
# ------------------------------------------------------------------------------
# Optional interactive PCA plot
# ------------------------------------------------------------------------------
if (make_interactive_plot) {
  if (!requireNamespace("plotly", quietly = TRUE)) {
    warning("plotly is not installed; skipping interactive PCA plot.")
  } else {
    p_interactive <- ggplot(
      pca_df,
      aes(x = PC1, y = PC2, color = cluster, text = sample)
    ) +
      geom_point(aes(size = n_sites), alpha = 0.85) +
      theme_bw(base_size = 14)

    print(plotly::ggplotly(p_interactive, tooltip = "text"))
  }
}


# ------------------------------------------------------------------------------
# Raw density plot
# ------------------------------------------------------------------------------

density_df <- do.call(
  rbind,
  lapply(names(allele_balance_list), function(s) {
    data.frame(
      sample = s,
      allele_balance = allele_balance_list[[s]],
      cluster = pca_df$cluster[pca_df$sample == s],
      stringsAsFactors = FALSE
    )
  })
)

p_density <- ggplot(
  density_df,
  aes(x = allele_balance, group = sample, color = cluster)
) +
  geom_density(alpha = 0.25) +
  theme_bw(base_size = 14) +
  labs(
    title = "Allele-balance density by sample",
    x = "Allele balance",
    y = "Density",
    color = "Cluster"
  )

save_plot_pdf_png(
  p_density,
  paste0(out_prefix, ".density_by_sample"),
  width = 8,
  height = 6
)

# ------------------------------------------------------------------------------
# Per-sample summary statistics
# ------------------------------------------------------------------------------

summary_df <- do.call(
  rbind,
  lapply(names(allele_balance_list), function(s) {
    ab <- allele_balance_list[[s]]
    
    data.frame(
      sample = s,
      n_sites = length(ab),
      mean_ab = mean(ab),
      median_ab = median(ab),
      sd_ab = sd(ab),
      frac_0_2_to_0_8 = mean(ab >= 0.2 & ab <= 0.8),
      frac_0_3_to_0_7 = mean(ab >= 0.3 & ab <= 0.7),
      frac_0_4_to_0_6 = mean(ab >= 0.4 & ab <= 0.6),
      cluster = pca_df$cluster[pca_df$sample == s],
      stringsAsFactors = FALSE
    )
  })
)

summary_df <- merge(
  summary_df,
  pca_df[, c("sample", "PC1", "PC2")],
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

write.table(
  summary_df,
  paste0(out_prefix, ".summary_stats.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

