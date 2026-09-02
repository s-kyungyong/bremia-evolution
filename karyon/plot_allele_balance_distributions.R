#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
})

# -----------------------------
# User settings
# -----------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop(
    "Usage: Rscript plot_allele_balance_distributions.R <allele-balance.tsv> [output-prefix]",
    call. = FALSE
  )
}

input_file <- args[[1]]
isolate <- sub(
  "\\.biallelic_het_snps\\.AD10\\.allele_balance\\.tsv$",
  "",
  basename(input_file)
)
out_prefix <- if (length(args) >= 2) args[[2]] else paste0(isolate, ".allele_balance")

binwidth <- 0.025

# Set to TRUE to focus plot on 0.2–0.8
filter_to_central_range <- FALSE
ab_min <- 0.2
ab_max <- 0.8

# -----------------------------
# Read data
# -----------------------------

data <- read_tsv(input_file, show_col_types = FALSE)

if (!"allele_balance" %in% colnames(data)) {
  stop("Input file must contain an allele_balance column.", call. = FALSE)
}

data <- data %>%
  mutate(allele_balance = as.numeric(allele_balance)) %>%
  filter(!is.na(allele_balance), allele_balance >= 0, allele_balance <= 1)

if (filter_to_central_range) {
  data_plot <- data %>%
    filter(allele_balance >= ab_min, allele_balance <= ab_max)
  
  plot_xlim <- c(ab_min, ab_max)
  plot_title <- paste0(
    "Allele-balance distribution: ",
    ab_min,
    "–",
    ab_max
  )
  out_file_prefix <- paste0(out_prefix, ".AB", ab_min, "_", ab_max)
} else {
  data_plot <- data
  plot_xlim <- c(0, 1)
  plot_title <- "Allele-balance distribution: full 0–1 range"
  out_file_prefix <- paste0(out_prefix, ".AB0_1")
}

# -----------------------------
# Plot
# -----------------------------
p_full <- ggplot(data, aes(x = allele_balance)) +
  annotate(
    "rect",
    xmin = 0.2, xmax = 0.8,
    ymin = -Inf, ymax = Inf,
    alpha = 0.12
  ) +
  geom_histogram(
    aes(y = after_stat(density)),
    binwidth = binwidth,
    boundary = 0,
    closed = "left",
    fill = "grey70",
    color = "grey35",
    linewidth = 0.15
  ) +
  geom_density(
    linewidth = 1.1,
    adjust = 2.0
  ) +
  theme_bw(base_size = 14) +
  coord_cartesian(
    xlim = c(0, 1),
    ylim = c(0, 5)
  ) +
  labs(
    title = "Allele-balance distribution",
    subtitle = isolate,
    x = "Allele balance: ALT / (REF + ALT)",
    y = "Density"
  )

print(p_full)




ggsave(
  paste0(out_file_prefix, ".histogram.pdf"),
  p_full,
  width = 6,
  height = 5,
  units = "in"
)

