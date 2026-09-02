#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[[1]] else "34_30-142.comparison.tsv"
output_file <- if (length(args) >= 2) args[[2]] else "allele_balance_residuals.pdf"

data <- read.delim(input_file, header = TRUE, check.names = FALSE)

if (!"AB_diff" %in% names(data)) {
  stop("Input table must contain an 'AB_diff' column.")
}

q95 <- quantile(abs(data$AB_diff), probs = 0.95, na.rm = TRUE)

p <- ggplot(data, aes(x = AB_diff)) +
  annotate(
    "rect",
    xmin = -q95,
    xmax = q95,
    ymin = -Inf,
    ymax = Inf,
    alpha = 0.12
  ) +
  geom_histogram(
    aes(y = after_stat(density)),
    binwidth = 0.02,
    boundary = 0,
    closed = "left",
    fill = "grey70",
    color = "grey35",
    linewidth = 0.15
  ) +
  geom_density(linewidth = 1.1, adjust = 2.0) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  theme_bw(base_size = 14) +
  coord_cartesian(
    xlim = c(-0.8, 0.8),
    ylim = c(0, 5)
  ) +
  labs(
    title = "Allele-balance difference",
    subtitle = "Observed heterokaryon versus synthetic homokaryon mixture",
    x = expression(Delta * " allele balance"),
    y = "Density"
  )

ggsave(output_file, p, width = 7, height = 5, units = "in")
