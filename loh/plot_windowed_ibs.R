#!/usr/bin/env Rscript
#
# plot_windowed_ibs.R
#
# Plot windowed 1-IBS across a chromosome for two isolate-pair comparisons,
# with shared-LOH-track shading.
#
# This version keeps a complete regular window grid across the requested
# plotting range. Windows with too few jointly callable SNPs are retained with
# mean_ibs = NA, so lines break across filtered or data-poor regions instead
# of connecting directly across them.
#
# Input: per-site TSV(.gz) files written by calculate_windowed_ibs.py with
# --write-site-level, containing:
#   chrom, pos, <sampleA>_dosage, <sampleB>_dosage, ...
#
# Per-site 1-IBS is:
#   abs(dosage_a - dosage_b) / 2
#
# Usage:
#   Rscript plot_windowed_ibs.R \
#     --sites-a results/loh_pairwise.115_vs_12165.sites.tsv.gz \
#     --sites-b results/loh_pairwise.115_vs_12174.sites.tsv.gz \
#     --label-a "115 vs. 12165 (within LDG5)" \
#     --label-b "115 vs. 12174 (LDG5 vs LDG19)" \
#     --shade-bed results/loh_pairwise.overlap_115_12174.bed \
#     --shade-label "Shared LOH track" \
#     --window-bp 10000 \
#     --min-sites-per-window 50 \
#     --xlim-mb 0,6.1 \
#     --out results/chr12_windowed_ibs.pdf
#
# No non-base dependencies required.

parse_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    arg <- args[[i]]
    if (!startsWith(arg, "--")) {
      i <- i + 1
      next
    }
    key <- sub("^--", "", arg)
    if (grepl("=", key, fixed = TRUE)) {
      parts <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[parts[[1]]]] <- paste(parts[-1], collapse = "=")
      i <- i + 1
    } else if (i < length(args) && !startsWith(args[[i + 1]], "--")) {
      out[[key]] <- args[[i + 1]]
      i <- i + 2
    } else {
      out[[key]] <- TRUE
      i <- i + 1
    }
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
required <- c("sites-a", "sites-b", "out")
missing <- setdiff(required, names(args))
if (length(missing) > 0) {
  stop(
    "Missing required argument(s): --",
    paste(missing, collapse = ", --"),
    "\n\nSee the script header for full usage.",
    call. = FALSE
  )
}

sites_a_path <- args[["sites-a"]]
sites_b_path <- args[["sites-b"]]
label_a <- if (!is.null(args[["label-a"]])) args[["label-a"]] else "pair A"
label_b <- if (!is.null(args[["label-b"]])) args[["label-b"]] else "pair B"
color_a <- if (!is.null(args[["color-a"]])) args[["color-a"]] else "#E76F8A"
color_b <- if (!is.null(args[["color-b"]])) args[["color-b"]] else "#315F9B"
shade_bed_path <- args[["shade-bed"]]
shade_label <- if (!is.null(args[["shade-label"]])) args[["shade-label"]] else "Shared LOH track"
shade_color <- if (!is.null(args[["shade-color"]])) args[["shade-color"]] else "#DCE8B5"
window_bp <- as.numeric(if (!is.null(args[["window-bp"]])) args[["window-bp"]] else 30000)
min_sites <- as.numeric(if (!is.null(args[["min-sites-per-window"]])) args[["min-sites-per-window"]] else 5)
out_path <- args[["out"]]
xlim_mb_arg <- args[["xlim-mb"]]
width_in <- as.numeric(if (!is.null(args[["width"]])) args[["width"]] else 7)
height_in <- as.numeric(if (!is.null(args[["height"]])) args[["height"]] else 2.6)

if (!is.finite(window_bp) || window_bp <= 0) {
  stop("--window-bp must be a positive number.", call. = FALSE)
}
if (!is.finite(min_sites) || min_sites < 1) {
  stop("--min-sites-per-window must be at least 1.", call. = FALSE)
}

read_sites <- function(path) {
  if (!file.exists(path)) {
    stop("Input file not found: ", path, call. = FALSE)
  }
  connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzfile(path, open = "rt")
  } else {
    file(path, open = "rt")
  }
  on.exit({
    if (isOpen(connection)) close(connection)
  }, add = TRUE)
  df <- read.delim(connection, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  required_columns <- c("chrom", "pos")
  absent <- setdiff(required_columns, names(df))
  if (length(absent) > 0) {
    stop(
      "Input is missing required column(s): ",
      paste(absent, collapse = ", "),
      " in ", path,
      call. = FALSE
    )
  }
  dosage_columns <- grep("_dosage$", names(df), value = TRUE)
  if (length(dosage_columns) != 2) {
    stop(
      "Expected exactly two '*_dosage' columns in ", path,
      "; found: ", paste(dosage_columns, collapse = ", "),
      call. = FALSE
    )
  }
  out <- data.frame(
    chrom = as.character(df$chrom),
    pos = suppressWarnings(as.numeric(df$pos)),
    dosage_a = suppressWarnings(as.numeric(df[[dosage_columns[[1]]]])),
    dosage_b = suppressWarnings(as.numeric(df[[dosage_columns[[2]]]])),
    stringsAsFactors = FALSE
  )
  out <- out[is.finite(out$pos), , drop = FALSE]
  if (!nrow(out)) stop("No valid genomic positions found in ", path, call. = FALSE)
  out
}

message("Reading: ", sites_a_path)
sites_a <- read_sites(sites_a_path)
message("Reading: ", sites_b_path)
sites_b <- read_sites(sites_b_path)

chrom_a <- unique(sites_a$chrom)
chrom_b <- unique(sites_b$chrom)
if (length(chrom_a) != 1) {
  stop("Expected one chromosome in ", sites_a_path, "; found: ", paste(chrom_a, collapse = ", "), call. = FALSE)
}
if (length(chrom_b) != 1) {
  stop("Expected one chromosome in ", sites_b_path, "; found: ", paste(chrom_b, collapse = ", "), call. = FALSE)
}
if (!identical(chrom_a, chrom_b)) {
  stop("The two site files contain different chromosomes: ", chrom_a, " versus ", chrom_b, call. = FALSE)
}
chrom <- chrom_a[[1]]

if (!is.null(xlim_mb_arg)) {
  xlim <- suppressWarnings(as.numeric(strsplit(xlim_mb_arg, ",", fixed = TRUE)[[1]]))
  if (length(xlim) != 2 || any(!is.finite(xlim)) || xlim[[2]] <= xlim[[1]]) {
    stop("--xlim-mb must contain two increasing numbers, e.g. 0,6.1", call. = FALSE)
  }
  plot_start_bp <- floor(xlim[[1]] * 1e6)
  plot_end_bp <- ceiling(xlim[[2]] * 1e6)
} else {
  plot_start_bp <- 0
  maximum_position <- max(c(sites_a$pos, sites_b$pos), na.rm = TRUE)
  plot_end_bp <- ceiling(maximum_position / window_bp) * window_bp
  xlim <- c(plot_start_bp, plot_end_bp) / 1e6
}

windowed_ibs <- function(df, window_bp, min_sites, start_bp, end_bp) {
  if (!is.finite(start_bp) || !is.finite(end_bp) || end_bp <= start_bp) {
    stop("Invalid plotting range passed to windowed_ibs().", call. = FALSE)
  }

  df <- df[
    df$pos >= start_bp + 1 & df$pos <= end_bp,
    ,
    drop = FALSE
  ]

  first_window_index <- floor(start_bp / window_bp)
  last_window_index <- floor((end_bp - 1) / window_bp)
  all_window_indices <- seq(first_window_index, last_window_index)

  out <- data.frame(
    window_index = all_window_indices,
    window_start = all_window_indices * window_bp,
    window_end = pmin((all_window_indices + 1) * window_bp, end_bp),
    mean_ibs = NA_real_,
    n_sites = 0L,
    stringsAsFactors = FALSE
  )

  callable <- !is.na(df$dosage_a) & !is.na(df$dosage_b)

  if (any(callable)) {
    callable_df <- df[callable, , drop = FALSE]
    callable_df$window_index <- floor((callable_df$pos - 1) / window_bp)
    callable_df$site_ibs <- abs(callable_df$dosage_a - callable_df$dosage_b) / 2

    aggregate_sum <- tapply(callable_df$site_ibs, callable_df$window_index, sum)
    aggregate_n <- tapply(callable_df$site_ibs, callable_df$window_index, length)

    result_indices <- as.integer(names(aggregate_n))
    output_rows <- match(result_indices, out$window_index)
    valid_match <- !is.na(output_rows)
    output_rows <- output_rows[valid_match]
    result_indices <- result_indices[valid_match]

    out$n_sites[output_rows] <- as.integer(aggregate_n[as.character(result_indices)])
    out$mean_ibs[output_rows] <-
      as.numeric(aggregate_sum[as.character(result_indices)]) /
      as.numeric(aggregate_n[as.character(result_indices)])
  }

  out$mean_ibs[out$n_sites < min_sites] <- NA_real_
  out[order(out$window_start), , drop = FALSE]
}

win_a <- windowed_ibs(sites_a, window_bp, min_sites, plot_start_bp, plot_end_bp)
win_b <- windowed_ibs(sites_b, window_bp, min_sites, plot_start_bp, plot_end_bp)
win_a$mb <- (win_a$window_start + win_a$window_end) / 2 / 1e6
win_b$mb <- (win_b$window_start + win_b$window_end) / 2 / 1e6

read_bed <- function(path) {
  if (is.null(path)) return(NULL)
  if (!file.exists(path)) stop("BED file not found: ", path, call. = FALSE)
  df <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  if (ncol(df) < 3) stop("BED file requires at least three columns: ", path, call. = FALSE)
  df <- df[, seq_len(3), drop = FALSE]
  names(df) <- c("chrom", "start", "end")
  df$chrom <- as.character(df$chrom)
  df$start <- suppressWarnings(as.numeric(df$start))
  df$end <- suppressWarnings(as.numeric(df$end))
  df <- df[
    df$chrom == chrom & is.finite(df$start) & is.finite(df$end) & df$end > df$start,
    ,
    drop = FALSE
  ]
  df
}

shade <- NULL
if (!is.null(shade_bed_path) && file.exists(shade_bed_path) && file.info(shade_bed_path)$size > 0) {
  shade <- read_bed(shade_bed_path)
  if (nrow(shade)) {
    shade$start_mb <- shade$start / 1e6
    shade$end_mb <- shade$end / 1e6
  } else {
    shade <- NULL
    message("Note: --shade-bed contained no valid ", chrom, " intervals; no shading will be drawn.")
  }
} else if (!is.null(shade_bed_path)) {
  message("Note: --shade-bed was supplied but is missing or empty (", shade_bed_path, "); no shading will be drawn.")
}

extension <- tolower(tools::file_ext(out_path))
if (extension == "pdf") {
  pdf(out_path, width = width_in, height = height_in)
} else if (extension == "png") {
  png(out_path, width = width_in, height = height_in, units = "in", res = 300)
} else {
  stop("--out must end in .pdf or .png", call. = FALSE)
}

par(mar = c(3.5, 4, 1, 8), xaxs = "i", yaxs = "i", bty = "n")
plot(
  NA, NA,
  xlim = xlim,
  ylim = c(0, 1),
  xlab = paste0("Chromosome ", sub("^Chr", "", chrom), " position (Mb)"),
  ylab = "Windowed\n1 - IBS",
  axes = FALSE
)
axis(1, at = pretty(xlim), lwd = 1, lwd.ticks = 1)
axis(2, at = seq(0, 1, 0.25), las = 1, lwd = 1, lwd.ticks = 1)

if (!is.null(shade)) {
  user_coordinates <- par("usr")
  for (i in seq_len(nrow(shade))) {
    rect(
      xleft = shade$start_mb[[i]],
      xright = shade$end_mb[[i]],
      ybottom = user_coordinates[[3]],
      ytop = user_coordinates[[4]],
      col = shade_color,
      border = NA
    )
  }
  axis(1, at = pretty(xlim), lwd = 1, lwd.ticks = 1)
  axis(2, at = seq(0, 1, 0.25), las = 1, lwd = 1, lwd.ticks = 1)
}

box(bty = "l")

# Explicit NA windows in mean_ibs break the line automatically.
lines(win_b$mb, win_b$mean_ibs, col = color_b, lwd = 1.4)
lines(win_a$mb, win_a$mean_ibs, col = color_a, lwd = 1.4)

legend_labels <- c(label_b, label_a)
legend_colors <- c(color_b, color_a)
legend_line_types <- c(1, 1)
if (!is.null(shade)) {
  legend_labels <- c(shade_label, legend_labels)
  legend_colors <- c(shade_color, legend_colors)
  legend_line_types <- c(NA, legend_line_types)
}

par(xpd = TRUE)
legend(
  x = xlim[[2]] + diff(xlim) * 0.02,
  y = 1,
  legend = legend_labels,
  col = legend_colors,
  lty = legend_line_types,
  pch = ifelse(is.na(legend_line_types), 15, NA),
  lwd = ifelse(is.na(legend_line_types), NA, 1.4),
  bty = "n",
  cex = 0.75,
  seg.len = 1.5
)
par(xpd = FALSE)

dev.off()
message("Wrote: ", out_path)

table_path <- sub("\\.(pdf|png)$", ".windowed_ibs.tsv", out_path, ignore.case = TRUE)
win_a$pair <- label_a
win_b$pair <- label_b
combined <- rbind(
  win_a[, c("pair", "window_start", "window_end", "mb", "n_sites", "mean_ibs")],
  win_b[, c("pair", "window_start", "window_end", "mb", "n_sites", "mean_ibs")]
)
write.table(
  combined,
  table_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)
message("Wrote: ", table_path)

for (label in c(label_a, label_b)) {
  rows <- combined$pair == label
  total_windows <- sum(rows)
  plotted_windows <- sum(is.finite(combined$mean_ibs[rows]))
  message(sprintf(
    "%s: plotted %d of %d windows; %d windows retained as gaps.",
    label,
    plotted_windows,
    total_windows,
    total_windows - plotted_windows
  ))
}
