#!/usr/bin/env Rscript

################################################################################
# binning_utils.R
#
# Fixed-width and adaptive-equal-N temporal binning, as pure, parameterized
# functions (no reliance on global BIN_MODE/FIXED_WIDTH/ADAPTIVE_TARGET_N
# variables, unlike the original standalone version). Used by turnover.R to
# assign isolates to calendar bins before computing bin-to-bin
# virulence-frequency turnover.
#
# Two modes:
#   - "fixed": equal-width calendar bins (e.g. 5-year blocks). REQUIRED for
#     turnover/durability analyses, since lag interpretation depends on
#     equal calendar spacing between consecutive bins.
#   - "adaptive": equal-N sequential bins (every observed year assigned to
#     exactly one bin; a bin can span unsampled or sparsely-sampled years,
#     so calendar width varies bin to bin). Appropriate for descriptive
#     summaries where equal calendar spacing is not required, but NOT
#     valid for anything treating adjacent-bin lags as equal-time steps.
################################################################################

make_bin_fixed <- function(year, width, start = 1980) {
  ifelse(
    is.na(year),
    NA_character_,
    as.character(start + width * floor((year - start) / width))
  )
}

fixed_bin_mid <- function(bin_label, width) {
  as.numeric(bin_label) + width / 2
}

#' Build an adaptive (equal-N, sequential) bin table from observed years.
#'
#' @param years   Numeric vector of observed collection years (NAs are
#'   dropped before binning).
#' @param target_n Target combined isolate count per bin.
#' @return data.frame: bin_id, bin_start, bin_end, n_total, bin_label,
#'   bin_mid, calendar_width.
build_adaptive_bins <- function(years, target_n) {
  years <- years[!is.na(years)]
  tab <- table(years)
  df <- data.frame(year = as.numeric(names(tab)), n = as.numeric(tab))
  df <- df[order(df$year), ]

  bin_id <- integer(nrow(df))
  cur <- 1
  cum <- 0
  for (i in seq_len(nrow(df))) {
    bin_id[i] <- cur
    cum <- cum + df$n[i]
    if (cum >= target_n && i < nrow(df)) {
      cur <- cur + 1
      cum <- 0
    }
  }
  df$bin_id <- bin_id

  # Merge a trailing severely under-filled bin into the previous bin.
  last_bin <- max(df$bin_id)
  if (last_bin > 1 && sum(df$n[df$bin_id == last_bin]) < target_n / 2) {
    df$bin_id[df$bin_id == last_bin] <- last_bin - 1
  }

  agg <- aggregate(n ~ bin_id, data = df, FUN = sum)
  names(agg)[2] <- "n_total"

  bounds <- do.call(rbind, lapply(split(df, df$bin_id), function(d) {
    data.frame(
      bin_id = d$bin_id[1], bin_start = min(d$year), bin_end = max(d$year)
    )
  }))

  out <- merge(bounds, agg, by = "bin_id")
  out <- out[order(out$bin_id), ]
  out$bin_label <- paste0(out$bin_start, "-", out$bin_end)
  out$bin_mid <- (out$bin_start + out$bin_end) / 2
  out$calendar_width <- out$bin_end - out$bin_start + 1
  rownames(out) <- NULL
  out
}

apply_adaptive_bins <- function(year_vec, bin_table) {
  vapply(
    year_vec,
    function(y) {
      if (is.na(y)) return(NA_character_)
      hit <- which(y >= bin_table$bin_start & y <= bin_table$bin_end)
      if (length(hit) == 0) return(NA_character_)
      bin_table$bin_label[hit[1]]
    },
    character(1)
  )
}

#' Assign bin labels to a vector of years.
#'
#' @param years Numeric vector of years.
#' @param mode  "fixed" or "adaptive".
#' @param width Bin width in years (fixed mode only).
#' @param adaptive_bin_table Precomputed table from build_adaptive_bins()
#'   (adaptive mode only) -- build this ONCE from the combined/relevant
#'   population and reuse for every region, so regional trajectories share
#'   identical bin boundaries.
get_bin_label <- function(
  years, mode = c("fixed", "adaptive"), width = NULL, adaptive_bin_table = NULL
) {
  mode <- match.arg(mode)
  if (mode == "fixed") {
    if (is.null(width)) stop("width is required for mode = 'fixed'.")
    return(make_bin_fixed(years, width = width))
  }
  if (is.null(adaptive_bin_table)) {
    stop("adaptive_bin_table is required for mode = 'adaptive'.")
  }
  apply_adaptive_bins(years, adaptive_bin_table)
}

get_bin_mid <- function(
  bin_label, mode = c("fixed", "adaptive"), width = NULL,
  adaptive_bin_table = NULL
) {
  mode <- match.arg(mode)
  if (mode == "fixed") {
    if (is.null(width)) stop("width is required for mode = 'fixed'.")
    return(fixed_bin_mid(bin_label, width))
  }
  if (is.null(adaptive_bin_table)) {
    stop("adaptive_bin_table is required for mode = 'adaptive'.")
  }
  adaptive_bin_table$bin_mid[match(bin_label, adaptive_bin_table$bin_label)]
}

get_bin_index <- function(
  bin_label, mode = c("fixed", "adaptive"), width = NULL,
  adaptive_bin_table = NULL
) {
  mode <- match.arg(mode)
  if (mode == "fixed") {
    if (is.null(width)) stop("width is required for mode = 'fixed'.")
    return(as.integer((as.numeric(bin_label) - 1980) / width) + 1L)
  }
  if (is.null(adaptive_bin_table)) {
    stop("adaptive_bin_table is required for mode = 'adaptive'.")
  }
  adaptive_bin_table$bin_id[match(bin_label, adaptive_bin_table$bin_label)]
}
