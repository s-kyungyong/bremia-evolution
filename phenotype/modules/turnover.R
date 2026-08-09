#!/usr/bin/env Rscript

################################################################################
# turnover.R
#
# Temporal turnover in virulence-phenotype frequency: bins isolates by
# collection year, computes each cultivar's virulence frequency per
# region-bin, then computes Bray-Curtis dissimilarity between consecutive
# bins. Operates on the BINARY encoding (virulent/avirulent).
#
# Incorporates a full round of external review on top of earlier
# robustness checks. Summary of what changed and why:
#   1. Bray-Curtis depends on baseline virulence frequency, not just
#      absolute change -- mean_abs_freq_change is retained so both can be
#      compared (check_metric_agreement()).
#   2. Different transitions can rest on different, non-overlapping
#      cultivar sets, since the differential panel changed over time --
#      find_common_panel()/check_common_panel_coverage() enable a
#      fixed-panel primary analysis alongside the existing
#      pairwise-shared-cultivars approach.
#   3. FIXED: the original permutation test permuted whole isolate ROWS,
#      which moves each isolate's scored-cultivar set between pseudo-bins
#      along with it -- since panel coverage correlates with year, the
#      shared-cultivar set could differ from replicate to replicate and
#      from the observed statistic. permute_turnover_significance() now
#      fixes the cultivar set ONCE from the observed bins, then permutes
#      each cultivar's scored responses separately (preserving each bin's
#      actual scored count per cultivar). Validated against ground-truth
#      scenarios (real shift = significant; no true difference + small N
#      = not significant; panel-heterogeneity scenario where truly-shared
#      cultivars have identical true frequency = correctly not
#      significant).
#   4. FDR correction across the many transitions tested (add_fdr_correction()).
#   5. Episodicity was previously only assessed by eye -- compute_episodicity()
#      and the bootstrap helpers now quantify temporal unevenness directly.
#      Series-length-dependent fixed top-k concentration has been replaced
#      by top-FRACTION concentration and Gini inequality, which are directly
#      comparable between Europe and USA even when they have different
#      numbers of retained transitions.
#   6. annualized_turnover added as a sensitivity column, alongside the
#      existing require_equal_calendar_gap enforcement.
#   7. balanced_resample_turnover() equalizes precision across transitions
#      of very different total N, analogous to the balanced subsampling
#      used for PERMDISP/pairwise Gower elsewhere in this project, and now
#      reports how many cultivars actually support each resampled estimate.
#   8. Defensive fixes: rownames(X) fallback, input validation, bin_lookup
#      joined on (region, bin_label) rather than bin_label alone, plotting
#      uses the transition midpoint rather than bin_mid_from.
#
# Pure functions only; no file I/O. Requires: dplyr, tidyr, purrr, tibble.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
})

################################################################################
# Core computation
################################################################################

compute_freq_by_bin <- function(
  X,
  meta,
  bin_label,
  bin_mid,
  bin_index,
  min_isolates_per_bin_cultivar = 5
) {
  stopifnot(
    nrow(X) == nrow(meta),
    length(bin_label) == nrow(X),
    "region" %in% names(meta),
    all(X[!is.na(X)] %in% c(0, 1))
  )

  isolate_id <- if (!is.null(rownames(X))) {
    rownames(X)
  } else if ("isolate_id" %in% names(meta)) {
    as.character(meta$isolate_id)
  } else {
    as.character(seq_len(nrow(X)))
  }

  bin_lookup <- tibble(
    region = meta$region, bin_label = bin_label,
    bin_mid = bin_mid, bin_index = bin_index
  ) %>%
    filter(!is.na(bin_label)) %>%
    distinct() %>%
    group_by(region, bin_label) %>%
    filter(n_distinct(bin_mid) == 1, n_distinct(bin_index) == 1) %>%
    ungroup()

  as.data.frame(X) %>%
    mutate(
      isolate_id = isolate_id,
      region = meta$region,
      bin_label = bin_label
    ) %>%
    filter(!is.na(region), !is.na(bin_label)) %>%
    pivot_longer(
      cols = -c(isolate_id, region, bin_label),
      names_to = "Cultivar",
      values_to = "Virulent"
    ) %>%
    filter(!is.na(Virulent)) %>%
    group_by(region, bin_label, Cultivar) %>%
    summarise(n = n(), freq = mean(Virulent), .groups = "drop") %>%
    filter(n >= min_isolates_per_bin_cultivar) %>%
    left_join(bin_lookup, by = c("region", "bin_label"))
}

compute_turnover <- function(
  reg_name,
  freq_table,
  min_shared_cultivars = 5,
  require_equal_calendar_gap = FALSE,
  fixed_width = NULL
) {
  df <- freq_table %>% filter(region == reg_name)
  if (nrow(df) == 0) return(tibble())

  wide <- df %>%
    select(bin_label, bin_mid, bin_index, Cultivar, freq) %>%
    pivot_wider(names_from = Cultivar, values_from = freq) %>%
    arrange(bin_index)

  if (nrow(wide) < 2) return(tibble())

  mat <- as.matrix(wide[, -(1:3), drop = FALSE])
  rownames(mat) <- wide$bin_label
  bin_mids <- wide$bin_mid
  bin_indices <- wide$bin_index

  map_dfr(seq_len(nrow(mat) - 1), function(i) {
    calendar_gap <- bin_mids[i + 1] - bin_mids[i]
    index_gap <- bin_indices[i + 1] - bin_indices[i]

    if (index_gap != 1) return(NULL)
    if (require_equal_calendar_gap) {
      if (is.null(fixed_width)) {
        stop("fixed_width is required when require_equal_calendar_gap = TRUE.")
      }
      if (!isTRUE(all.equal(calendar_gap, fixed_width))) return(NULL)
    }

    a <- mat[i, ]
    b <- mat[i + 1, ]
    shared <- which(!is.na(a) & !is.na(b))
    if (length(shared) < min_shared_cultivars) return(NULL)

    denom <- sum(a[shared] + b[shared])
    bray_curtis <- if (denom == 0) {
      0
    } else {
      sum(abs(a[shared] - b[shared])) / denom
    }

    tibble(
      region = reg_name,
      bin_from = rownames(mat)[i],
      bin_to = rownames(mat)[i + 1],
      bin_index_from = bin_indices[i],
      bin_index_to = bin_indices[i + 1],
      bin_mid_from = bin_mids[i],
      bin_mid_to = bin_mids[i + 1],
      transition_mid = (bin_mids[i] + bin_mids[i + 1]) / 2,
      calendar_gap_years = calendar_gap,
      annualized_turnover = if (calendar_gap > 0) bray_curtis / calendar_gap else NA_real_,
      n_shared_cultivars = length(shared),
      turnover_bray_curtis = bray_curtis,
      mean_abs_freq_change = mean(abs(a[shared] - b[shared]))
    )
  })
}

compute_turnover_all <- function(
  freq_table, regions = c("Europe", "USA"), ...
) {
  bind_rows(lapply(regions, compute_turnover, freq_table = freq_table, ...))
}

check_metric_agreement <- function(turnover_df) {
  do.call(rbind, lapply(unique(turnover_df$region), function(reg) {
    df <- turnover_df %>% filter(region == reg)
    if (nrow(df) < 4) {
      return(data.frame(region = reg, n = nrow(df), spearman_rho = NA_real_, p_value = NA_real_))
    }
    test <- suppressWarnings(
      cor.test(df$turnover_bray_curtis, df$mean_abs_freq_change, method = "spearman")
    )
    data.frame(
      region = reg, n = nrow(df),
      spearman_rho = unname(test$estimate), p_value = test$p.value
    )
  }))
}

################################################################################
# Coverage filtering
################################################################################

filter_bins_by_min_isolates <- function(meta, bin_label, min_isolates = 20) {
  counts <- tibble(region = meta$region, bin_label = bin_label) %>%
    filter(!is.na(bin_label)) %>%
    count(region, bin_label, name = "n_isolates") %>%
    mutate(keep = n_isolates >= min_isolates)

  keep_keys <- counts %>%
    filter(keep) %>%
    mutate(key = paste(region, bin_label)) %>%
    pull(key)

  isolate_key <- paste(meta$region, bin_label)
  bin_label_filtered <- ifelse(
    isolate_key %in% keep_keys, bin_label, NA_character_
  )

  list(bin_label = bin_label_filtered, counts = counts)
}

################################################################################
# Fixed common-panel hierarchy
################################################################################

#' Cultivars with at least min_isolates_per_bin_cultivar non-missing
#' scores in EVERY (region, bin) combination present -- not every pooled
#' bin. This matters specifically when region_filter = NULL: grouping by
#' bin_label alone would let a cultivar pass "both_regions_combined"
#' purely because one region had ample isolates in a given year even if
#' the other had almost none, which defeats the purpose of a panel usable
#' for both regions. Requiring every (region, bin) combination is
#' mathematically equivalent to intersecting the region-specific panels.
find_common_panel <- function(
  X, meta, bin_label, min_isolates_per_bin_cultivar = 5, region_filter = NULL
) {
  keep_rows <- !is.na(bin_label)
  if (!is.null(region_filter)) {
    keep_rows <- keep_rows & meta$region == region_filter
  }
  X_use <- X[keep_rows, , drop = FALSE]
  bins_use <- bin_label[keep_rows]
  region_use <- as.character(meta$region[keep_rows])

  group_key <- paste(region_use, bins_use, sep = "___")
  groups <- unique(group_key)
  if (length(groups) == 0) return(character(0))

  coverage_per_group <- sapply(groups, function(g) {
    colSums(!is.na(X_use[group_key == g, , drop = FALSE])) >=
      min_isolates_per_bin_cultivar
  })
  if (is.null(dim(coverage_per_group))) {
    names(coverage_per_group)[coverage_per_group]
  } else {
    rownames(coverage_per_group)[apply(coverage_per_group, 1, all)]
  }
}

check_common_panel_coverage <- function(
  X, meta, bin_label, min_isolates_per_bin_cultivar = 5
) {
  data.frame(
    scope = c("both_regions_combined", "europe_only", "usa_only"),
    n_cultivars = c(
      length(find_common_panel(X, meta, bin_label, min_isolates_per_bin_cultivar, NULL)),
      length(find_common_panel(X, meta, bin_label, min_isolates_per_bin_cultivar, "Europe")),
      length(find_common_panel(X, meta, bin_label, min_isolates_per_bin_cultivar, "USA"))
    )
  )
}

################################################################################
# Per-transition permutation significance (FIXED design)
################################################################################

permute_turnover_significance <- function(
  X,
  meta,
  bin_label,
  turnover_df,
  min_isolates_per_bin_cultivar = 5,
  min_shared_cultivars = 5,
  n_perm = 999,
  alpha = 0.05,
  seed = 1
) {
  set.seed(seed)

  p_perm <- vapply(seq_len(nrow(turnover_df)), function(i) {
    row <- turnover_df[i, ]
    idx_from <- which(meta$region == row$region & bin_label == row$bin_from)
    idx_to   <- which(meta$region == row$region & bin_label == row$bin_to)

    if (length(idx_from) < 2 || length(idx_to) < 2) return(NA_real_)

    a_mat <- X[idx_from, , drop = FALSE]
    b_mat <- X[idx_to, , drop = FALSE]

    a_n <- colSums(!is.na(a_mat))
    b_n <- colSums(!is.na(b_mat))

    shared <- which(
      a_n >= min_isolates_per_bin_cultivar &
        b_n >= min_isolates_per_bin_cultivar
    )
    if (length(shared) < min_shared_cultivars) return(NA_real_)

    pools <- lapply(shared, function(j) {
      a_obs <- a_mat[!is.na(a_mat[, j]), j]
      b_obs <- b_mat[!is.na(b_mat[, j]), j]
      list(pool = c(a_obs, b_obs), n_a = length(a_obs))
    })

    null_vals <- vapply(seq_len(n_perm), function(k) {
      freqs <- vapply(pools, function(p) {
        shuffled <- sample(p$pool)
        c(
          mean(shuffled[seq_len(p$n_a)]),
          mean(shuffled[(p$n_a + 1):length(shuffled)])
        )
      }, numeric(2))
      a_freq <- freqs[1, ]
      b_freq <- freqs[2, ]
      denom <- sum(a_freq + b_freq)
      if (denom == 0) return(0)
      sum(abs(a_freq - b_freq)) / denom
    }, numeric(1))

    (sum(null_vals >= row$turnover_bray_curtis) + 1) / (n_perm + 1)
  }, numeric(1))

  turnover_df$p_perm <- p_perm
  turnover_df$significant <- turnover_df$p_perm < alpha
  turnover_df
}

add_fdr_correction <- function(turnover_tested, alpha = 0.05) {
  turnover_tested %>%
    group_by(region) %>%
    mutate(
      p_adj_fdr = p.adjust(p_perm, method = "BH"),
      significant_fdr = p_adj_fdr < alpha
    ) %>%
    ungroup()
}

################################################################################
# Episodicity helpers
################################################################################

#' Gini coefficient for a non-negative numeric vector.
#'
#' Returns 0 when all values are zero (perfectly even at zero turnover),
#' and NA for empty/non-finite input.
gini_nonnegative <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  if (any(x < 0)) stop("gini_nonnegative requires x >= 0.")
  if (all(x == 0)) return(0)

  x <- sort(x)
  n <- length(x)
  (2 * sum(seq_len(n) * x) / (n * sum(x))) - (n + 1) / n
}

#' Fraction of total turnover concentrated in the largest fixed FRACTION
#' of transitions. Unlike a fixed top-k statistic, this is comparable
#' between series with different numbers of transitions.
top_fraction_concentration <- function(x, top_fraction = 0.10) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  if (top_fraction <= 0 || top_fraction > 1) {
    stop("top_fraction must be in (0, 1].")
  }
  total <- sum(x)
  if (total == 0) return(0)

  n_top <- max(1L, ceiling(length(x) * top_fraction))
  sum(sort(x, decreasing = TRUE)[seq_len(n_top)]) / total
}

################################################################################
# Regional episodicity
################################################################################

compute_episodicity <- function(turnover_df, top_fraction = 0.10) {
  turnover_df <- turnover_df %>%
    filter(is.finite(turnover_bray_curtis))

  turnover_df %>%
    group_by(region) %>%
    summarise(
      n_transitions = n(),
      mean_turnover = mean(turnover_bray_curtis),
      variance = var(turnover_bray_curtis),
      mad = mad(turnover_bray_curtis),
      max_turnover = max(turnover_bray_curtis),
      cv = ifelse(
        mean(turnover_bray_curtis) > 0,
        sd(turnover_bray_curtis) / mean(turnover_bray_curtis),
        NA_real_
      ),
      gini = gini_nonnegative(turnover_bray_curtis),
      concentration_top_fraction =
        top_fraction_concentration(turnover_bray_curtis, top_fraction),
      top_fraction = top_fraction,
      .groups = "drop"
    )
}

bootstrap_episodicity_difference <- function(
  turnover_df,
  top_fraction = 0.10,
  n_boot = 999,
  metric = c(
    "gini", "concentration_top_fraction",
    "variance", "cv", "mad", "max_turnover"
  ),
  seed = 1
) {
  metric <- match.arg(metric)
  set.seed(seed)

  compute_metric <- function(x) {
    switch(
      metric,
      gini = gini_nonnegative(x),
      concentration_top_fraction =
        top_fraction_concentration(x, top_fraction),
      variance = var(x),
      cv = if (mean(x) > 0) sd(x) / mean(x) else NA_real_,
      mad = mad(x),
      max_turnover = max(x)
    )
  }

  eu_vals <- turnover_df$turnover_bray_curtis[turnover_df$region == "Europe"]
  us_vals <- turnover_df$turnover_bray_curtis[turnover_df$region == "USA"]

  if (length(eu_vals) < 2 || length(us_vals) < 2) {
    stop("Need at least two transitions in each region for episodicity bootstrap.")
  }

  obs_diff <- compute_metric(us_vals) - compute_metric(eu_vals)

  boot_diffs <- vapply(seq_len(n_boot), function(i) {
    eu_boot <- sample(eu_vals, length(eu_vals), replace = TRUE)
    us_boot <- sample(us_vals, length(us_vals), replace = TRUE)
    compute_metric(us_boot) - compute_metric(eu_boot)
  }, numeric(1))

  boot_diffs <- boot_diffs[is.finite(boot_diffs)]

  data.frame(
    metric = metric,
    top_fraction = top_fraction,
    observed_difference_usa_minus_europe = obs_diff,
    q025 = if (length(boot_diffs) > 0) unname(quantile(boot_diffs, 0.025)) else NA_real_,
    q975 = if (length(boot_diffs) > 0) unname(quantile(boot_diffs, 0.975)) else NA_real_,
    fraction_usa_greater =
      if (length(boot_diffs) > 0) mean(boot_diffs > 0) else NA_real_,
    n_boot_valid = length(boot_diffs)
  )
}

#' Block-bootstrap comparison of one episodicity metric between USA and
#' Europe, accounting for temporal autocorrelation between adjacent
#' transitions. bootstrap_episodicity_difference() treats transitions as
#' independent, but adjacent transitions share an endpoint bin and can be
#' genuinely correlated -- confirmed empirically in this project's real
#' series (USA lag-1 rho = 0.45, p = 0.008; Europe lag-1 rho = 0.08,
#' p = 0.71, gap-respecting). i.i.d. resampling in that situation
#' understates uncertainty for the autocorrelated region.
#'
#' Uses a moving block bootstrap: resamples contiguous blocks of
#' `block_length` consecutive transitions (in the order given) with
#' replacement, concatenates to reconstruct a series of the same length
#' as observed, and computes the metric on that reconstructed series.
#' Blocks are drawn from the observed ORDER of transitions within a
#' region, not from strict calendar-adjacent pairs -- a transition pair
#' spanning a real sampling gap could appear consecutively within one
#' resampled block. This is a standard simplification for a moving block
#' bootstrap; its impact should be minor when gaps are rare relative to
#' series length (2 of 36 USA transition-pairs, 0 of 25 Europe pairs, in
#' this project's data), but is worth flagging.
#'
#' @param turnover_df Any table with region and turnover_bray_curtis,
#'   ALREADY SORTED in temporal order within each region (e.g. by
#'   bin_index_from) -- block structure depends on row order.
#' @param top_fraction Fraction of transitions used by the
#'   concentration_top_fraction metric.
#' @param block_length Number of consecutive transitions per block.
#'   Larger blocks preserve more autocorrelation structure but reduce
#'   resampling diversity; a common rule of thumb is roughly n^(1/3)
#'   (~3 for Europe's 25 transitions, ~3.3 for USA's 36). Check
#'   sensitivity across a couple of values rather than trusting one.
#' @param n_boot Bootstrap replicates.
#' @param metric Which episodicity measure to compare.
#' @param seed RNG seed.
#'
#' @return data.frame: metric, block_length,
#'   observed_difference_usa_minus_europe, q025, q975,
#'   fraction_usa_greater -- directly comparable to
#'   bootstrap_episodicity_difference()'s output; a substantially wider
#'   interval here indicates the i.i.d. version was overconfident.
bootstrap_episodicity_difference_block <- function(
  turnover_df,
  top_fraction = 0.10,
  block_length = 3,
  n_boot = 999,
  metric = c(
    "gini", "concentration_top_fraction",
    "variance", "cv", "mad", "max_turnover"
  ),
  seed = 1
) {
  metric <- match.arg(metric)
  set.seed(seed)

  compute_metric <- function(x) {
    switch(
      metric,
      gini = gini_nonnegative(x),
      concentration_top_fraction =
        top_fraction_concentration(x, top_fraction),
      variance = var(x),
      cv = if (mean(x) > 0) sd(x) / mean(x) else NA_real_,
      mad = mad(x),
      max_turnover = max(x)
    )
  }

  block_bootstrap_series <- function(x, block_length) {
    n <- length(x)
    if (n < 2) stop("Block bootstrap requires at least two observations.")
    if (block_length < 1 || block_length >= n) {
      stop(
        "block_length must be >= 1 and strictly smaller than the ",
        "series length (n = ", n, ")."
      )
    }

    n_blocks_needed <- ceiling(n / block_length)
    start_positions <- sample(
      seq_len(n - block_length + 1),
      n_blocks_needed,
      replace = TRUE
    )
    out <- unlist(lapply(
      start_positions,
      function(s) x[s:(s + block_length - 1)]
    ))
    out[seq_len(n)]
  }

  # Reassert temporal order internally so correctness does not depend on
  # callers remembering to pre-sort.
  turnover_df <- turnover_df[
    order(turnover_df$region, turnover_df$bin_index_from),
    ,
    drop = FALSE
  ]

  eu_vals <- turnover_df$turnover_bray_curtis[turnover_df$region == "Europe"]
  us_vals <- turnover_df$turnover_bray_curtis[turnover_df$region == "USA"]

  if (length(eu_vals) < 2 || length(us_vals) < 2) {
    stop("Need at least two transitions in each region for block bootstrap.")
  }
  if (block_length >= min(length(eu_vals), length(us_vals))) {
    stop(
      "block_length must be smaller than both regional series lengths; ",
      "Europe n=", length(eu_vals), ", USA n=", length(us_vals), "."
    )
  }

  obs_diff <- compute_metric(us_vals) - compute_metric(eu_vals)

  boot_diffs <- vapply(seq_len(n_boot), function(i) {
    eu_boot <- block_bootstrap_series(eu_vals, block_length)
    us_boot <- block_bootstrap_series(us_vals, block_length)
    compute_metric(us_boot) - compute_metric(eu_boot)
  }, numeric(1))

  boot_diffs <- boot_diffs[is.finite(boot_diffs)]

  data.frame(
    metric = metric,
    top_fraction = top_fraction,
    block_length = block_length,
    observed_difference_usa_minus_europe = obs_diff,
    q025 = if (length(boot_diffs) > 0) unname(quantile(boot_diffs, 0.025)) else NA_real_,
    q975 = if (length(boot_diffs) > 0) unname(quantile(boot_diffs, 0.975)) else NA_real_,
    fraction_usa_greater =
      if (length(boot_diffs) > 0) mean(boot_diffs > 0) else NA_real_,
    n_boot_valid = length(boot_diffs)
  )
}

################################################################################
# Balanced-resampling turnover
################################################################################

#' Resample n_per_bin isolates from each endpoint of every transition,
#' recompute turnover, and summarize across replicates.
#'
#' Two properties enforced that a naive implementation can silently miss:
#'   - Genuinely equal N: a single n_use = min(n_per_bin, |from|, |to|) is
#'     used for BOTH endpoints, so a smaller endpoint bin does not result
#'     in an unbalanced e.g. 14-vs-20 comparison.
#'   - Fixed cultivar universe: the set of cultivars ever considered for
#'     a transition is determined ONCE from the full observed bins (same
#'     threshold/logic as permute_turnover_significance()), not
#'     rediscovered independently in every replicate. This matters
#'     because a naive per-replicate recomputation lets the analyzed
#'     cultivar set drift with which isolates happened to be drawn,
#'     mixing "isolate sampling variability" with "which cultivar panel
#'     happened to survive this draw" -- exactly the kind of
#'     panel-heterogeneity conflation this project has otherwise worked
#'     to eliminate. A cultivar in the fixed set may still lack any
#'     scored isolate within a given small (n_per_bin) replicate; such
#'     cultivars are dropped from THAT replicate only (not from the fixed
#'     universe), and the replicate is marked invalid if too few of the
#'     fixed cultivars remain usable.
#'
#' @param X,meta,bin_label As in compute_freq_by_bin().
#' @param turnover_df Output of compute_turnover_all().
#' @param n_per_bin Isolates drawn per endpoint per replicate (same value
#'   used at both endpoints).
#' @param min_isolates_per_bin_cultivar Threshold applied to the FULL
#'   observed bins to define the fixed cultivar universe for each
#'   transition.
#' @param min_isolates_per_bin_cultivar_resample Lower threshold applied
#'   WITHIN each small (n_per_bin) replicate to decide whether a
#'   fixed-set cultivar has enough support to contribute this replicate.
#'   Deliberately smaller than min_isolates_per_bin_cultivar, since
#'   requiring the same threshold within a small subsample would discard
#'   most replicates for any cultivar with a low overall scoring rate.
#' @param min_shared_cultivars Minimum fixed-set cultivars usable within
#'   a replicate for that replicate to be counted at all.
#' @param n_reps Resampling replicates per transition.
#' @param seed RNG seed.
#' @return data.frame, one row per transition, including the balanced
#'   turnover summary and the mean/95% resampling range of the number of
#'   cultivars actually contributing within valid replicates.
balanced_resample_turnover <- function(
  X,
  meta,
  bin_label,
  turnover_df,
  n_per_bin = 20,
  min_isolates_per_bin_cultivar = 5,
  min_isolates_per_bin_cultivar_resample = 3,
  min_shared_cultivars = 5,
  n_reps = 999,
  seed = 1
) {
  set.seed(seed)

  do.call(rbind, lapply(seq_len(nrow(turnover_df)), function(i) {
    row <- turnover_df[i, ]
    idx_from <- which(meta$region == row$region & bin_label == row$bin_from)
    idx_to   <- which(meta$region == row$region & bin_label == row$bin_to)

    n_use <- min(n_per_bin, length(idx_from), length(idx_to))

    if (n_use < min_isolates_per_bin_cultivar_resample) {
      return(data.frame(
        region = row$region, bin_from = row$bin_from, bin_to = row$bin_to,
        n_per_bin_used = n_use,
        mean_turnover_balanced = NA_real_, q025_balanced = NA_real_,
        q975_balanced = NA_real_, n_reps_valid = 0L,
        mean_n_cultivars_used = NA_real_,
        q025_n_cultivars_used = NA_real_,
        q975_n_cultivars_used = NA_real_
      ))
    }

    # Fix the cultivar universe ONCE from the full observed bins.
    a_mat_full <- X[idx_from, , drop = FALSE]
    b_mat_full <- X[idx_to, , drop = FALSE]
    a_n_full <- colSums(!is.na(a_mat_full))
    b_n_full <- colSums(!is.na(b_mat_full))
    fixed_cultivars <- which(
      a_n_full >= min_isolates_per_bin_cultivar &
        b_n_full >= min_isolates_per_bin_cultivar
    )

    if (length(fixed_cultivars) < min_shared_cultivars) {
      return(data.frame(
        region = row$region, bin_from = row$bin_from, bin_to = row$bin_to,
        n_per_bin_used = n_use,
        mean_turnover_balanced = NA_real_, q025_balanced = NA_real_,
        q975_balanced = NA_real_, n_reps_valid = 0L,
        mean_n_cultivars_used = NA_real_,
        q025_n_cultivars_used = NA_real_,
        q975_n_cultivars_used = NA_real_
      ))
    }

    rep_stats <- lapply(seq_len(n_reps), function(r) {
      a_sub <- sample(idx_from, n_use, replace = FALSE)
      b_sub <- sample(idx_to, n_use, replace = FALSE)
      a_mat <- X[a_sub, fixed_cultivars, drop = FALSE]
      b_mat <- X[b_sub, fixed_cultivars, drop = FALSE]

      a_n <- colSums(!is.na(a_mat))
      b_n <- colSums(!is.na(b_mat))
      usable <- a_n >= min_isolates_per_bin_cultivar_resample &
        b_n >= min_isolates_per_bin_cultivar_resample
      n_usable <- sum(usable)

      if (n_usable < min_shared_cultivars) return(NULL)

      a_freq <- colMeans(a_mat[, usable, drop = FALSE], na.rm = TRUE)
      b_freq <- colMeans(b_mat[, usable, drop = FALSE], na.rm = TRUE)
      denom <- sum(a_freq + b_freq)
      turnover <- if (denom == 0) {
        0
      } else {
        sum(abs(a_freq - b_freq)) / denom
      }

      c(turnover = turnover, n_cultivars = n_usable)
    })

    rep_stats <- rep_stats[!vapply(rep_stats, is.null, logical(1))]
    if (length(rep_stats) > 0) {
      rep_mat <- do.call(rbind, rep_stats)
      rep_vals <- rep_mat[, "turnover"]
      rep_n_cultivars <- rep_mat[, "n_cultivars"]
    } else {
      rep_vals <- numeric(0)
      rep_n_cultivars <- numeric(0)
    }

    data.frame(
      region = row$region, bin_from = row$bin_from, bin_to = row$bin_to,
      n_per_bin_used = n_use,
      mean_turnover_balanced = if (length(rep_vals) > 0) mean(rep_vals) else NA_real_,
      q025_balanced = if (length(rep_vals) > 0) unname(quantile(rep_vals, 0.025)) else NA_real_,
      q975_balanced = if (length(rep_vals) > 0) unname(quantile(rep_vals, 0.975)) else NA_real_,
      n_reps_valid = length(rep_vals),
      mean_n_cultivars_used =
        if (length(rep_n_cultivars) > 0) mean(rep_n_cultivars) else NA_real_,
      q025_n_cultivars_used =
        if (length(rep_n_cultivars) > 0) unname(quantile(rep_n_cultivars, 0.025)) else NA_real_,
      q975_n_cultivars_used =
        if (length(rep_n_cultivars) > 0) unname(quantile(rep_n_cultivars, 0.975)) else NA_real_
    )
  }))
}

################################################################################
# Sample-size and thin-transition diagnostics
################################################################################

summarise_bin_sample_sizes <- function(X, meta, bin_label) {
  observed <- !is.na(X)

  tibble(
    region = meta$region,
    bin_label = bin_label,
    n_scored_row = rowSums(observed)
  ) %>%
    filter(!is.na(bin_label)) %>%
    group_by(region, bin_label) %>%
    summarise(
      n_isolates = n(),
      mean_cultivars_scored_per_isolate = mean(n_scored_row),
      .groups = "drop"
    )
}

flag_thin_transitions <- function(
  turnover_df,
  bin_sizes,
  min_isolates_flag = 10,
  min_shared_cultivars_flag = 8
) {
  n_lookup <- bin_sizes %>% select(region, bin_label, n_isolates)

  turnover_df %>%
    left_join(
      n_lookup %>% rename(bin_from = bin_label, n_isolates_from = n_isolates),
      by = c("region", "bin_from")
    ) %>%
    left_join(
      n_lookup %>% rename(bin_to = bin_label, n_isolates_to = n_isolates),
      by = c("region", "bin_to")
    ) %>%
    mutate(
      thin_endpoint =
        n_isolates_from < min_isolates_flag |
        n_isolates_to < min_isolates_flag,
      thin_shared_cultivars = n_shared_cultivars < min_shared_cultivars_flag,
      flagged = thin_endpoint | thin_shared_cultivars
    )
}

check_turnover_sample_size_dependence <- function(
  turnover_flagged,
  size_metric = c("min_endpoint", "n_shared_cultivars")
) {
  size_metric <- match.arg(size_metric)

  turnover_flagged <- turnover_flagged %>%
    mutate(
      size_value = if (size_metric == "min_endpoint") {
        pmin(n_isolates_from, n_isolates_to)
      } else {
        n_shared_cultivars
      }
    )

  do.call(rbind, lapply(unique(turnover_flagged$region), function(reg) {
    df <- turnover_flagged %>% filter(region == reg)
    if (nrow(df) < 4) {
      return(data.frame(
        region = reg, size_metric = size_metric, n = nrow(df),
        spearman_rho = NA_real_, p_value = NA_real_
      ))
    }
    test <- suppressWarnings(
      cor.test(df$size_value, df$turnover_bray_curtis, method = "spearman")
    )
    data.frame(
      region = reg,
      size_metric = size_metric,
      n = nrow(df),
      spearman_rho = unname(test$estimate),
      p_value = test$p.value
    )
  }))
}

################################################################################
# Plotting
################################################################################

plot_turnover <- function(turnover_tested, bin_mode_label = "bin", use_fdr = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plot_turnover().")
  }
  library(ggplot2)

  if (!"transition_mid" %in% names(turnover_tested)) {
    turnover_tested$transition_mid <-
      (turnover_tested$bin_mid_from + turnover_tested$bin_mid_to) / 2
  }

  sig_col <- if (use_fdr && "significant_fdr" %in% names(turnover_tested)) {
    "significant_fdr"
  } else if ("significant" %in% names(turnover_tested)) {
    "significant"
  } else {
    NA_character_
  }

  if (!is.na(sig_col)) {
    turnover_tested$point_status <- ifelse(
      turnover_tested[[sig_col]], "Significant", "Not distinguishable from noise"
    )
  } else if ("flagged" %in% names(turnover_tested)) {
    turnover_tested$point_status <- ifelse(
      turnover_tested$flagged, "Thin sample (flagged)", "Not flagged"
    )
  } else {
    turnover_tested$point_status <- "Untested"
  }

  ggplot(
    turnover_tested,
    aes(x = transition_mid, y = turnover_bray_curtis, color = region)
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(
      aes(size = n_shared_cultivars, shape = point_status), alpha = 0.85
    ) +
    scale_shape_manual(values = c(
      "Significant" = 16,
      "Not distinguishable from noise" = 1,
      "Thin sample (flagged)" = 4,
      "Not flagged" = 16,
      "Untested" = 16
    )) +
    facet_wrap(~region, scales = "free_x") +
    theme_classic(base_size = 11) +
    ylim(0, 0.3) +
    xlim(1970, 2026) +
    labs(
      x = paste0("Transition midpoint (", bin_mode_label, "-bin)"),
      y = "Bray-Curtis turnover to next retained bin",
      color = NULL,
      size = "n shared\ncultivars",
      shape = NULL,
      title = "Temporal turnover in virulence frequency",
      subtitle = "Hollow points: turnover not distinguishable from sampling noise (permutation test)"
    )
}
