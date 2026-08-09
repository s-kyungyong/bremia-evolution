#!/usr/bin/env Rscript

################################################################################
# richness.R
#
# Pairwise-cluster phenotype richness -- the sole richness method retained
# for inference (classic exact-profile/complete-case richness was dropped:
# its retention was severely imbalanced by region and time, see
# check_temporal_retention() below and the diagnostic that motivated this
# decision). Pure functions only; no file I/O.
################################################################################

# Note: this module uses only base R's hclust()/cutree()/as.dist() (from
# the `stats` package, loaded by default) -- it does not require the
# `cluster` package, which is used only where daisy() is called
# (permdisp_permanova.R).

#' Shannon diversity (natural log). Returns NA on empty input rather than
#' the misleading 0 that table()-based implementations silently produce.
shannon_diversity <- function(v) {
  v <- v[!is.na(v)]
  if (length(v) == 0) return(NA_real_)
  n <- as.numeric(table(v))
  p <- n / sum(n)
  -sum(p * log(p))
}

#' Simpson diversity (1 - sum p^2). Returns NA on empty input.
simpson_diversity <- function(v) {
  v <- v[!is.na(v)]
  if (length(v) == 0) return(NA_real_)
  n <- as.numeric(table(v))
  p <- n / sum(n)
  1 - sum(p^2)
}

#' Balanced richness/Shannon/Simpson comparison between two regions from a
#' vector of group labels (exact profile strings, or cluster IDs).
#'
#' @param labels  Vector of group labels (any type), one per isolate.
#' @param groups  Factor/character region labels, same order as labels.
#' @param n_sub_requested Isolates to draw per region per replicate.
#' @param n_reps  Number of balanced resampling replicates.
#' @param min_per_region Minimum isolates required in each region to run
#'   (returns valid = FALSE otherwise).
balanced_diversity_from_labels <- function(
  labels,
  groups,
  n_sub_requested = 250,
  n_reps = 999,
  min_per_region = 2,
  seed = 1
) {
  groups <- droplevels(as.factor(groups))
  eu_idx <- which(groups == "Europe")
  us_idx <- which(groups == "USA")

  if (length(eu_idx) < min_per_region || length(us_idx) < min_per_region) {
    return(list(valid = FALSE, reason = "insufficient_profiles"))
  }

  n_sub_actual <- min(n_sub_requested, length(eu_idx), length(us_idx))
  set.seed(seed)

  result <- data.frame(
    replicate = seq_len(n_reps),
    richness_europe = NA_integer_,
    richness_usa = NA_integer_,
    richness_difference = NA_integer_,
    shannon_europe = NA_real_,
    shannon_usa = NA_real_,
    shannon_difference = NA_real_,
    simpson_europe = NA_real_,
    simpson_usa = NA_real_,
    simpson_difference = NA_real_
  )

  for (i in seq_len(n_reps)) {
    eu_labels <- labels[sample(eu_idx, n_sub_actual, replace = FALSE)]
    us_labels <- labels[sample(us_idx, n_sub_actual, replace = FALSE)]

    result$richness_europe[i] <- length(unique(eu_labels))
    result$richness_usa[i] <- length(unique(us_labels))
    result$richness_difference[i] <-
      result$richness_europe[i] - result$richness_usa[i]
    result$shannon_europe[i] <- shannon_diversity(eu_labels)
    result$shannon_usa[i] <- shannon_diversity(us_labels)
    result$shannon_difference[i] <-
      result$shannon_europe[i] - result$shannon_usa[i]
    result$simpson_europe[i] <- simpson_diversity(eu_labels)
    result$simpson_usa[i] <- simpson_diversity(us_labels)
    result$simpson_difference[i] <-
      result$simpson_europe[i] - result$simpson_usa[i]
  }

  summary <- data.frame(
    n_retained_europe = length(eu_idx),
    n_retained_usa = length(us_idx),
    n_per_region = n_sub_actual,
    replicates = n_reps,
    mean_richness_europe = mean(result$richness_europe),
    mean_richness_usa = mean(result$richness_usa),
    mean_richness_difference = mean(result$richness_difference),
    q025_richness_difference = unname(quantile(result$richness_difference, 0.025)),
    q975_richness_difference = unname(quantile(result$richness_difference, 0.975)),
    fraction_europe_richer = mean(result$richness_difference > 0),
    mean_shannon_difference = mean(result$shannon_difference),
    fraction_europe_higher_shannon = mean(result$shannon_difference > 0),
    mean_simpson_difference = mean(result$simpson_difference),
    fraction_europe_higher_simpson = mean(result$simpson_difference > 0)
  )

  list(valid = TRUE, result = result, summary = summary)
}


################################################################################
# Complete pairwise-overlap pruning
################################################################################

#' Iteratively prune isolates until every retained pair has at least
#' `min_overlap` jointly scored cultivars.
#'
#' This is stricter than removing isolates with zero total overlap. An
#' isolate can overlap well with many others yet still form one or more
#' pairwise comparisons below the minimum overlap required by the distance
#' analysis. Because hclust(), betadisper(), and adonis2() require finite
#' pairwise distances, the primary analysis substrate should be pruned to a
#' complete pairwise-comparable set before those downstream methods are run.
#'
#' At each iteration, the isolate participating in the largest number of
#' below-threshold pairs is removed. Ties are broken by lower median pairwise
#' overlap, then by lower total overlap, then deterministically by row order.
#'
#' @param X Isolate x cultivar matrix with NA for unscored reactions.
#' @param min_overlap Minimum number of jointly scored cultivars required for
#'   every retained isolate pair.
#' @param isolate_ids Optional isolate IDs to start from. Defaults to rownames(X)
#'   when available, otherwise sequential row numbers as character strings.
#' @param verbose If TRUE, print pruning progress.
#'
#' @return A list with:
#'   retained_ids   -- isolate IDs remaining after pruning
#'   removed_ids    -- isolate IDs removed, in removal order
#'   overlap_counts -- final complete overlap-count matrix
#'   n_initial      -- starting isolate count
#'   n_retained     -- final isolate count
#'   retention_fraction -- n_retained / n_initial
prune_to_complete_pairwise_overlap <- function(
  X,
  min_overlap = 10,
  isolate_ids = NULL,
  verbose = TRUE
) {
  if (nrow(X) < 2) {
    stop("prune_to_complete_pairwise_overlap requires at least two isolates.")
  }
  if (min_overlap < 1) {
    stop("min_overlap must be >= 1.")
  }

  if (is.null(isolate_ids)) {
    isolate_ids <- if (!is.null(rownames(X))) {
      rownames(X)
    } else {
      as.character(seq_len(nrow(X)))
    }
  }

  if (length(isolate_ids) != nrow(X)) {
    stop("isolate_ids must have length nrow(X).")
  }
  if (anyDuplicated(isolate_ids)) {
    stop("isolate_ids contains duplicates.")
  }

  keep <- seq_len(nrow(X))
  removed <- character(0)
  n_initial <- length(keep)

  repeat {
    Xk <- X[keep, , drop = FALSE]
    observed <- !is.na(Xk)
    overlap <- observed %*% t(observed)
    diag(overlap) <- Inf

    bad <- overlap < min_overlap
    diag(bad) <- FALSE

    if (!any(bad)) break
    if (length(keep) <= 2) {
      stop(
        "Could not obtain a complete pairwise-overlap set with min_overlap = ",
        min_overlap, "; fewer than two isolates would remain."
      )
    }

    bad_degree <- rowSums(bad)
    candidates <- which(bad_degree == max(bad_degree))

    if (length(candidates) > 1) {
      med_overlap <- vapply(candidates, function(i) {
        vals <- overlap[i, -i]
        median(vals[is.finite(vals)], na.rm = TRUE)
      }, numeric(1))
      candidates <- candidates[med_overlap == min(med_overlap)]
    }

    if (length(candidates) > 1) {
      total_overlap <- vapply(candidates, function(i) {
        vals <- overlap[i, -i]
        sum(vals[is.finite(vals)], na.rm = TRUE)
      }, numeric(1))
      candidates <- candidates[total_overlap == min(total_overlap)]
    }

    drop_local <- candidates[1]
    drop_global <- keep[drop_local]
    removed <- c(removed, isolate_ids[drop_global])
    keep <- keep[-drop_local]
  }

  X_final <- X[keep, , drop = FALSE]
  final_overlap <- (!is.na(X_final)) %*% t(!is.na(X_final))

  if (nrow(final_overlap) > 1) {
    offdiag <- final_overlap[upper.tri(final_overlap)]
    if (any(offdiag < min_overlap)) {
      stop("Internal error: final matrix still contains below-threshold pairs.")
    }
  }

  if (verbose) {
    message(
      "prune_to_complete_pairwise_overlap: retained ", length(keep), " / ",
      n_initial, " isolates (", round(100 * length(keep) / n_initial, 1),
      "%) at min_overlap = ", min_overlap, "; removed ", length(removed), "."
    )
  }

  list(
    retained_ids = isolate_ids[keep],
    removed_ids = removed,
    overlap_counts = final_overlap,
    n_initial = n_initial,
    n_retained = length(keep),
    retention_fraction = length(keep) / n_initial
  )
}

#' Pairwise-cluster richness across a sweep of cut heights, on an
#' already-computed Gower distance matrix (e.g. the primary-threshold
#' distance matrix shared with PERMDISP/PERMANOVA).
#'
#' @param Dmat     Square Gower distance matrix.
#' @param groups   Factor of region labels, same order as Dmat rows.
#' @param heights  Vector of hclust cut heights to test.
#' @param n_sub_requested,n_reps,seed Passed to
#'   balanced_diversity_from_labels() for each height.
run_pairwise_cluster_richness <- function(
  Dmat,
  groups,
  heights = seq(0.025, 0.10, by = 0.0125),
  n_sub_requested = 250,
  n_reps = 999,
  seed = 1
) {
  if (!is.matrix(Dmat)) Dmat <- as.matrix(Dmat)
  if (nrow(Dmat) != ncol(Dmat)) {
    stop("Dmat must be a square distance matrix.")
  }
  if (length(groups) != nrow(Dmat)) {
    stop("groups must have the same length as nrow(Dmat).")
  }
  if (anyNA(Dmat) || any(!is.finite(Dmat))) {
    stop(
      "run_pairwise_cluster_richness requires a complete finite distance matrix. ",
      "Prune the phenotype matrix with prune_to_complete_pairwise_overlap() ",
      "before computing Dmat."
    )
  }
  if (!isTRUE(all.equal(Dmat, t(Dmat), tolerance = 1e-12))) {
    stop("Dmat must be symmetric.")
  }
  if (any(abs(diag(Dmat)) > 1e-12)) {
    stop("Dmat diagonal must be zero.")
  }

  hc <- hclust(as.dist(Dmat), method = "complete")

  summaries <- list()
  replicates <- list()

  for (h in heights) {
    tag <- gsub("\\.", "_", format(h, trim = TRUE))
    cluster_labels <- cutree(hc, h = h)

    balanced <- balanced_diversity_from_labels(
      labels = cluster_labels,
      groups = groups,
      n_sub_requested = n_sub_requested,
      n_reps = n_reps,
      seed = seed + as.integer(round(h * 10000))
    )

    if (!isTRUE(balanced$valid)) {
      summaries[[tag]] <- data.frame(
        cluster_height = h,
        n_clusters_total = length(unique(cluster_labels)),
        status = balanced$reason
      )
      next
    }

    replicates[[tag]] <- balanced$result
    summaries[[tag]] <- cbind(
      data.frame(
        cluster_height = h,
        n_clusters_total = length(unique(cluster_labels)),
        status = "completed"
      ),
      balanced$summary
    )
  }

  list(
    hclust_object = hc,
    summary = do.call(rbind, summaries),
    replicates = replicates
  )
}

#' Plot pairwise-cluster richness sensitivity across the cluster-height
#' sweep: mean richness difference (Europe - USA) with its 95% resampling
#' interval, and the total number of clusters at each height (so the
#' point where clusters start collapsing toward a handful of mega-groups
#' -- beyond which the comparison stops being meaningful -- is visible
#' directly on the plot rather than needing to be checked separately).
#'
#' @param summary_df The `summary` data.frame returned by
#'   run_pairwise_cluster_richness() (only "completed" rows are plotted).
#' @return A list of two ggplot objects: effect (richness difference +
#'   CI) and n_clusters (cluster count vs. height), meant to be arranged
#'   together (e.g. via patchwork or printed separately).
plot_pairwise_cluster_richness <- function(summary_df) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plot_pairwise_cluster_richness().")
  }
  library(ggplot2)

  completed <- summary_df[summary_df$status == "completed", , drop = FALSE]
  if (nrow(completed) == 0) {
    warning("No completed rows to plot.")
    return(NULL)
  }

  p_effect <- ggplot(
    completed,
    aes(x = cluster_height, y = mean_richness_difference)
  ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "firebrick") +
    geom_errorbar(
      aes(ymin = q025_richness_difference, ymax = q975_richness_difference),
      width = 0.003
    ) +
    geom_line() +
    geom_point(size = 2) +
    theme_classic(base_size = 12) +
    labs(
      x = "Clustering cut height (Gower distance)",
      y = "Cluster-richness difference (Europe - USA)",
      title = "Pairwise-cluster richness sensitivity",
      subtitle = "Points below the dashed line favor U.S. richness"
    )

  p_n_clusters <- ggplot(
    completed,
    aes(x = cluster_height, y = n_clusters_total)
  ) +
    geom_line() +
    geom_point(size = 2) +
    theme_classic(base_size = 12) +
    labs(
      x = "Clustering cut height (Gower distance)",
      y = "Total clusters (both regions combined)",
      title = "Cluster count vs. resolution",
      subtitle = "Guards against over-interpreting heights where clusters have collapsed"
    )

  list(effect = p_effect, n_clusters = p_n_clusters)
}


#
# The complete-case exact-profile richness method was dropped because its
# retention was severely imbalanced across region AND time (USA had
# near-zero retention before ~2000, meaningful overlap with Europe only in
# a narrow ~2006-2013 window). This is the equivalent check for the
# pairwise-cluster substrate: since clustering happens on
# remove_zero_overlap_isolates()-pruned data, retention here is a single,
# height-independent property of which isolates survived pruning -- it
# does not need to be rechecked per clustering height.
################################################################################

#' Compare which isolates survived pruning against the full pre-pruning
#' population, stratified by region and year.
#'
#' @param retained_ids Character vector of isolate IDs retained after
#'   pruning (e.g. rownames(Dmat_primary), or rownames of the pruned X
#'   matrix returned by remove_zero_overlap_isolates()).
#' @param full_meta    data.frame with isolate_id, region, year for the
#'   FULL population at the primary overlap threshold, BEFORE zero-overlap
#'   pruning (i.e. before any isolates were removed for that reason).
#'
#' @return data.frame: region, year, n_total, n_retained, retained_fraction
check_temporal_retention <- function(retained_ids, full_meta) {
  full_meta <- full_meta[!is.na(full_meta$year), , drop = FALSE]
  if (nrow(full_meta) == 0) return(data.frame())

  full_meta$retained <- full_meta$isolate_id %in% retained_ids

  split_groups <- split(full_meta, list(full_meta$region, full_meta$year), drop = TRUE)

  retention <- do.call(rbind, lapply(split_groups, function(df) {
    data.frame(
      region = df$region[1],
      year = df$year[1],
      n_total = nrow(df),
      n_retained = sum(df$retained)
    )
  }))

  retention$retained_fraction <- retention$n_retained / retention$n_total
  retention <- retention[order(retention$region, retention$year), ]
  rownames(retention) <- NULL
  retention
}

#' Summarize temporal retention comparability between Europe and USA.
#'
#' A year is considered retention-imbalanced only when BOTH regions are
#' represented and one is poorly retained (< low_thresh) while the other is
#' adequately retained (>= low_thresh). Years where one region is entirely
#' absent are flagged separately as `cross_region_comparable = FALSE` rather
#' than being conflated with retention imbalance.
#'
#' @param retention Output of check_temporal_retention().
#' @param low_thresh A region-year retained_fraction below this counts as
#'   "poorly retained" when the other region is present and >= low_thresh.
#'
#' @return A wide data.frame with Europe and USA retained fractions plus:
#'   both_regions_present, cross_region_comparable, and imbalanced.
summarise_temporal_imbalance <- function(retention, low_thresh = 0.5) {
  if (nrow(retention) == 0) {
    message("No non-missing-year records to assess.")
    return(data.frame())
  }

  wide <- reshape(
    retention[, c("region", "year", "retained_fraction")],
    idvar = "year",
    timevar = "region",
    direction = "wide"
  )
  names(wide) <- gsub("^retained_fraction\.", "", names(wide))
  wide <- wide[order(wide$year), ]
  rownames(wide) <- NULL

  if (!all(c("Europe", "USA") %in% names(wide))) {
    warning(
      "Both Europe and USA columns are required to assess imbalance; ",
      "found: ", paste(names(wide), collapse = ", ")
    )
    return(wide)
  }

  wide$both_regions_present <- !is.na(wide$Europe) & !is.na(wide$USA)
  wide$cross_region_comparable <- wide$both_regions_present

  wide$imbalanced <- wide$both_regions_present & (
    (wide$Europe < low_thresh & wide$USA >= low_thresh) |
    (wide$USA < low_thresh & wide$Europe >= low_thresh)
  )

  n_imbalanced <- sum(wide$imbalanced, na.rm = TRUE)
  n_both <- sum(wide$both_regions_present, na.rm = TRUE)
  n_missing_region <- sum(!wide$both_regions_present, na.rm = TRUE)

  message(
    n_imbalanced, " of ", n_both, " years with both regions represented ",
    "(", if (n_both > 0) round(100 * n_imbalanced / n_both, 1) else NA_real_,
    "%) show imbalanced retention (one region < ", low_thresh,
    ", the other >= ", low_thresh, "). ",
    n_missing_region, " additional year(s) lack one region and are flagged ",
    "as not cross-region comparable rather than retention-imbalanced."
  )

  wide
}
