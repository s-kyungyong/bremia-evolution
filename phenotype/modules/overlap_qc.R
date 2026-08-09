#!/usr/bin/env Rscript

################################################################################
# overlap_qc.R
#
# Canonical QC utilities for the primary ordinal phenotype-distance analyses.
#
# The isolate set is defined in two steps:
#
#   1. filter_by_overlap_threshold()
#      Retain isolates whose MEDIAN number of jointly scored cultivars with
#      other isolates from the SAME region meets the requested threshold.
#
#   2. prune_zero_overlap_isolates()
#      From that threshold-filtered population, remove isolates only as needed
#      so every retained pair shares AT LEAST ONE scored cultivar.
#
# This module deliberately does NOT impose a global >=10-shared-cultivar
# requirement. Raw and penalized distances are computed only after this QC,
# on exactly the same canonical retained isolate set.
#
# Pure functions only; no file I/O.
################################################################################

filter_by_overlap_threshold <- function(X, region, threshold = 13) {
  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  if (nrow(X) != length(region)) {
    stop("region must have length nrow(X).")
  }
  if (is.null(rownames(X))) {
    stop("X must have isolate IDs as rownames.")
  }
  if (!is.numeric(threshold) || length(threshold) != 1L || threshold < 0) {
    stop("threshold must be one non-negative number.")
  }

  region <- droplevels(as.factor(region))
  observed <- !is.na(X)
  median_shared <- rep(NA_real_, nrow(X))

  for (reg in levels(region)) {
    idx <- which(region == reg)

    if (length(idx) < 2L) {
      median_shared[idx] <- NA_real_
      next
    }

    observed_reg <- observed[idx, , drop = FALSE]
    shared_reg <- tcrossprod(observed_reg)
    diag(shared_reg) <- NA_real_

    median_shared[idx] <- apply(
      shared_reg,
      1,
      median,
      na.rm = TRUE
    )
  }

  keep <- is.finite(median_shared) & median_shared >= threshold

  overlap_qc <- data.frame(
    isolate_id = rownames(X),
    region = as.character(region),
    n_scored = rowSums(observed),
    median_shared_phenotypes = median_shared,
    keep = keep,
    stringsAsFactors = FALSE
  )

  if (!any(keep)) {
    stop(
      "No isolates passed same-region median-overlap threshold = ",
      threshold, "."
    )
  }

  X_keep <- X[keep, , drop = FALSE]
  region_keep <- droplevels(region[keep])

  if (!all(c("Europe", "USA") %in% levels(region_keep))) {
    stop(
      "Overlap filtering removed an entire analysis region. Retained levels: ",
      paste(levels(region_keep), collapse = ", ")
    )
  }

  if (any(table(region_keep) < 2L)) {
    stop("Each region must retain at least two isolates after overlap filtering.")
  }

  message(
    "filter_by_overlap_threshold: retained ",
    nrow(X_keep), " / ", nrow(X),
    " isolates at threshold ", threshold, " (",
    paste(
      vapply(
        levels(region_keep),
        function(reg) paste0(reg, "=", sum(region_keep == reg)),
        character(1)
      ),
      collapse = ", "
    ),
    ")."
  )

  list(
    X = X_keep,
    region = region_keep,
    overlap_qc = overlap_qc
  )
}


################################################################################
# Zero-overlap pruning
################################################################################

#' Remove isolates only as needed to eliminate zero-overlap pairs.
#'
#' A zero-overlap pair shares no scored cultivar and therefore has no
#' pairwise phenotype distance. The zero-pair graph is constructed once.
#' We greedily remove the active isolate involved in the most zero-overlap
#' pairs, updating only affected neighbor degrees after each removal.
#'
#' Tie-breaking:
#'   1. highest number of active zero-overlap pairs;
#'   2. lower number of scored cultivars (preferentially remove poorer-covered
#'      isolate);
#'   3. original row order for deterministic behavior.
#'
#' @param X Isolate x cultivar matrix with NA for unscored phenotypes.
#' @param groups Region labels in the same order as rows of X.
#' @param isolate_ids Optional isolate IDs; defaults to rownames(X).
#' @param verbose Print construction and final retention summaries.
#' @param progress_every Print progress every N removals; 0/NULL suppresses.
#'
#' @return list with retained_ids, removed_ids, removal_log, n_initial,
#'   n_retained, retention_fraction, and n_zero_pairs_initial.
prune_zero_overlap_isolates <- function(
  X,
  groups,
  isolate_ids = NULL,
  verbose = TRUE,
  progress_every = 100L
) {
  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  if (nrow(X) < 2L) {
    stop("prune_zero_overlap_isolates requires at least two isolates.")
  }
  if (length(groups) != nrow(X)) {
    stop("groups must have length nrow(X).")
  }

  if (is.null(isolate_ids)) {
    isolate_ids <- rownames(X)
    if (is.null(isolate_ids)) {
      isolate_ids <- as.character(seq_len(nrow(X)))
    }
  }
  if (length(isolate_ids) != nrow(X)) {
    stop("isolate_ids must have length nrow(X).")
  }
  if (anyDuplicated(isolate_ids)) {
    stop("isolate_ids contains duplicates.")
  }

  groups <- droplevels(as.factor(groups))
  n <- nrow(X)
  n_scored <- rowSums(!is.na(X))

  if (verbose) {
    message(
      "prune_zero_overlap_isolates: computing pairwise overlap once for ",
      n, " isolates..."
    )
  }

  # One O(n^2) overlap calculation. Unlike the discarded >=10 pruning
  # implementation, this matrix is NOT recomputed after each removal.
  shared <- tcrossprod(!is.na(X))
  diag(shared) <- 1L

  # Build adjacency lists of zero-overlap pairs.
  neighbors <- vector("list", n)
  for (i in seq_len(n)) {
    neighbors[[i]] <- which(shared[i, ] == 0L)
  }

  degree <- lengths(neighbors)
  n_zero_pairs_initial <- sum(degree) / 2

  # Release the large overlap matrix before iterative pruning.
  rm(shared)

  if (verbose) {
    message(
      "prune_zero_overlap_isolates: found ",
      format(n_zero_pairs_initial, big.mark = ","),
      " zero-overlap pair(s)."
    )
  }

  if (n_zero_pairs_initial == 0) {
    return(list(
      retained_ids = isolate_ids,
      removed_ids = character(0),
      removal_log = data.frame(
        removal_order = integer(),
        isolate_id = character(),
        region = character(),
        n_scored = integer(),
        n_zero_pairs_at_removal = integer(),
        stringsAsFactors = FALSE
      ),
      n_initial = n,
      n_retained = n,
      retention_fraction = 1,
      n_zero_pairs_initial = 0
    ))
  }

  active <- rep(TRUE, n)
  removal_log <- vector("list", n)
  n_removed <- 0L

  repeat {
    active_idx <- which(active)
    if (length(active_idx) < 2L) {
      stop(
        "Could not eliminate zero-overlap pairs while retaining at least ",
        "two isolates."
      )
    }

    active_degree <- degree[active_idx]
    max_degree <- max(active_degree)

    if (max_degree <= 0L) {
      break
    }

    candidates <- active_idx[active_degree == max_degree]

    if (length(candidates) > 1L) {
      min_scored <- min(n_scored[candidates])
      candidates <- candidates[n_scored[candidates] == min_scored]
    }

    drop_idx <- candidates[1L]

    n_removed <- n_removed + 1L
    removal_log[[n_removed]] <- data.frame(
      removal_order = n_removed,
      isolate_id = isolate_ids[drop_idx],
      region = as.character(groups[drop_idx]),
      n_scored = n_scored[drop_idx],
      n_zero_pairs_at_removal = degree[drop_idx],
      stringsAsFactors = FALSE
    )

    active_neighbors <- neighbors[[drop_idx]]
    if (length(active_neighbors)) {
      active_neighbors <- active_neighbors[active[active_neighbors]]
      if (length(active_neighbors)) {
        degree[active_neighbors] <- degree[active_neighbors] - 1L
      }
    }

    active[drop_idx] <- FALSE
    degree[drop_idx] <- -1L

    if (
      verbose &&
      !is.null(progress_every) &&
      progress_every > 0 &&
      n_removed %% as.integer(progress_every) == 0L
    ) {
      remaining <- which(active)
      message(
        "  removed ", n_removed,
        "; retained ", length(remaining),
        "; current max zero-overlap degree = ", max(degree[remaining])
      )
    }
  }

  retained <- which(active)

  if (any(degree[retained] != 0L)) {
    stop("Internal error: retained zero-overlap graph is not empty.")
  }

  removal_log <- if (n_removed == 0L) {
    data.frame(
      removal_order = integer(),
      isolate_id = character(),
      region = character(),
      n_scored = integer(),
      n_zero_pairs_at_removal = integer(),
      stringsAsFactors = FALSE
    )
  } else {
    do.call(rbind, removal_log[seq_len(n_removed)])
  }

  if (verbose) {
    message(
      "prune_zero_overlap_isolates: retained ",
      length(retained), " / ", n,
      " isolates (",
      round(100 * length(retained) / n, 1),
      "%); removed ", n_removed, ". Europe=",
      sum(groups[retained] == "Europe"),
      ", USA=", sum(groups[retained] == "USA"),
      "."
    )
  }

  list(
    retained_ids = isolate_ids[retained],
    removed_ids = removal_log$isolate_id,
    removal_log = removal_log,
    n_initial = n,
    n_retained = length(retained),
    retention_fraction = length(retained) / n,
    n_zero_pairs_initial = n_zero_pairs_initial
  )
}
