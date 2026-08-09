#!/usr/bin/env Rscript

################################################################################
# permdisp_permanova.R
#
# Pure functions for the Gower/PERMDISP/PERMANOVA analyses. Every function
# here takes data in and returns a result out -- no file reads, no writes,
# no reference to global variables like output_dir or PRIMARY_THRESHOLD.
# The orchestrator (run_pipeline.R) is responsible for all I/O: calling
# these functions via run_step() for caching, and writing any CSVs/plots
# from the returned objects.
#
# Requires: vegan
################################################################################

suppressPackageStartupMessages({
  library(vegan)
})

# NOTE ON ARCHITECTURE:
# This module no longer constructs phenotype distances internally.
# `io_load_phenotype_matrix.R` is the single source of truth for phenotype
# encoding and Gower-distance calculation, while `run_pipeline.R` performs
# the complete-pairwise-overlap pruning before any vegan analyses.
# Every function below therefore consumes an already-computed, finite
# distance matrix (or a `dist` object derived directly from one).

#' Validate a precomputed square distance matrix and matching group vector.
#'
#' @param Dmat Square symmetric numeric matrix with finite entries and
#'   zero diagonal.
#' @param groups Factor/character vector with one entry per matrix row.
#' @return A list with validated `Dmat` and factor `groups`.
validate_distance_input <- function(Dmat, groups) {
  Dmat <- as.matrix(Dmat)

  if (nrow(Dmat) != ncol(Dmat)) {
    stop("Dmat must be a square distance matrix.")
  }
  if (length(groups) != nrow(Dmat)) {
    stop("groups must have the same length as nrow(Dmat).")
  }
  if (anyNA(Dmat) || any(!is.finite(Dmat))) {
    stop("Dmat contains NA/NaN/Inf distances.")
  }
  if (!isTRUE(all.equal(Dmat, t(Dmat), tolerance = 1e-12))) {
    stop("Dmat must be symmetric.")
  }
  if (any(abs(diag(Dmat)) > 1e-12)) {
    stop("Dmat diagonal must be zero.")
  }

  groups <- droplevels(as.factor(groups))
  if (!all(c("Europe", "USA") %in% levels(groups))) {
    stop("groups must contain both 'Europe' and 'USA'.")
  }

  list(Dmat = Dmat, groups = groups)
}

#' Cohen's d (pooled-SD standardized mean difference) between two groups'
#' PERMDISP distances-to-centroid.
#'
#' @param group_summary data.frame with columns region, n, mean, sd (one
#'   row per region), as produced by summarise_betadisper_groups().
calculate_standardized_effect <- function(group_summary) {
  eu <- group_summary[group_summary$region == "Europe", , drop = FALSE]
  us <- group_summary[group_summary$region == "USA", , drop = FALSE]

  if (nrow(eu) != 1 || nrow(us) != 1) return(NA_real_)
  if (eu$n < 2 || us$n < 2) return(NA_real_)

  pooled_sd <- sqrt(
    ((eu$n - 1) * eu$sd^2 + (us$n - 1) * us$sd^2) / (eu$n + us$n - 2)
  )
  if (!is.finite(pooled_sd) || pooled_sd == 0) return(NA_real_)
  (eu$mean - us$mean) / pooled_sd
}

summarise_betadisper_groups <- function(bd, groups) {
  do.call(
    rbind,
    lapply(
      levels(groups),
      function(reg) {
        d <- bd$distances[groups == reg]
        data.frame(
          region = reg, n = length(d), mean = mean(d), median = median(d),
          sd = sd(d), row.names = NULL
        )
      }
    )
  )
}

extract_permutation_p <- function(perm_result) {
  tab <- perm_result$tab
  p_col <- grep("^Pr\\(", colnames(tab), value = TRUE)
  if (length(p_col) == 0) return(NA_real_)
  as.numeric(tab[1, p_col[1]])
}

extract_permanova_stats <- function(permanova_result) {
  tab <- as.data.frame(permanova_result)
  if (nrow(tab) < 1) {
    return(list(pseudo_f = NA_real_, r2 = NA_real_, p = NA_real_))
  }
  p_col <- grep("^Pr\\(", colnames(tab), value = TRUE)
  list(
    pseudo_f = if ("F" %in% colnames(tab)) as.numeric(tab$F[1]) else NA_real_,
    r2 = if ("R2" %in% colnames(tab)) as.numeric(tab$R2[1]) else NA_real_,
    p = if (length(p_col) > 0) as.numeric(tab[1, p_col[1]]) else NA_real_
  )
}

#' PERMDISP analysis from a precomputed distance matrix.
#'
#' The matrix must already reflect all upstream QC/pruning decisions and
#' must contain no missing/non-finite pairwise distances. This function
#' does NOT recompute Gower distance and does NOT remove isolates.
#'
#' @param Dmat Square finite distance matrix.
#' @param groups Factor/character region labels, same order as Dmat rows.
#' @param permutations Number of PERMDISP permutations.
#' @param pcoa_correction Passed to betadisper()'s `add` argument.
#' @param seed RNG seed.
#'
#' @return A list with D (dist object), bd (betadisper object),
#'   group_summary, standardized_effect, permutation_p, and regional Ns.
run_permdisp <- function(
  Dmat,
  groups,
  permutations = 999,
  pcoa_correction = "lingoes",
  seed = 1
) {
  validated <- validate_distance_input(Dmat, groups)
  Dmat <- validated$Dmat
  groups_use <- validated$groups

  D <- as.dist(Dmat)

  bd <- betadisper(
    D,
    groups_use,
    type = "median",
    bias.adjust = TRUE,
    add = pcoa_correction
  )

  group_summary <- summarise_betadisper_groups(bd, groups_use)
  standardized_effect <- calculate_standardized_effect(group_summary)

  set.seed(seed)
  perm_result <- permutest(bd, permutations = permutations)

  list(
    D = D,
    bd = bd,
    group_summary = group_summary,
    standardized_effect = standardized_effect,
    permutation_p = extract_permutation_p(perm_result),
    n_europe = sum(groups_use == "Europe"),
    n_usa = sum(groups_use == "USA")
  )
}

#' Balanced-subsample robustness check: repeatedly draw n_per_region
#' isolates from each region (without replacement), compute mean
#' within-region pairwise Gower dissimilarity and (optionally, cheaply,
#' with permutations=0) PERMANOVA R2/pseudo-F for each replicate.
#'
#' @param Dmat    Square distance matrix (as.matrix() of a Gower dist
#'   object), row/column order matching groups.
#' @param groups  Factor of region labels, same order as Dmat rows.
#' @param n_per_region Isolates to draw per region per replicate.
#' @param n_reps  Number of balanced replicates.
#' @param include_permanova If TRUE, also fit adonis2(permutations=0) per
#'   replicate to track R2/pseudo-F stability under balanced sampling.
run_balanced_subsampling <- function(
  Dmat,
  groups,
  n_per_region = 250,
  n_reps = 999,
  include_permanova = TRUE,
  seed = 1
) {
  validated <- validate_distance_input(Dmat, groups)
  Dmat <- validated$Dmat
  groups <- validated$groups

  eu_idx <- which(groups == "Europe")
  us_idx <- which(groups == "USA")
  n_sub <- min(n_per_region, length(eu_idx), length(us_idx))

  if (n_sub < 2) {
    stop("Need at least two isolates per region for balanced subsampling.")
  }

  set.seed(seed)

  out <- data.frame(
    replicate = seq_len(n_reps),
    mean_pairwise_gower_europe = NA_real_,
    mean_pairwise_gower_usa = NA_real_,
    pairwise_gower_difference = NA_real_,
    permanova_r2 = NA_real_
  )

  for (i in seq_len(n_reps)) {
    eu_sub <- sample(eu_idx, n_sub, replace = FALSE)
    us_sub <- sample(us_idx, n_sub, replace = FALSE)
    idx <- c(eu_sub, us_sub)
    group_i <- droplevels(groups[idx])

    out$mean_pairwise_gower_europe[i] <-
      mean_within_pairwise_distance(Dmat, eu_sub)
    out$mean_pairwise_gower_usa[i] <-
      mean_within_pairwise_distance(Dmat, us_sub)
    out$pairwise_gower_difference[i] <-
      out$mean_pairwise_gower_europe[i] - out$mean_pairwise_gower_usa[i]

    if (include_permanova) {
      permanova_i <- tryCatch(
        adonis2(
          as.dist(Dmat[idx, idx, drop = FALSE]) ~ region,
          data = data.frame(region = group_i),
          permutations = 0
        ),
        error = function(e) NULL
      )
      out$permanova_r2[i] <- if (!is.null(permanova_i)) {
        extract_permanova_stats(permanova_i)$r2
      } else {
        NA_real_
      }
    }
  }

  out
}

#' Large balanced confirmatory PERMANOVA with a real permutation test.
#'
#' @param Dmat    Square distance matrix.
#' @param groups  Factor of region labels, same order as Dmat rows.
#' @param n_per_region Isolates per region for the confirmatory sample.
#' @param permutations Real permutations for this run (this is the
#'   expensive, high-power confirmatory test -- keep n_per_region and
#'   permutations modest enough to be tractable; parallelize via
#'   `parallel` if needed).
#' @param parallel_cores Passed to adonis2()'s `parallel` argument.
run_permanova_confirmatory <- function(
  Dmat,
  groups,
  n_per_region = 2000,
  permutations = 199,
  parallel_cores = 1,
  seed = 1
) {
  validated <- validate_distance_input(Dmat, groups)
  Dmat <- validated$Dmat
  groups <- validated$groups

  eu_idx <- which(groups == "Europe")
  us_idx <- which(groups == "USA")
  n_use <- min(n_per_region, length(eu_idx), length(us_idx))

  if (n_use < 2) {
    stop("Need at least two isolates per region for confirmatory PERMANOVA.")
  }

  set.seed(seed)
  idx <- c(
    sample(eu_idx, n_use, replace = FALSE),
    sample(us_idx, n_use, replace = FALSE)
  )

  D_sub <- as.dist(Dmat[idx, idx, drop = FALSE])
  meta_sub <- data.frame(region = droplevels(groups[idx]))

  result <- adonis2(
    D_sub ~ region,
    data = meta_sub,
    permutations = permutations,
    by = "margin",
    parallel = parallel_cores
  )

  stats <- extract_permanova_stats(result)

  list(
    n_per_region = n_use,
    permutations = permutations,
    pseudo_f = stats$pseudo_f,
    r2 = stats$r2,
    permutation_p = stats$p,
    raw = result
  )
}
