#!/usr/bin/env Rscript

################################################################################
# permdisp_permanova.R
#
# Pure statistical functions for PERMDISP/PERMANOVA analyses.
#
# Architecture:
#   - phenotype encoding and QC happen upstream;
#   - zero-overlap pruning happens upstream;
#   - raw/penalized Gower is computed upstream;
#   - functions here consume an already-computed FINITE distance matrix.
#
# This ensures PERMDISP/PERMANOVA never change the isolate population and
# changing DISTANCE_METHOD changes only the distance definition.
################################################################################

suppressPackageStartupMessages({
  library(vegan)
})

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

calculate_standardized_effect <- function(group_summary) {
  eu <- group_summary[group_summary$region == "Europe", , drop = FALSE]
  us <- group_summary[group_summary$region == "USA", , drop = FALSE]

  if (nrow(eu) != 1L || nrow(us) != 1L) return(NA_real_)
  if (eu$n < 2L || us$n < 2L) return(NA_real_)

  pooled_sd <- sqrt(
    ((eu$n - 1) * eu$sd^2 + (us$n - 1) * us$sd^2) /
      (eu$n + us$n - 2)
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
          region = reg,
          n = length(d),
          mean = mean(d),
          median = median(d),
          sd = sd(d),
          row.names = NULL
        )
      }
    )
  )
}

extract_permutation_p <- function(perm_result) {
  tab <- perm_result$tab
  p_col <- grep("^Pr\\(", colnames(tab), value = TRUE)

  if (length(p_col) == 0L) return(NA_real_)

  as.numeric(tab[1, p_col[1]])
}

extract_permanova_stats <- function(permanova_result) {
  tab <- as.data.frame(permanova_result)

  if (nrow(tab) < 1L) {
    return(list(
      pseudo_f = NA_real_,
      r2 = NA_real_,
      p = NA_real_
    ))
  }

  p_col <- grep("^Pr\\(", colnames(tab), value = TRUE)

  list(
    pseudo_f = if ("F" %in% colnames(tab)) {
      as.numeric(tab$F[1])
    } else {
      NA_real_
    },
    r2 = if ("R2" %in% colnames(tab)) {
      as.numeric(tab$R2[1])
    } else {
      NA_real_
    },
    p = if (length(p_col) > 0L) {
      as.numeric(tab[1, p_col[1]])
    } else {
      NA_real_
    }
  )
}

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

  bd <- vegan::betadisper(
    D,
    groups_use,
    type = "median",
    bias.adjust = TRUE,
    add = pcoa_correction
  )

  group_summary <- summarise_betadisper_groups(
    bd,
    groups_use
  )

  standardized_effect <- calculate_standardized_effect(
    group_summary
  )

  set.seed(seed)
  perm_result <- vegan::permutest(
    bd,
    permutations = permutations
  )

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

mean_within_pairwise_distance <- function(Dmat, idx) {
  if (length(idx) < 2L) return(NA_real_)

  sub <- Dmat[idx, idx, drop = FALSE]
  mean(sub[upper.tri(sub)], na.rm = TRUE)
}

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

  n_sub <- min(
    n_per_region,
    length(eu_idx),
    length(us_idx)
  )

  if (n_sub < 2L) {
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
    eu_sub <- sample(
      eu_idx,
      n_sub,
      replace = FALSE
    )
    us_sub <- sample(
      us_idx,
      n_sub,
      replace = FALSE
    )

    idx <- c(eu_sub, us_sub)
    group_i <- droplevels(groups[idx])

    out$mean_pairwise_gower_europe[i] <-
      mean_within_pairwise_distance(
        Dmat,
        eu_sub
      )

    out$mean_pairwise_gower_usa[i] <-
      mean_within_pairwise_distance(
        Dmat,
        us_sub
      )

    out$pairwise_gower_difference[i] <-
      out$mean_pairwise_gower_europe[i] -
      out$mean_pairwise_gower_usa[i]

    if (include_permanova) {
      permanova_i <- tryCatch(
        vegan::adonis2(
          stats::as.dist(Dmat[idx, idx, drop = FALSE]) ~ region,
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

  n_use <- min(
    n_per_region,
    length(eu_idx),
    length(us_idx)
  )

  if (n_use < 2L) {
    stop("Need at least two isolates per region for confirmatory PERMANOVA.")
  }

  set.seed(seed)

  idx <- c(
    sample(eu_idx, n_use, replace = FALSE),
    sample(us_idx, n_use, replace = FALSE)
  )

  D_sub <- stats::as.dist(
    Dmat[idx, idx, drop = FALSE]
  )

  meta_sub <- data.frame(
    region = droplevels(groups[idx])
  )

  result <- vegan::adonis2(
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
