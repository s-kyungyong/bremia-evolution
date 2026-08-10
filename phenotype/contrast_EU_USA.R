#!/usr/bin/env Rscript

################################################################################
# contrast_EU_USA.R
#
# Simple, data-specific phenotype analysis for Bremia lactucae.
#
# Main questions:
#   1. Are Europe and USA phenotypically different overall?
#   2. Which region has broader phenotypic diversity?
#   3. Which region has greater phenotype richness?
#   4. How do virulence phenotypes turn over through time?
################################################################################

suppressPackageStartupMessages({
  library(cluster)
  library(vegan)
  library(dplyr)
  library(ggplot2)
})

set.seed(1)

INPUT_FILE <- "phenotype_metadata.txt"
CACHE_DIR <- "cache"
OUTPUT_DIR <- "outputs"
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Core settings
PRIMARY_THRESHOLD <- 13

N_BALANCED <- 250
N_BALANCED_REPS <- 999
N_PERMANOVA_PER_REGION <- 2000
N_PERMANOVA_PERM <- 999
N_PERMDISP_PERM <- 999

RICHNESS_HEIGHTS <- seq(0.005, 0.20, by = 0.005)
RICHNESS_N <- 250
RICHNESS_REPS <- 999

MIN_ISOLATES_PER_YEAR <- 20
MIN_ISOLATES_PER_CULTIVAR_YEAR <- 5
MIN_SHARED_CULTIVARS_TURNOVER <- 5
TURNOVER_BOOTSTRAPS <- 999
TOP_FRACTION <- 0.10

################################################################################
# 1. Load and encode phenotype data
################################################################################

dat <- read.delim(
  INPUT_FILE,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

names(dat) <- make.names(names(dat), unique = TRUE)

stopifnot(
  all(c("Unique.ID", "Country", "Continent", "Year.listed") %in% names(dat)),
  !anyDuplicated(dat$Unique.ID)
)

PHENO_COLS <- 8:94

score_map <- c(
  "-" = 0,
  "(-)" = 1,
  "%" = 2,
  "(+)" = 3,
  "+" = 4
)

region <- ifelse(
  dat$Country == "United States",
  "USA",
  ifelse(dat$Continent == "Europe", "Europe", NA_character_)
)

keep_region <- region %in% c("Europe", "USA")

pheno_raw <- as.matrix(dat[, PHENO_COLS, drop = FALSE])
rownames(pheno_raw) <- dat$Unique.ID
pheno_raw[!pheno_raw %in% names(score_map)] <- NA_character_

X_ord <- matrix(
  score_map[as.character(pheno_raw)],
  nrow = nrow(pheno_raw),
  ncol = ncol(pheno_raw),
  dimnames = dimnames(pheno_raw)
)
storage.mode(X_ord) <- "numeric"
X_ord <- X_ord[keep_region, , drop = FALSE]

meta <- data.frame(
  isolate_id = dat$Unique.ID[keep_region],
  region = factor(region[keep_region], levels = c("Europe", "USA")),
  Year.listed = suppressWarnings(as.numeric(dat$Year.listed[keep_region])),
  stringsAsFactors = FALSE,
  row.names = dat$Unique.ID[keep_region]
)

# Binary encoding for turnover only.
X_bin <- matrix(
  NA_real_,
  nrow = nrow(X_ord),
  ncol = ncol(X_ord),
  dimnames = dimnames(X_ord)
)
X_bin[X_ord %in% c(0, 1)] <- 0
X_bin[X_ord %in% c(3, 4)] <- 1

stopifnot(
  identical(rownames(X_ord), rownames(meta)),
  identical(rownames(X_bin), rownames(meta))
)

message(
  "Loaded ", nrow(X_ord), " isolates x ", ncol(X_ord),
  " cultivars. Europe=", sum(meta$region == "Europe"),
  ", USA=", sum(meta$region == "USA"), "."
)

################################################################################
# 2. Same-region overlap QC
#
# Retain an isolate if its median number of jointly scored cultivars with
# other isolates from the same region is >= PRIMARY_THRESHOLD.
################################################################################

observed <- !is.na(X_ord)
median_shared <- rep(NA_real_, nrow(X_ord))

for (reg in levels(meta$region)) {
  idx <- which(meta$region == reg)
  shared_reg <- tcrossprod(observed[idx, , drop = FALSE])
  diag(shared_reg) <- NA_real_
  median_shared[idx] <- apply(shared_reg, 1, median, na.rm = TRUE)
}

qc_table <- data.frame(
  isolate_id = rownames(X_ord),
  region = as.character(meta$region),
  n_scored = rowSums(observed),
  median_shared = median_shared,
  keep = is.finite(median_shared) & median_shared >= PRIMARY_THRESHOLD,
  stringsAsFactors = FALSE
)

write.csv(qc_table, file.path(OUTPUT_DIR, "isolate_overlap_qc.csv"), row.names = FALSE)

keep <- qc_table$keep
X_primary <- X_ord[keep, , drop = FALSE]
meta_primary <- meta[keep, , drop = FALSE]

message(
  "Overlap QC retained ", nrow(X_primary), " / ", nrow(X_ord),
  " isolates. Europe=", sum(meta_primary$region == "Europe"),
  ", USA=", sum(meta_primary$region == "USA"), "."
)

################################################################################
# 3. Remove zero-overlap isolates only
################################################################################

shared <- tcrossprod(!is.na(X_primary))
diag(shared) <- 1L
zero_neighbors <- lapply(seq_len(nrow(shared)), function(i) which(shared[i, ] == 0L))
degree <- lengths(zero_neighbors)
n_zero_pairs <- sum(degree) / 2

message("Zero-overlap pairs before pruning: ", n_zero_pairs)

if (n_zero_pairs > 0) {
  active <- rep(TRUE, nrow(X_primary))
  n_scored <- rowSums(!is.na(X_primary))
  
  repeat {
    active_idx <- which(active)
    active_degree <- degree[active_idx]
    if (max(active_degree) == 0L) break
    
    candidates <- active_idx[active_degree == max(active_degree)]
    if (length(candidates) > 1L) {
      candidates <- candidates[n_scored[candidates] == min(n_scored[candidates])]
    }
    
    drop_idx <- candidates[1L]
    neighbors <- zero_neighbors[[drop_idx]]
    neighbors <- neighbors[active[neighbors]]
    if (length(neighbors)) degree[neighbors] <- degree[neighbors] - 1L
    
    active[drop_idx] <- FALSE
    degree[drop_idx] <- -1L
  }
  
  write.csv(
    data.frame(
      isolate_id = rownames(X_primary),
      region = as.character(meta_primary$region),
      retained = active
    ),
    file.path(OUTPUT_DIR, "zero_overlap_qc.csv"),
    row.names = FALSE
  )
  
  X_primary <- X_primary[active, , drop = FALSE]
  meta_primary <- meta_primary[active, , drop = FALSE]
}

rm(shared, zero_neighbors, degree)

shared_check <- tcrossprod(!is.na(X_primary))
min_shared <- min(shared_check[upper.tri(shared_check)])
stopifnot(min_shared >= 1)
rm(shared_check)

primary_ids <- rownames(X_primary)
message(
  "Canonical ordinal set: ", nrow(X_primary),
  " isolates; minimum pairwise shared cultivars = ", min_shared, "."
)

################################################################################
# 4. Raw Gower distance
#
# Both are computed on exactly the same isolate set.
################################################################################

compute_raw_gower <- function(X) {
  n <- nrow(X)
  numerator <- matrix(0, n, n)
  overlap <- matrix(0L, n, n)
  
  for (j in seq_len(ncol(X))) {
    x <- X[, j]
    idx <- which(!is.na(x))
    if (length(idx) < 2L) next
    
    delta <- abs(outer(x[idx], x[idx], "-")) / 4
    numerator[idx, idx] <- numerator[idx, idx] + delta
    overlap[idx, idx] <- overlap[idx, idx] + 1L
  }
  
  D <- numerator / overlap
  diag(D) <- 0
  dimnames(D) <- list(rownames(X), rownames(X))
  dimnames(overlap) <- dimnames(D)
  
  list(D = D, overlap = overlap)
}

raw_cache <- file.path(CACHE_DIR, paste0("gower_raw_t", PRIMARY_THRESHOLD, ".rds"))

if (file.exists(raw_cache)) {
  message("Loading cached raw Gower distance.")
  gower_raw <- readRDS(raw_cache)
} else {
  message("Computing raw Gower distance.")
  gower_raw <- compute_raw_gower(X_primary)
  saveRDS(gower_raw, raw_cache)
}

stopifnot(
  identical(rownames(gower_raw$D), primary_ids),
  !anyNA(gower_raw$D),
  all(is.finite(gower_raw$D))
)

D <- gower_raw$D
overlap <- gower_raw$overlap

stopifnot(
  identical(rownames(D), primary_ids),
  identical(colnames(D), primary_ids),
  !anyNA(D),
  all(is.finite(D))
)

message("Raw Gower distance matrix ready (n=", nrow(D), ").")
################################################################################
# 5. PERMANOVA: overall regional phenotype difference
################################################################################

eu_idx <- which(meta_primary$region == "Europe")
us_idx <- which(meta_primary$region == "USA")

n_perm_use <- min(N_PERMANOVA_PER_REGION, length(eu_idx), length(us_idx))
set.seed(1)
perm_idx <- c(sample(eu_idx, n_perm_use), sample(us_idx, n_perm_use))
perm_meta <- data.frame(region = droplevels(meta_primary$region[perm_idx]))

permanova <- adonis2(
  as.dist(D[perm_idx, perm_idx, drop = FALSE]) ~ region,
  data = perm_meta,
  permutations = N_PERMANOVA_PERM
)

print(permanova)
write.csv(
  as.data.frame(permanova),
  file.path(OUTPUT_DIR, "permanova.csv")
)

#-------------------------------------------------------------------------------
#Number of permutations: 999
#Df SumOfSqs      R2      F Pr(>F)
#Model       1   46.511 0.17645 856.57  0.001 ***
#  Residual 3998  217.086 0.82355
#Total    3999  263.596 1.00000
#---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#-------------------------------------------------------------------------------

################################################################################
# 6. PERMDISP: regional dispersion
################################################################################

permdisp_cache <- file.path(
  CACHE_DIR,
  paste0("permdisp_t", PRIMARY_THRESHOLD, ".rds")
)

if (file.exists(permdisp_cache)) {
  message("Loading cached PERMDISP result.")
  permdisp <- readRDS(permdisp_cache)
} else {
  message("Running PERMDISP.")
  
  bd <- betadisper(
    as.dist(D),
    meta_primary$region,
    type = "median",
    bias.adjust = TRUE,
    add = "lingoes"
  )
  
  set.seed(1)
  bd_perm <- permutest(bd, permutations = N_PERMDISP_PERM)
  permdisp <- list(bd = bd, permutation = bd_perm)
  saveRDS(permdisp, permdisp_cache)
}

dispersion_summary <- data.frame(
  region = levels(meta_primary$region),
  n = as.numeric(table(meta_primary$region)),
  mean_distance_to_median = as.numeric(tapply(permdisp$bd$distances, meta_primary$region, mean)),
  sd_distance_to_median = as.numeric(tapply(permdisp$bd$distances, meta_primary$region, sd))
)

eu <- dispersion_summary[dispersion_summary$region == "Europe", ]
us <- dispersion_summary[dispersion_summary$region == "USA", ]

pooled_sd <- sqrt(
  ((eu$n - 1) * eu$sd_distance_to_median^2 +
     (us$n - 1) * us$sd_distance_to_median^2) /
    (eu$n + us$n - 2)
)

cohens_d <- (eu$mean_distance_to_median - us$mean_distance_to_median) / pooled_sd
message("PERMDISP Cohen's d = ", round(cohens_d, 3))
print(permdisp$permutation)

write.csv(
  dispersion_summary,
  file.path(OUTPUT_DIR, "permdisp_summary.csv"),
  row.names = FALSE
)

#-------------------------------------------------------------------------------
#PERMDISP Cohen's d = 0.234
#
#Number of permutations: 999
#
#Response: Distances
#Df   Sum Sq    Mean Sq      F N.Perm Pr(>F)
#Groups        1 0.000609 0.00060909 106.96    999  0.001 ***
#  Residuals 10000 0.056946 0.00000569
#---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#-------------------------------------------------------------------------------

################################################################################
# 7. Balanced mean pairwise phenotype distance
################################################################################

set.seed(1)

balanced_distance <- data.frame(
  replicate = seq_len(N_BALANCED_REPS),
  Europe = NA_real_,
  USA = NA_real_,
  difference_Europe_minus_USA = NA_real_
)

for (i in seq_len(N_BALANCED_REPS)) {
  eu_sub <- sample(eu_idx, N_BALANCED)
  us_sub <- sample(us_idx, N_BALANCED)
  
  D_eu <- D[eu_sub, eu_sub, drop = FALSE]
  D_us <- D[us_sub, us_sub, drop = FALSE]
  
  balanced_distance$Europe[i] <- mean(D_eu[upper.tri(D_eu)])
  balanced_distance$USA[i] <- mean(D_us[upper.tri(D_us)])
  balanced_distance$difference_Europe_minus_USA[i] <-
    balanced_distance$Europe[i] - balanced_distance$USA[i]
}

message(
  "Balanced pairwise Gower: Europe=", round(mean(balanced_distance$Europe), 4),
  ", USA=", round(mean(balanced_distance$USA), 4),
  ", Europe-USA=", round(mean(balanced_distance$difference_Europe_minus_USA), 4),
  "; Europe > USA in ",
  round(100 * mean(balanced_distance$difference_Europe_minus_USA > 0), 1),
  "% of replicates."
)

write.csv(
  balanced_distance,
  file.path(OUTPUT_DIR, "balanced_pairwise_distance.csv"),
  row.names = FALSE
)

#-------------------------------------------------------------------------------
#Balanced pairwise Gower: Europe=0.3083, USA=0.2778, Europe-USA=0.0305; Europe > USA in 99.4% of replicates.
#-------------------------------------------------------------------------------


################################################################################
# 8. Phenotype richness across clustering scales            --------------------------> NEED TO CHECK 
################################################################################

message("Clustering phenotype distance matrix for richness.")
hc <- hclust( as.dist(D), method = "complete")

richness_summary <- vector("list", length(RICHNESS_HEIGHTS))
set.seed(1)

for (h_i in seq_along(RICHNESS_HEIGHTS)) {
  h <- RICHNESS_HEIGHTS[h_i]
  clusters <- cutree(hc, h = h)
  richness_diff <- numeric(RICHNESS_REPS)
  
  for (r in seq_len(RICHNESS_REPS)) {
    eu_sub <- sample(eu_idx, RICHNESS_N)
    us_sub <- sample(us_idx, RICHNESS_N)
    
    richness_eu <- length(unique(clusters[eu_sub]))
    richness_us <- length(unique(clusters[us_sub]))
    richness_diff[r] <- richness_eu - richness_us
  }
  
  richness_summary[[h_i]] <- data.frame(
    cluster_height = h,
    n_clusters_total = length(unique(clusters)),
    mean_richness_difference = mean(richness_diff),
    fraction_europe_richer = mean(richness_diff > 0),
    q025 = unname(quantile(richness_diff, 0.025)),
    q975 = unname(quantile(richness_diff, 0.975))
  )
}

richness_summary <- bind_rows(richness_summary)
print(richness_summary)

write.csv(
  richness_summary,
  file.path(OUTPUT_DIR, "richness.csv"),
  row.names = FALSE
)

p_richness <- ggplot(
  richness_summary,
  aes(x = cluster_height, y = mean_richness_difference)
) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_ribbon(aes(ymin = q025, ymax = q975), alpha = 0.2) +
  geom_line() +
  geom_point() +
  labs(
    x = "Cluster height",
    y = "Richness difference (Europe - USA)",
    title = "Phenotype richness"
  ) +
  theme_classic()

ggsave(
  file.path(OUTPUT_DIR, "richness.pdf"),
  p_richness,
  width = 7,
  height = 5
)

################################################################################
# 9. Annual virulence turnover
#
# Use the FULL binary population, not the overlap-QC subset.
################################################################################

year_counts <- meta %>%
  count(region, Year.listed, name = "n_isolates") %>%
  filter(is.finite(Year.listed))

valid_region_years <- year_counts %>%
  filter(n_isolates >= MIN_ISOLATES_PER_YEAR)

turnover_rows <- list()
row_i <- 0L

for (reg in levels(meta$region)) {
  years_reg <- valid_region_years %>%
    filter(region == reg) %>%
    arrange(Year.listed) %>%
    pull(Year.listed)
  
  if (length(years_reg) < 2L) next
  
  for (i in seq_len(length(years_reg) - 1L)) {
    y1 <- years_reg[i]
    y2 <- years_reg[i + 1L]
    
    # Do not bridge missing calendar years.
    if (y2 - y1 != 1) next
    
    idx1 <- which(meta$region == reg & meta$Year.listed == y1)
    idx2 <- which(meta$region == reg & meta$Year.listed == y2)
    
    n1 <- colSums(!is.na(X_bin[idx1, , drop = FALSE]))
    n2 <- colSums(!is.na(X_bin[idx2, , drop = FALSE]))
    
    freq1 <- colMeans(X_bin[idx1, , drop = FALSE], na.rm = TRUE)
    freq2 <- colMeans(X_bin[idx2, , drop = FALSE], na.rm = TRUE)
    
    freq1[n1 < MIN_ISOLATES_PER_CULTIVAR_YEAR] <- NA_real_
    freq2[n2 < MIN_ISOLATES_PER_CULTIVAR_YEAR] <- NA_real_
    
    shared_cultivars <- which(is.finite(freq1) & is.finite(freq2))
    
    if (length(shared_cultivars) < MIN_SHARED_CULTIVARS_TURNOVER) next
    
    a <- freq1[shared_cultivars]
    b <- freq2[shared_cultivars]
    
    denom <- sum(a + b)
    bray <- if (denom == 0) 0 else sum(abs(a - b)) / denom
    
    row_i <- row_i + 1L
    turnover_rows[[row_i]] <- data.frame(
      region = reg,
      year_from = y1,
      year_to = y2,
      n_isolates_from = length(idx1),
      n_isolates_to = length(idx2),
      n_shared_cultivars = length(shared_cultivars),
      turnover_bray_curtis = bray,
      mean_absolute_frequency_change = mean(abs(a - b))
    )
  }
}

turnover <- bind_rows(turnover_rows)
write.csv(turnover, file.path(OUTPUT_DIR, "turnover_annual.csv"), row.names = FALSE)

message(
  "Annual turnover transitions: Europe=", sum(turnover$region == "Europe"),
  ", USA=", sum(turnover$region == "USA"), "."
)

################################################################################
# 10. Simple turnover episodicity summaries
################################################################################

gini <- function(x) {
  x <- sort(x[is.finite(x)])
  if (length(x) == 0L || sum(x) == 0) return(NA_real_)
  n <- length(x)
  (2 * sum(seq_len(n) * x) / (n * sum(x))) - (n + 1) / n
}

episodicity_summary <- turnover %>%
  group_by(region) %>%
  summarise(
    n_transitions = n(),
    mean_turnover = mean(turnover_bray_curtis),
    variance = var(turnover_bray_curtis),
    mad = mad(turnover_bray_curtis),
    max_turnover = max(turnover_bray_curtis),
    cv = sd(turnover_bray_curtis) / mean(turnover_bray_curtis),
    gini = gini(turnover_bray_curtis),
    concentration_top_fraction = {
      x <- sort(turnover_bray_curtis, decreasing = TRUE)
      k <- max(1L, ceiling(length(x) * TOP_FRACTION))
      sum(x[seq_len(k)]) / sum(x)
    },
    .groups = "drop"
  )

print(episodicity_summary)
write.csv(
  episodicity_summary,
  file.path(OUTPUT_DIR, "turnover_episodicity_summary.csv"),
  row.names = FALSE
)

################################################################################
# 11. Simple bootstrap of USA - Europe episodicity
################################################################################

episodicity_metric <- function(x, metric) {
  switch(
    metric,
    gini = gini(x),
    variance = var(x),
    mad = mad(x),
    max_turnover = max(x),
    stop("Unknown metric")
  )
}

bootstrap_episodicity <- function(metric, n_boot = 999) {
  eu <- turnover$turnover_bray_curtis[turnover$region == "Europe"]
  us <- turnover$turnover_bray_curtis[turnover$region == "USA"]
  
  observed <- episodicity_metric(us, metric) - episodicity_metric(eu, metric)
  diffs <- numeric(n_boot)
  
  for (i in seq_len(n_boot)) {
    eu_b <- sample(eu, length(eu), replace = TRUE)
    us_b <- sample(us, length(us), replace = TRUE)
    diffs[i] <- episodicity_metric(us_b, metric) - episodicity_metric(eu_b, metric)
  }
  
  data.frame(
    metric = metric,
    observed_difference_USA_minus_Europe = observed,
    q025 = unname(quantile(diffs, 0.025)),
    q975 = unname(quantile(diffs, 0.975)),
    fraction_USA_greater = mean(diffs > 0)
  )
}

set.seed(1)
episodicity_bootstrap <- bind_rows(lapply(
  c("gini", "variance", "mad", "max_turnover"),
  bootstrap_episodicity,
  n_boot = TURNOVER_BOOTSTRAPS
))

print(episodicity_bootstrap)
write.csv(
  episodicity_bootstrap,
  file.path(OUTPUT_DIR, "turnover_episodicity_bootstrap.csv"),
  row.names = FALSE
)

################################################################################
# 12. Turnover plot
################################################################################

p_turnover <- ggplot(
  turnover,
  aes(x = year_to, y = turnover_bray_curtis, group = region)
) +
  geom_line() +
  geom_point() +
  facet_wrap(~ region, ncol = 1, scales = "free_x") +
  labs(
    x = "Year",
    y = "Bray-Curtis turnover",
    title = "Annual virulence turnover"
  ) +
  theme_classic()

ggsave(
  file.path(OUTPUT_DIR, "turnover_annual.pdf"),
  p_turnover,
  width = 8,
  height = 6
)

message(
  "\nAnalysis complete.\n",
  "Canonical ordinal isolates: ", nrow(X_primary), "\n",
  "Outputs: ", normalizePath(OUTPUT_DIR)
)
