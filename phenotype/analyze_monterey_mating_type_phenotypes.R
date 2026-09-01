#!/usr/bin/env Rscript

################################################################################
# analyze_monterey_mating_type_phenotypes.R
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(tibble)
  library(Rtsne)
  library(pheatmap)
  library(igraph)
})

set.seed(1)

################################################################################
# 0. Parameters
################################################################################

INPUT_FILE <- "../US_vs_EU/phenotype_metadata.txt"
OUTPUT_DIR <- "Monterey_B1_phenotype"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

TARGET_COUNTY <- "Monterey"
TARGET_STATE  <- NULL

MATING_TYPE_COL <- NULL
PHENO_COLS <- 8:94
TIME_BIN_WIDTH <- 5

VIRULENT_STATES  <- c("(+)", "+")
AVIRULENT_STATES <- c("-", "(-)")

score_map <- c("-" = 0, "(-)" = 1, "%" = 2, "(+)" = 3, "+" = 4)

MIN_PAIRWISE_SHARED_CULTIVARS <- 13

tsne_seed <- 1
tsne_perplexity_max <- 30

MIN_ISOLATES_STATE_YEAR    <- 10
MIN_ISOLATES_COUNTY_YEAR   <- 5
MIN_ISOLATES_MONTEREY_YEAR <- 5

MIN_ISOLATES_PER_YEAR          <- 10
MIN_ISOLATES_PER_CULTIVAR_YEAR <- 5
MIN_SHARED_CULTIVARS_TURNOVER  <- 10

FREQ_DELTA_THRESHOLD <- 0.25
P_ADJ_THRESHOLD       <- 0.05
MIN_N_PER_GROUP_YEAR  <- 3

################################################################################
# 1. Helpers
################################################################################

normalize_county <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\s+County$", "", x, ignore.case = TRUE)
  tolower(x)
}

normalize_mating_type <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("[^A-Z0-9]", "", x)
  case_when(
    x == "B1"   ~ "B1",
    x == "B2"   ~ "B2",
    x == "SELF" ~ "Self",
    TRUE ~ "Unknown"
  )
}

find_mating_type_column <- function(dat, requested = NULL) {
  if (!is.null(requested)) {
    if (!requested %in% names(dat)) stop("Requested MATING_TYPE_COL='", requested, "' not found.")
    return(requested)
  }
  hits <- names(dat)[grepl("mating.*type|matingtype", names(dat), ignore.case = TRUE)]
  if (length(hits) == 1L) return(hits)
  stop(
    "Could not uniquely identify the mating-type column. Candidates: ",
    if (length(hits) == 0L) "none" else paste(hits, collapse = ", "),
    ". Set MATING_TYPE_COL explicitly."
  )
}

# Fixed-scale ordinal Gower distance between two phenotype vectors (0-4 scale).
pair_gower <- function(x, y) {
  ok <- !is.na(x) & !is.na(y)
  n_shared <- sum(ok)
  if (n_shared == 0L) return(c(distance = NA_real_, n_shared = 0))
  c(distance = mean(abs(x[ok] - y[ok]) / 4), n_shared = n_shared)
}

# t-SNE from a precomputed distance matrix.
run_tsne_from_distance <- function(Dmat, seed = 1, perplexity_max = 30) {
  set.seed(seed)
  n <- nrow(Dmat)
  perp <- min(perplexity_max, floor((n - 1) / 3))
  if (perp < 1) stop("Too few isolates for t-SNE (n = ", n, ").")
  out <- Rtsne(as.dist(Dmat), is_distance = TRUE, perplexity = perp, theta = 0.0, pca = FALSE, check_duplicates = FALSE)
  out$Y
}

# Row-wise binomial 95% CI.
add_binomial_ci <- function(df, x_col, n_col) {
  ci <- t(mapply(function(x, n) {
    if (is.na(n) || n == 0) return(c(NA_real_, NA_real_))
    binom.test(x, n)$conf.int
  }, df[[x_col]], df[[n_col]]))
  df$ci_low  <- ci[, 1]
  df$ci_high <- ci[, 2]
  df
}

# Adjusted Rand Index -- agreement between two group-membership vectors.
adjusted_rand_index <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  sum_comb <- function(x) sum(choose(x, 2))
  a_i <- rowSums(tab); b_j <- colSums(tab)
  index <- sum_comb(tab)
  expected <- sum_comb(a_i) * sum_comb(b_j) / choose(n, 2)
  max_index <- 0.5 * (sum_comb(a_i) + sum_comb(b_j))
  if (max_index == expected) return(NA_real_)
  (index - expected) / (max_index - expected)
}

################################################################################
# 2. Load data
################################################################################

dat <- read.delim(INPUT_FILE, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "")
names(dat) <- make.names(names(dat), unique = TRUE)

stopifnot(
  all(c("Unique.ID", "County", "Year.listed") %in% names(dat)),
  !anyDuplicated(dat$Unique.ID),
  max(PHENO_COLS) <= ncol(dat)
)

mating_col <- find_mating_type_column(dat, MATING_TYPE_COL)
message("Using mating-type column: ", mating_col)

year_num   <- suppressWarnings(as.numeric(dat$Year.listed))
county_key <- normalize_county(dat$County)

keep_geo <- county_key == normalize_county(TARGET_COUNTY)
if (!is.null(TARGET_STATE)) {
  stopifnot("State" %in% names(dat))
  keep_geo <- keep_geo & trimws(as.character(dat$State)) == TARGET_STATE
}

meta_all <- tibble(
  isolate_id  = dat$Unique.ID,
  County      = dat$County,
  State       = if ("State" %in% names(dat)) trimws(as.character(dat$State)) else NA_character_,
  Year.listed = year_num,
  TimeBin     = floor(year_num / TIME_BIN_WIDTH) * TIME_BIN_WIDTH,
  mating.type = normalize_mating_type(dat[[mating_col]])
)

pheno_raw <- as.matrix(dat[, PHENO_COLS, drop = FALSE])
rownames(pheno_raw) <- dat$Unique.ID
pheno_raw[!pheno_raw %in% names(score_map)] <- NA_character_

################################################################################
# 3. CA/AZ-wide mating-type dynamics (state, county, Monterey trend)
################################################################################

mt_df <- meta_all %>%
  mutate(mating.type = factor(mating.type, levels = c("B1", "B2", "Self"))) %>%
  filter(State %in% c("CA", "AZ"), !is.na(mating.type), is.finite(Year.listed))

mt_state_year <- mt_df %>%
  count(State, Year.listed, mating.type, name = "n") %>%
  group_by(State, Year.listed) %>%
  mutate(year_n = sum(n), freq = n / year_n) %>%
  ungroup()

mt_state_year_filtered <- mt_state_year %>% filter(year_n >= MIN_ISOLATES_STATE_YEAR)

p_mating_state <- ggplot(mt_state_year_filtered, aes(Year.listed, freq, fill = mating.type)) +
  geom_col(position = "fill") + facet_wrap(~ State) + theme_classic() +
  labs(x = "Year", y = "Mating type proportion", fill = "Mating type")
print(p_mating_state)
ggsave(file.path(OUTPUT_DIR, "CA_AZ_mating_type_proportion.pdf"), p_mating_state, width = 8, height = 4.5)

mt_b1b2 <- mt_df %>% filter(mating.type %in% c("B1", "B2"))
tab_state_mating <- table(mt_b1b2$State, droplevels(mt_b1b2$mating.type))
print(tab_state_mating)
print(fisher.test(tab_state_mating))

ca_county_year <- mt_b1b2 %>%
  filter(State == "CA", !is.na(County), !is.na(Year.listed)) %>%
  mutate(County_clean = tools::toTitleCase(normalize_county(County))) %>%
  group_by(County_clean, Year.listed) %>%
  summarise(n_total = n(), n_B1 = sum(mating.type == "B1"), prop_B1 = n_B1 / n_total, .groups = "drop") %>%
  filter(n_total >= MIN_ISOLATES_COUNTY_YEAR) %>%
  add_binomial_ci("n_B1", "n_total")

county_totals <- ca_county_year %>%
  group_by(County_clean) %>% summarise(total_n = sum(n_total), .groups = "drop") %>%
  mutate(County_label = paste0(County_clean, " (n=", total_n, ")"))

ca_county_plot_df <- ca_county_year %>% inner_join(county_totals, by = "County_clean")

p_ca_county <- ggplot(ca_county_plot_df, aes(Year.listed, prop_B1)) +
  geom_point(aes(size = n_total), alpha = 0.8) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, alpha = 0.5) +
  geom_line() +
  scale_size_continuous(name = "Number of isolates", breaks = c(10, 20, 40, 60, 80), range = c(2, 8)) +
  facet_wrap(~ County_label) + theme_classic() + labs(x = "Year", y = "B1 proportion")
print(p_ca_county)
ggsave(file.path(OUTPUT_DIR, "CA_county_B1_proportion.pdf"), p_ca_county, width = 10, height = 7)

# --- Monterey County B1 frequency over time ---
# FIX: report BOTH the true full-record mean (mean_B1_overall, computed before
# any per-year coverage filter) and the mean restricted to adequately-sampled
# years (mean_B1_filtered). The dashed baseline plotted uses mean_B1_overall,
# since "historical mean B1 frequency" should mean the true long-run average,
# not an average conditioned on which years happened to be well-sampled.

monterey_mt_raw <- mt_b1b2 %>%
  filter(State == "CA", normalize_county(County) == normalize_county("Monterey"), !is.na(Year.listed)) %>%
  group_by(Year.listed) %>%
  summarise(n_total = n(), n_B1 = sum(mating.type == "B1"), prop_B1 = n_B1 / n_total, .groups = "drop")

mean_B1_overall <- sum(monterey_mt_raw$n_B1) / sum(monterey_mt_raw$n_total)

monterey_mt <- monterey_mt_raw %>%
  filter(n_total >= MIN_ISOLATES_MONTEREY_YEAR) %>%
  add_binomial_ci("n_B1", "n_total")

mean_B1_filtered <- sum(monterey_mt$n_B1) / sum(monterey_mt$n_total)

message(
  "Monterey B1 mean frequency -- full record: ", round(mean_B1_overall, 3),
  "  |  adequately-sampled years only: ", round(mean_B1_filtered, 3)
)

p_monterey_mt <- ggplot(monterey_mt, aes(Year.listed, prop_B1)) +
  geom_hline(yintercept = mean_B1_overall, linetype = "dashed") +
  geom_point(aes(size = n_total)) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3) +
  geom_line() +
  scale_size_continuous(name = "Number of isolates", breaks = c(10, 20, 40, 60, 80), range = c(2, 8)) +
  theme_classic() + labs(x = "Year", y = "B1 proportion in Monterey")
print(p_monterey_mt)
ggsave(file.path(OUTPUT_DIR, "Monterey_B1_proportion.pdf"), p_monterey_mt, width = 7, height = 4.5)

################################################################################
# 4. Monterey subset + ordinal phenotype matrix
################################################################################

keep <- keep_geo & is.finite(meta_all$Year.listed)
meta_mon_filt <- meta_all[keep, , drop = FALSE]
pheno_mon     <- pheno_raw[keep, , drop = FALSE]
stopifnot(identical(meta_mon_filt$isolate_id, rownames(pheno_mon)))

message(
  "Retained ", nrow(meta_mon_filt), " Monterey isolates ",
  "(mating type known for ", sum(meta_mon_filt$mating.type != "Unknown"), ")."
)

X_mon <- matrix(
  score_map[as.character(pheno_mon)],
  nrow = nrow(pheno_mon), ncol = ncol(pheno_mon), dimnames = dimnames(pheno_mon)
)
storage.mode(X_mon) <- "numeric"

################################################################################
# 5. Pairwise Gower distance matrix -- raw (biology/stats) vs. imputed (t-SNE)
################################################################################

n_iso <- nrow(X_mon)
Dmat_mon <- matrix(NA_real_, n_iso, n_iso, dimnames = list(rownames(X_mon), rownames(X_mon)))

for (i in seq_len(n_iso - 1L)) {
  for (j in (i + 1L):n_iso) {
    res <- pair_gower(X_mon[i, ], X_mon[j, ])
    d <- if (res["n_shared"] >= MIN_PAIRWISE_SHARED_CULTIVARS) res["distance"] else NA_real_
    Dmat_mon[i, j] <- d
    Dmat_mon[j, i] <- d
  }
}
diag(Dmat_mon) <- 0

na_frac <- rowMeans(is.na(Dmat_mon))
MAX_NA_FRAC <- 0.5
keep_iso <- na_frac <= MAX_NA_FRAC
message(
  "Dropping ", sum(!keep_iso), " of ", n_iso,
  " Monterey isolates with insufficient shared-cultivar coverage for embedding."
)

Dmat_mon <- Dmat_mon[keep_iso, keep_iso, drop = FALSE]
meta_mon_filt <- meta_mon_filt %>% filter(isolate_id %in% rownames(Dmat_mon))
X_mon_filt <- X_mon[rownames(Dmat_mon), , drop = FALSE]

# --- Raw vs. imputed split ---
# Dmat_mon_raw retains NA for any pair below MIN_PAIRWISE_SHARED_CULTIVARS.
# This is the ONLY object used for grouping/biological inference (Sections 7-9).
# Dmat_mon_tsne is mean-imputed and used ONLY for the 2D t-SNE embedding
# (Section 6). `Dmat_mon` itself is not referenced again below this point.
Dmat_mon_raw <- Dmat_mon

Dmat_mon_tsne <- Dmat_mon_raw
if (anyNA(Dmat_mon_tsne)) {
  mean_d <- mean(Dmat_mon_tsne, na.rm = TRUE)
  Dmat_mon_tsne[is.na(Dmat_mon_tsne)] <- mean_d
}

################################################################################
# 6. t-SNE embedding (visualization only -- uses Dmat_mon_tsne)
################################################################################

tsne_mon <- run_tsne_from_distance(Dmat_mon_tsne, seed = tsne_seed, perplexity_max = tsne_perplexity_max)

meta_mon_filt_no_id <- meta_mon_filt %>%
  dplyr::select(-dplyr::any_of("ID"))

tsne_mon_df <- data.frame(
  tSNE1 = tsne_mon[, 1], tSNE2 = tsne_mon[, 2],
  ID = rownames(Dmat_mon_tsne), meta_mon_filt_no_id, check.names = FALSE
) %>%
  mutate(
    Year.listed = as.integer(Year.listed),
    mating.type = factor(mating.type, levels = c("B1", "B2", "Self", "Unknown"))
  )

mating_colors <- c("B1" = "#E41A1C", "B2" = "#4DAF4A", "Self" = "#984EA3", "Unknown" = "grey70")

p_tsne_mating <- ggplot(tsne_mon_df %>% arrange(mating.type == "Unknown"), aes(tSNE1, tSNE2, color = mating.type)) +
  geom_point(size = 1.5, alpha = 0.8) +
  scale_color_manual(values = mating_colors, drop = FALSE) +
  theme_classic() + labs(x = "tSNE1", y = "tSNE2", color = "Mating type")
print(p_tsne_mating)
ggsave(file.path(OUTPUT_DIR, "Monterey_tsne_mating_type.pdf"), p_tsne_mating, width = 7, height = 5.5)

year_levels <- sort(unique(na.omit(tsne_mon_df$Year.listed)))
tsne_by_year_df <- tidyr::crossing(plot_year = year_levels, tsne_mon_df) %>%
  mutate(in_panel_year = Year.listed == plot_year)

p_tsne_by_year <- ggplot(tsne_by_year_df, aes(tSNE1, tSNE2)) +
  geom_point(data = filter(tsne_by_year_df, !in_panel_year), color = "grey85", size = 0.6, alpha = 0.25) +
  geom_point(data = filter(tsne_by_year_df, in_panel_year), aes(color = mating.type), size = 1.3, alpha = 0.9) +
  scale_color_manual(values = mating_colors, drop = FALSE) +
  facet_wrap(~ plot_year, ncol = 5) + theme_classic() +
  labs(x = "tSNE1", y = "tSNE2", color = "Mating type")
print(p_tsne_by_year)
ggsave(
  file.path(OUTPUT_DIR, "Monterey_tsne_by_year.pdf"), p_tsne_by_year,
  width = 14, height = max(6, 2.4 * ceiling(length(year_levels) / 5))
)

################################################################################
# 7. Define B1-I / B1-II from dominant phenotypes during B1 peak periods
################################################################################
#
# Biological logic:
#   1. Use B1 isolates from each B1-frequency peak as the initial seed pool.
#   2. Find the dominant phenotype by trimming the most distant seed isolates.
#   3. Recalculate the phenotype center from this core.
#   4. Search ALL Monterey B1 isolates for phenotypes sufficiently close to
#      that center.
#
# Thus, collection time identifies the epidemiological event of interest,
# but not every B1 isolate in that interval is automatically assigned to the
# focal phenotype group.
################################################################################

# Peak periods used to identify the two expanding B1 phenotype backgrounds.
# Adjust these if you want a narrower peak-year definition.
B1_I_YEAR_MIN  <- 2014
B1_I_YEAR_MAX  <- 2019

B1_II_YEAR_MIN <- 2024
B1_II_YEAR_MAX <- 2025

# Group-definition parameters, matching the logic of the original script.
B1_SEED_QUANTILE      <- 0.80
B1_EXPANSION_QUANTILE <- 0.95
B1_MIN_OVERLAP        <- MIN_PAIRWISE_SHARED_CULTIVARS


# --------------------------------------------------------------------------
# Distance between one isolate and a phenotype centroid.
# Uses only cultivars scored in BOTH the isolate and the centroid.
# --------------------------------------------------------------------------

dist_to_center <- function(x, center, min_overlap = 13) {
  
  keep <- !is.na(x) & !is.na(center)
  
  if (sum(keep) < min_overlap) {
    return(NA_real_)
  }
  
  mean(abs(x[keep] - center[keep]) / 4)
}


# --------------------------------------------------------------------------
# Define the dominant B1 phenotype associated with one peak interval.
# --------------------------------------------------------------------------

define_b1_group <- function(
    meta,
    X,
    year_min,
    year_max,
    mating_type = "B1",
    seed_quantile = 0.80,
    expansion_quantile = 0.95,
    min_overlap = 13
) {
  
  # Initial seed pool = B1 isolates observed during the B1-frequency peak.
  seed_ids <- meta %>%
    filter(
      mating.type == mating_type,
      Year.listed >= year_min,
      Year.listed <= year_max,
      ID %in% rownames(X)
    ) %>%
    pull(ID)
  
  if (length(seed_ids) < 3) {
    stop(
      "Too few B1 seed isolates from ",
      year_min, "-", year_max,
      ": n = ", length(seed_ids)
    )
  }
  
  # Initial centroid from all peak-period B1 isolates.
  center0 <- colMeans(
    X[seed_ids, , drop = FALSE],
    na.rm = TRUE
  )
  
  # Distance of each seed isolate to the initial center.
  seed_dist0 <- sapply(
    seed_ids,
    function(id) {
      dist_to_center(
        X[id, ],
        center0,
        min_overlap = min_overlap
      )
    }
  )
  
  valid_seed <- is.finite(seed_dist0)
  
  if (sum(valid_seed) < 3) {
    stop(
      "Too few seed isolates have adequate phenotype overlap for ",
      year_min, "-", year_max
    )
  }
  
  # Retain the central fraction of the peak-period population.
  core_cutoff <- quantile(
    seed_dist0[valid_seed],
    seed_quantile,
    na.rm = TRUE
  )
  
  core_ids <- names(seed_dist0)[
    is.finite(seed_dist0) &
      seed_dist0 <= core_cutoff
  ]
  
  # Refined centroid from the dominant core phenotype.
  center <- colMeans(
    X[core_ids, , drop = FALSE],
    na.rm = TRUE
  )
  
  # Recalculate distance of EVERY Monterey isolate to the refined center.
  all_dist <- sapply(
    rownames(X),
    function(id) {
      dist_to_center(
        X[id, ],
        center,
        min_overlap = min_overlap
      )
    }
  )
  
  # Expansion cutoff based on distances of core members to the refined center.
  core_dist <- all_dist[core_ids]
  
  expansion_cutoff <- quantile(
    core_dist[is.finite(core_dist)],
    expansion_quantile,
    na.rm = TRUE
  )
  
  # Search the full historical B1 record for matching phenotypes.
  expanded_ids <- meta %>%
    filter(
      mating.type == mating_type,
      ID %in% names(all_dist),
      is.finite(all_dist[ID]),
      all_dist[ID] <= expansion_cutoff
    ) %>%
    pull(ID)
  
  list(
    year_min = year_min,
    year_max = year_max,
    seed_ids = seed_ids,
    core_ids = core_ids,
    expanded_ids = expanded_ids,
    initial_center = center0,
    center = center,
    initial_seed_distance = seed_dist0,
    distance = all_dist,
    core_cutoff = core_cutoff,
    expansion_cutoff = expansion_cutoff
  )
}


# --------------------------------------------------------------------------
# Define B1-I and B1-II independently.
# --------------------------------------------------------------------------

X_B1_analysis <- X_mon_filt

b1_1 <- define_b1_group(
  meta = tsne_mon_df,
  X = X_B1_analysis,
  year_min = B1_I_YEAR_MIN,
  year_max = B1_I_YEAR_MAX,
  seed_quantile = B1_SEED_QUANTILE,
  expansion_quantile = B1_EXPANSION_QUANTILE,
  min_overlap = B1_MIN_OVERLAP
)

b1_2 <- define_b1_group(
  meta = tsne_mon_df,
  X = X_B1_analysis,
  year_min = B1_II_YEAR_MIN,
  year_max = B1_II_YEAR_MAX,
  seed_quantile = B1_SEED_QUANTILE,
  expansion_quantile = B1_EXPANSION_QUANTILE,
  min_overlap = B1_MIN_OVERLAP
)


B1_I_ids  <- b1_1$expanded_ids
B1_II_ids <- b1_2$expanded_ids


# --------------------------------------------------------------------------
# Sanity check: the two groups should not overlap.
# --------------------------------------------------------------------------

overlap_ids <- intersect(B1_I_ids, B1_II_ids)

if (length(overlap_ids) > 0L) {
  
  print(
    tibble(
      ID = overlap_ids,
      dist_B1_I = b1_1$distance[overlap_ids],
      dist_B1_II = b1_2$distance[overlap_ids]
    )
  )
  
  stop(
    length(overlap_ids),
    " B1 isolates satisfy both B1-I and B1-II definitions. ",
    "Inspect these isolates before continuing."
  )
}


# --------------------------------------------------------------------------
# Show how the resulting phenotype groups are distributed through time.
# --------------------------------------------------------------------------

b1_group_history <- tsne_mon_df %>%
  filter(mating.type == "B1") %>%
  mutate(
    B1_group = case_when(
      ID %in% B1_I_ids  ~ "B1-I",
      ID %in% B1_II_ids ~ "B1-II",
      TRUE ~ "Other B1"
    )
  ) %>%
  count(Year.listed, B1_group, name = "n") %>%
  arrange(Year.listed, B1_group)

print(b1_group_history)

write_csv(
  b1_group_history,
  file.path(
    OUTPUT_DIR,
    "B1_I_B1_II_otherB1_by_year.csv"
  )
)


# --------------------------------------------------------------------------
# Diagnostic: how many B1s during each peak belong to the focal phenotype?
# --------------------------------------------------------------------------

peak_membership_summary <- tsne_mon_df %>%
  filter(mating.type == "B1") %>%
  mutate(
    period = case_when(
      Year.listed >= B1_I_YEAR_MIN &
        Year.listed <= B1_I_YEAR_MAX ~ "2014-2019",
      
      Year.listed >= B1_II_YEAR_MIN &
        Year.listed <= B1_II_YEAR_MAX ~ "2023-2025",
      
      TRUE ~ "Other years"
    ),
    B1_group = case_when(
      ID %in% B1_I_ids  ~ "B1-I",
      ID %in% B1_II_ids ~ "B1-II",
      TRUE ~ "Other B1"
    )
  ) %>%
  count(period, B1_group, name = "n") %>%
  group_by(period) %>%
  mutate(
    total_B1 = sum(n),
    proportion = n / total_B1
  ) %>%
  ungroup()

print(peak_membership_summary)

write_csv(
  peak_membership_summary,
  file.path(
    OUTPUT_DIR,
    "B1_peak_membership_summary.csv"
  )
)


# --------------------------------------------------------------------------
# t-SNE visualization.
# t-SNE is visualization only; it was NOT used to define the groups.
# --------------------------------------------------------------------------

tsne_mon_df <- tsne_mon_df %>%
  mutate(
    B1_group = case_when(
      ID %in% B1_I_ids  ~ "B1-I",
      ID %in% B1_II_ids ~ "B1-II",
      mating.type == "B1" ~ "Other B1",
      TRUE ~ "non-B1"
    )
  )

p_B1_groups <- ggplot(tsne_mon_df, aes(tSNE1, tSNE2)) +
  
  geom_point(
    color = "grey85",
    size = 1,
    alpha = 0.4
  ) +
  
  geom_point(
    data = tsne_mon_df %>% filter(B1_group == "Other B1"),
    aes(color = B1_group),
    size = 1.5,
    alpha = 0.8
  ) +
  
  geom_point(
    data = tsne_mon_df %>%
      filter(B1_group %in% c("B1-I", "B1-II")),
    aes(color = B1_group),
    size = 2
  ) +
  
  theme_classic() +
  
  labs(
    x = "tSNE1",
    y = "tSNE2",
    color = NULL,
    title = "Monterey B1 phenotype groups"
  )

print(p_B1_groups)

ggsave(
  file.path(
    OUTPUT_DIR,
    "Monterey_B1_I_B1_II_otherB1_tsne.pdf"
  ),
  p_B1_groups,
  width = 6.5,
  height = 5.5
)


################################################################################
# 8. Quantify B1-I / B1-II cohesion and phenotypic separation
################################################################################
#
# A. Mean/median pairwise Gower distance within B1-I
# B. Mean/median pairwise Gower distance within B1-II
# C. Mean/median pairwise Gower distance between B1-I and B1-II
#
# Pairwise summaries are descriptive because distances are non-independent.
#
# PERMANOVA is used as the formal multivariate test of B1-I vs B1-II.
# PERMDISP checks whether apparent separation could instead reflect unequal
# within-group dispersion.
################################################################################


# --------------------------------------------------------------------------
# Pairwise-distance extraction.
# Uses the RAW Gower distance matrix; no imputation.
# --------------------------------------------------------------------------

extract_within_distances <- function(ids, D, label) {
  
  ids <- intersect(ids, rownames(D))
  
  M <- D[ids, ids, drop = FALSE]
  
  vals <- M[upper.tri(M)]
  
  tibble(
    comparison = label,
    distance = vals
  ) %>%
    filter(is.finite(distance))
}


extract_between_distances <- function(ids1, ids2, D, label) {
  
  ids1 <- intersect(ids1, rownames(D))
  ids2 <- intersect(ids2, colnames(D))
  
  M <- D[ids1, ids2, drop = FALSE]
  
  tibble(
    comparison = label,
    distance = as.vector(M)
  ) %>%
    filter(is.finite(distance))
}


pairwise_B1_distances <- bind_rows(
  
  extract_within_distances(
    B1_I_ids,
    Dmat_mon_raw,
    "Within B1-I"
  ),
  
  extract_within_distances(
    B1_II_ids,
    Dmat_mon_raw,
    "Within B1-II"
  ),
  
  extract_between_distances(
    B1_I_ids,
    B1_II_ids,
    Dmat_mon_raw,
    "B1-I vs B1-II"
  )
)


distance_summary <- pairwise_B1_distances %>%
  group_by(comparison) %>%
  summarise(
    n_pairwise_comparisons = n(),
    mean_distance = mean(distance),
    median_distance = median(distance),
    sd_distance = sd(distance),
    q25 = quantile(distance, 0.25),
    q75 = quantile(distance, 0.75),
    .groups = "drop"
  )

print(distance_summary)

write_csv(
  pairwise_B1_distances,
  file.path(
    OUTPUT_DIR,
    "B1_I_B1_II_pairwise_Gower_distances.csv"
  )
)

write_csv(
  distance_summary,
  file.path(
    OUTPUT_DIR,
    "B1_I_B1_II_Gower_distance_summary.csv"
  )
)


# --------------------------------------------------------------------------
# Distance-distribution plot.
# Do NOT attach a Wilcoxon test here because pairwise distances are not
# statistically independent.
# --------------------------------------------------------------------------

pairwise_B1_distances <- pairwise_B1_distances %>%
  mutate(
    comparison = factor(
      comparison,
      levels = c(
        "Within B1-I",
        "Within B1-II",
        "B1-I vs B1-II"
      )
    )
  )

p_B1_dist <- ggplot(
  pairwise_B1_distances,
  aes(comparison, distance)
) +
  
  geom_boxplot(
    outlier.shape = NA,
    width = 0.55
  ) +
  
  geom_jitter(
    width = 0.15,
    alpha = 0.25,
    size = 0.9
  ) +
  
  theme_classic() +
  
  labs(
    x = NULL,
    y = "Pairwise Gower distance",
    title = "Phenotypic cohesion and separation of B1-I and B1-II"
  )

print(p_B1_dist)

ggsave(
  file.path(
    OUTPUT_DIR,
    "B1_I_B1_II_within_between_Gower_distance.pdf"
  ),
  p_B1_dist,
  width = 6,
  height = 5
)


################################################################################
# 8b. PERMANOVA / PERMDISP
################################################################################
#
# adonis2() and betadisper() require a complete distance matrix.
# We therefore retain the largest subset of B1-I/B1-II isolates for which
# every pair has >= MIN_PAIRWISE_SHARED_CULTIVARS shared observations.
#
# We DO NOT impute distances for this test.
################################################################################


make_complete_distance_subset <- function(
    ids,
    D,
    group_vector
) {
  
  ids <- intersect(ids, rownames(D))
  
  M <- D[ids, ids, drop = FALSE]
  g <- group_vector[ids]
  
  # Iteratively remove the isolate involved in the largest number of
  # invalid pairwise comparisons until the distance matrix is complete.
  repeat {
    
    missing_per_isolate <- rowSums(is.na(M))
    
    if (all(missing_per_isolate == 0L)) {
      break
    }
    
    worst <- names(which.max(missing_per_isolate))
    
    message(
      "PERMANOVA coverage filtering: removing ",
      worst,
      " (",
      max(missing_per_isolate),
      " invalid pairwise distances)"
    )
    
    keep <- setdiff(rownames(M), worst)
    
    M <- M[keep, keep, drop = FALSE]
    g <- g[keep]
  }
  
  list(
    distance_matrix = M,
    group = factor(g),
    ids = rownames(M)
  )
}


B1_test_group <- c(
  setNames(
    rep("B1-I", length(B1_I_ids)),
    B1_I_ids
  ),
  setNames(
    rep("B1-II", length(B1_II_ids)),
    B1_II_ids
  )
)

B1_test_ids <- c(B1_I_ids, B1_II_ids)


B1_complete <- make_complete_distance_subset(
  ids = B1_test_ids,
  D = Dmat_mon_raw,
  group_vector = B1_test_group
)


D_B1_test <- as.dist(
  B1_complete$distance_matrix
)

group_B1_test <- B1_complete$group


message("B1-I / B1-II isolates retained for PERMANOVA:")
print(table(group_B1_test))


# --------------------------------------------------------------------------
# PERMANOVA
# --------------------------------------------------------------------------

set.seed(1)

permanova_B1 <- vegan::adonis2(
  D_B1_test ~ group_B1_test,
  permutations = 9999
)

print(permanova_B1)


# --------------------------------------------------------------------------
# PERMDISP
# --------------------------------------------------------------------------

disp_B1 <- vegan::betadisper(
  D_B1_test,
  group = group_B1_test
)

set.seed(1)

permdisp_B1 <- vegan::permutest(
  disp_B1,
  permutations = 9999
)

print(permdisp_B1)


# Group dispersion summary.
dispersion_summary <- tibble(
  ID = names(disp_B1$distances),
  group = group_B1_test,
  distance_to_centroid = disp_B1$distances
) %>%
  group_by(group) %>%
  summarise(
    n = n(),
    mean_distance_to_centroid =
      mean(distance_to_centroid),
    median_distance_to_centroid =
      median(distance_to_centroid),
    .groups = "drop"
  )

print(dispersion_summary)


# --------------------------------------------------------------------------
# Save statistical output.
# --------------------------------------------------------------------------

sink(
  file.path(
    OUTPUT_DIR,
    "B1_I_vs_B1_II_PERMANOVA_PERMDISP.txt"
  )
)

cat(
  "B1-I vs B1-II phenotypic separation\n\n"
)

cat(
  "Pairwise Gower distance summary\n\n"
)
print(distance_summary)

cat(
  "\n\nIsolates retained for complete-distance statistical analysis\n\n"
)
print(table(group_B1_test))

cat(
  "\n\nPERMANOVA\n\n"
)
print(permanova_B1)

cat(
  "\n\nPERMDISP\n\n"
)
print(permdisp_B1)

cat(
  "\n\nDispersion summary\n\n"
)
print(dispersion_summary)

sink()

################################################################################
# 9. B2 distance to B1-I / B1-II group centroid, by year
################################################################################
# Switched from nearest-member distance to centroid distance. Nearest-member
# distance is undefined (NA) for any B2 isolate that fails to share
# >= min_overlap cultivars with EVERY group member, which produced a real
# coverage gap pre-2000 for B1-II (whose members were mostly scored on the
# modern, larger differential panel). The centroid aggregates scores across
# all group members per cultivar (colMeans with na.rm = TRUE), so coverage
# against the centroid is at least as broad as against any single member,
# and typically broader. Reuses dist_to_center() defined in Section 7.

min_overlap_floor <- 10

b2_distance_to_group_centroids <- function(tsne_df, X, group_centers_list, mating_type = "B2",
                                           min_overlap = MIN_PAIRWISE_SHARED_CULTIVARS) {
  stopifnot(!is.null(names(group_centers_list)))
  b2_ids <- tsne_df %>% dplyr::filter(mating.type == mating_type) %>% pull(ID)
  
  dist_cols <- lapply(group_centers_list, function(center) {
    sapply(b2_ids, function(i) dist_to_center(X[i, ], center, min_overlap = min_overlap))
  })
  
  # track coverage (n_shared) alongside distance, since centroid coverage
  # can still vary by isolate/era and is worth being able to inspect
  nshared_cols <- lapply(group_centers_list, function(center) {
    sapply(b2_ids, function(i) {
      keep <- !is.na(X[i, ]) & !is.na(center)
      sum(keep)
    })
  })
  
  dist_df <- as.data.frame(dist_cols) %>%
    rownames_to_column("ID") %>%
    rename_with(~ paste0("dist_", .x), -ID)
  
  nshared_df <- as.data.frame(nshared_cols) %>%
    rownames_to_column("ID") %>%
    rename_with(~ paste0("nshared_", .x), -ID)
  
  stopifnot(setequal(dist_df$ID, b2_ids), setequal(nshared_df$ID, b2_ids))
  
  tsne_df %>%
    filter(ID %in% b2_ids) %>%
    dplyr::select(ID, Year.listed, mating.type) %>%
    left_join(dist_df, by = "ID") %>%
    left_join(nshared_df, by = "ID")
}

# b1_1$center and b1_2$center are the REFINED centroids from Section 7
# (computed from each group's core_ids, not the raw seed pool) -- this keeps
# the centroid consistent with how B1-I/B1-II were actually defined.
b2_dist_df <- b2_distance_to_group_centroids(
  tsne_df = tsne_mon_df, X = X_mon_filt,
  group_centers_list = list(B1_I = b1_1$center, B1_II = b1_2$center),
  min_overlap = min_overlap_floor
)

write_csv(b2_dist_df, file.path(OUTPUT_DIR, "B2_distance_to_B1_group_centroids_by_isolate.csv"))

b2_dist_by_year <- b2_dist_df %>%
  dplyr::select(Year.listed, starts_with("dist_")) %>%
  pivot_longer(starts_with("dist_"), names_to = "group", names_prefix = "dist_", values_to = "distance") %>%
  filter(is.finite(distance)) %>%
  group_by(Year.listed, group) %>%
  summarise(n = n(), median_distance = median(distance), mean_distance = mean(distance),
            q25 = quantile(distance, 0.25), q75 = quantile(distance, 0.75), .groups = "drop") %>%
  arrange(group, Year.listed)

print(b2_dist_by_year, n = Inf)
write_csv(b2_dist_by_year, file.path(OUTPUT_DIR, "B2_distance_to_B1_group_centroids_by_year.csv"))

p_b2_dist_trend <- ggplot(b2_dist_by_year, aes(Year.listed, median_distance, color = group, fill = group)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.7) +
  geom_point(aes(size = n)) +
  theme_classic() +
  labs(x = "Year", y = "B2 phenotype distance to B1-I / B1-II centroid",
       color = "B1 group", fill = "B1 group", size = "n B2 isolates",
       title = "Monterey: B2 phenotypic distance to B1-I / B1-II centroids, by year")
print(p_b2_dist_trend)
ggsave(file.path(OUTPUT_DIR, "B2_distance_to_B1_group_centroids_by_year.pdf"), p_b2_dist_trend, width = 8, height = 5)

suppressPackageStartupMessages(library(patchwork))

################################################################################
# 9b. Combined figure: n cultivars shared (top) + centroid distance (bottom)
################################################################################

nshared_by_year <- b2_dist_df %>%
  dplyr::select(Year.listed, starts_with("nshared_")) %>%
  pivot_longer(starts_with("nshared_"), names_to = "group", names_prefix = "nshared_", values_to = "n_shared") %>%
  filter(is.finite(n_shared)) %>%
  group_by(Year.listed, group) %>%
  summarise(n = n(), median_nshared = median(n_shared), .groups = "drop") %>%
  arrange(group, Year.listed)

write_csv(nshared_by_year, file.path(OUTPUT_DIR, "B2_nshared_to_B1_group_centroids_by_year.csv"))

group_colors_b1 <- c("B1_I" = "#E4572E", "B1_II" = "#2E4CE4")

# shared x-axis limits so both panels line up even where one group has no
# points in a given year
year_range <- range(c(b2_dist_by_year$Year.listed, nshared_by_year$Year.listed))

p_nshared_top <- ggplot(nshared_by_year, aes(Year.listed, median_nshared, color = group)) +
  geom_hline(yintercept = MIN_PAIRWISE_SHARED_CULTIVARS, linetype = "dashed", color = "grey40") +
  geom_line(linewidth = 0.7) +
  geom_point(aes(size = n)) +
  scale_color_manual(values = group_colors_b1, guide = "none") +
  scale_x_continuous(limits = year_range) +
  theme_classic() +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(y = "n cultivars shared\n(vs. group centroid)", size = "n B2 isolates")

p_dist_bottom <- ggplot(b2_dist_by_year, aes(Year.listed, median_distance, color = group, fill = group)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.7) +
  geom_point(aes(size = n)) +
  scale_color_manual(values = group_colors_b1, name = "B1 group") +
  scale_fill_manual(values = group_colors_b1, guide = "none") +
  scale_x_continuous(limits = year_range) +
  theme_classic() +
  labs(x = "Year", y = "B2 phenotype distance\nto B1-I / B1-II centroid", size = "n B2 isolates")

p_b2_dist_trend_combined <- p_nshared_top / p_dist_bottom +
  plot_layout(heights = c(1, 2.2), guides = "collect") +
  plot_annotation(title = "Monterey: B2 phenotypic distance to B1-I / B1-II centroids, by year")

print(p_b2_dist_trend_combined)
ggsave(file.path(OUTPUT_DIR, "B2_distance_to_B1_group_centroids_by_year_with_coverage.pdf"),
       p_b2_dist_trend_combined, width = 8, height = 6.5)


################################################################################
# 9c. QC: minimum-N filtering + core-cultivar-panel sensitivity check
################################################################################

################################################################################
# Prerequisite 1: define core_cultivars_v2 / X_mon_core_v2 / CORE_MIN_OVERLAP_V2
# (originally built during the panel-sensitivity diagnostic, needed by both
# Section 9 QC and Section 10)
################################################################################

CORE_CULTIVAR_MIN_YEAR_COVERAGE <- 0.5

b2_meta_all <- meta_mon_filt %>% filter(mating.type == "B2")
years_with_b2 <- sort(unique(b2_meta_all$Year.listed))

cultivar_year_coverage <- sapply(colnames(X_mon_filt), function(cv) {
  scored_years <- b2_meta_all %>%
    filter(!is.na(X_mon_filt[isolate_id, cv])) %>%
    pull(Year.listed) %>% unique()
  length(scored_years) / length(years_with_b2)
})

core_cultivars_v2 <- names(cultivar_year_coverage)[cultivar_year_coverage >= CORE_CULTIVAR_MIN_YEAR_COVERAGE]
message("Core cultivar panel v2: ", length(core_cultivars_v2), " of ", ncol(X_mon_filt), " cultivars")

X_mon_core_v2 <- X_mon_filt[, core_cultivars_v2, drop = FALSE]
CORE_MIN_OVERLAP_V2 <- max(5, floor(0.6 * length(core_cultivars_v2)))
message("CORE_MIN_OVERLAP_V2 = ", CORE_MIN_OVERLAP_V2)

################################################################################
# Prerequisite 2: define compute_b2_novelty() and run it to get
# b2_novelty_annual / b2_novelty_summary (needed by Section 10)
################################################################################

compute_b2_novelty <- function(meta_mon_filt, X_mon_filt, bin_width,
                               min_overlap = MIN_PAIRWISE_SHARED_CULTIVARS) {
  
  b2_meta <- meta_mon_filt %>%
    filter(mating.type == "B2") %>%
    mutate(TimeBin = floor(Year.listed / bin_width) * bin_width) %>%
    arrange(TimeBin, Year.listed, isolate_id)
  
  b2_ids <- b2_meta$isolate_id
  X_b2 <- X_mon_filt[b2_ids, , drop = FALSE]
  
  novelty_rows <- vector("list", nrow(b2_meta))
  
  for (i in seq_len(nrow(b2_meta))) {
    current_id  <- b2_meta$isolate_id[i]
    current_bin <- b2_meta$TimeBin[i]
    prior_idx <- which(b2_meta$TimeBin < current_bin)
    
    if (length(prior_idx) == 0L) {
      novelty_rows[[i]] <- tibble(
        isolate_id = current_id, TimeBin = current_bin, Year = b2_meta$Year.listed[i],
        novelty = NA_real_, nearest_prior_id = NA_character_,
        nearest_prior_TimeBin = NA_real_, nearest_prior_year = NA_real_,
        shared_with_nearest = NA_integer_, n_valid_prior_comparators = 0L,
        n_prior_pool = 0L
      )
      next
    }
    
    x <- X_b2[current_id, ]
    d <- rep(NA_real_, length(prior_idx))
    shared <- integer(length(prior_idx))
    
    for (q in seq_along(prior_idx)) {
      j <- prior_idx[q]
      res <- pair_gower(x, X_b2[j, ])
      shared[q] <- as.integer(res["n_shared"])
      if (shared[q] >= min_overlap) d[q] <- as.numeric(res["distance"])
    }
    
    valid <- which(is.finite(d))
    
    if (length(valid) == 0L) {
      novelty_rows[[i]] <- tibble(
        isolate_id = current_id, TimeBin = current_bin, Year = b2_meta$Year.listed[i],
        novelty = NA_real_, nearest_prior_id = NA_character_,
        nearest_prior_TimeBin = NA_real_, nearest_prior_year = NA_real_,
        shared_with_nearest = NA_integer_, n_valid_prior_comparators = 0L,
        n_prior_pool = length(prior_idx)
      )
      next
    }
    
    best_local <- valid[which.min(d[valid])]
    best_j <- prior_idx[best_local]
    
    novelty_rows[[i]] <- tibble(
      isolate_id = current_id, TimeBin = current_bin, Year = b2_meta$Year.listed[i],
      novelty = d[best_local], nearest_prior_id = b2_meta$isolate_id[best_j],
      nearest_prior_TimeBin = b2_meta$TimeBin[best_j], nearest_prior_year = b2_meta$Year.listed[best_j],
      shared_with_nearest = shared[best_local], n_valid_prior_comparators = length(valid),
      n_prior_pool = length(prior_idx)
    )
  }
  
  bind_rows(novelty_rows)
}

MIN_OVERLAP_FLOOR <- 1

b2_novelty_annual <- compute_b2_novelty(meta_mon_filt, X_mon_filt, bin_width = 1,
                                        min_overlap = MIN_OVERLAP_FLOOR)

b2_novelty_summary <- b2_novelty_annual %>%
  group_by(TimeBin) %>%
  summarise(
    n_B2 = n(), n_with_novelty = sum(is.finite(novelty)),
    median_novelty = ifelse(n_with_novelty > 0, median(novelty, na.rm = TRUE), NA_real_),
    q25_novelty    = ifelse(n_with_novelty > 0, quantile(novelty, 0.25, na.rm = TRUE), NA_real_),
    q75_novelty    = ifelse(n_with_novelty > 0, quantile(novelty, 0.75, na.rm = TRUE), NA_real_),
    median_n_shared = median(shared_with_nearest, na.rm = TRUE),
    frac_low_overlap = mean(shared_with_nearest < MIN_PAIRWISE_SHARED_CULTIVARS, na.rm = TRUE),
    .groups = "drop"
  )
print(b2_novelty_summary, n = Inf)

################################################################################
# Prerequisite 3: core_trend (novelty on the core panel), needed for the
# dashed overlay line in p_novelty_bottom
################################################################################

b2_novelty_core_v2 <- compute_b2_novelty(meta_mon_filt, X_mon_core_v2, bin_width = 1,
                                         min_overlap = CORE_MIN_OVERLAP_V2)

core_trend <- b2_novelty_core_v2 %>%
  filter(is.finite(novelty)) %>%
  group_by(TimeBin) %>%
  summarise(median_novelty_core = median(novelty), .groups = "drop")

MIN_N_B2_YEAR <- 5

# --- QC 1: drop years with too few B2 isolates behind the distance estimate ---
b2_dist_by_year_filt   <- b2_dist_by_year   %>% filter(n >= MIN_N_B2_YEAR)
nshared_by_year_filt   <- nshared_by_year   %>% filter(n >= MIN_N_B2_YEAR)

message(
  "B2-to-B1-centroid distance: retaining ", nrow(b2_dist_by_year_filt), " of ",
  nrow(b2_dist_by_year), " group-year rows with n >= ", MIN_N_B2_YEAR
)

# --- QC 2: recompute centroids and distances on the fixed core cultivar
# panel (core_cultivars_v2 / CORE_MIN_OVERLAP_V2, defined in Section 10),
# so the trend can be checked for sensitivity to the growing differential
# panel, exactly as done for the B2 novelty analysis. ---

b1_1_center_core <- colMeans(X_mon_core_v2[b1_1$core_ids, , drop = FALSE], na.rm = TRUE)
b1_2_center_core <- colMeans(X_mon_core_v2[b1_2$core_ids, , drop = FALSE], na.rm = TRUE)

b2_dist_df_core <- b2_distance_to_group_centroids(
  tsne_df = tsne_mon_df, X = X_mon_core_v2,
  group_centers_list = list(B1_I = b1_1_center_core, B1_II = b1_2_center_core),
  min_overlap = CORE_MIN_OVERLAP_V2
)

b2_dist_by_year_core <- b2_dist_df_core %>%
  dplyr::select(Year.listed, starts_with("dist_")) %>%
  pivot_longer(starts_with("dist_"), names_to = "group", names_prefix = "dist_", values_to = "distance") %>%
  filter(is.finite(distance)) %>%
  group_by(Year.listed, group) %>%
  summarise(n = n(), median_distance = median(distance), .groups = "drop") %>%
  filter(n >= MIN_N_B2_YEAR) %>%
  arrange(group, Year.listed)

write_csv(b2_dist_by_year_core, file.path(OUTPUT_DIR, "B2_distance_to_B1_group_centroids_core_panel_by_year.csv"))

# --- Side-by-side comparison table: full panel vs. core panel ---
compare_dist_panels <- b2_dist_by_year_filt %>%
  dplyr::select(Year.listed, group, n_full = n, median_distance_full = median_distance) %>%
  full_join(
    b2_dist_by_year_core %>% dplyr::select(Year.listed, group, n_core = n, median_distance_core = median_distance),
    by = c("Year.listed", "group")
  ) %>%
  arrange(group, Year.listed)
print(compare_dist_panels, n = Inf)
write_csv(compare_dist_panels, file.path(OUTPUT_DIR, "B2_distance_to_B1_centroids_full_vs_core_panel.csv"))

# --- Updated combined figure: n-shared (top) + distance with core-panel
# overlay (bottom), both QC-filtered to years with n >= MIN_N_B2_YEAR ---

year_range <- range(c(b2_dist_by_year_filt$Year.listed, nshared_by_year_filt$Year.listed))

p_nshared_top <- ggplot(nshared_by_year_filt, aes(Year.listed, median_nshared, color = group)) +
  geom_hline(yintercept = MIN_PAIRWISE_SHARED_CULTIVARS, linetype = "dashed", color = "grey40") +
  geom_line(linewidth = 0.7) +
  geom_point(aes(size = n)) +
  scale_color_manual(values = group_colors_b1, guide = "none") +
  scale_x_continuous(limits = year_range) +
  ylim(0,40) + 
  theme_classic() +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(y = "n cultivars shared\n(vs. group centroid)", size = "n B2 isolates")

p_dist_bottom <- ggplot(b2_dist_by_year_filt, aes(Year.listed, median_distance, color = group, fill = group)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.7) +
  geom_point(aes(size = n)) +
  geom_line(data = b2_dist_by_year_core,
            aes(x = Year.listed, y = median_distance, color = group),
            linetype = "dashed", linewidth = 0.6, inherit.aes = FALSE) +
  ylim(0, 0.6) + 
  scale_color_manual(values = group_colors_b1, name = "B1 group") +
  scale_fill_manual(values = group_colors_b1, guide = "none") +
  scale_x_continuous(limits = year_range) +
  theme_classic() +
  labs(x = "Year", y = "B2 phenotype distance\nto B1-I / B1-II centroid", size = "n B2 isolates")

print(p_dist_bottom)
p_b2_dist_trend_combined <- p_nshared_top / p_dist_bottom +
  plot_layout(heights = c(1, 2.2), guides = "collect") +
  plot_annotation(
    title = "Monterey: B2 phenotypic distance to B1-I / B1-II centroids, by year",
    subtitle = paste0("Solid = full panel; dashed = fixed core panel (", length(core_cultivars_v2),
                      " cultivars). Years with n < ", MIN_N_B2_YEAR, " B2 isolates excluded.")
  )

print(p_b2_dist_trend_combined)
ggsave(file.path(OUTPUT_DIR, "B2_distance_to_B1_group_centroids_by_year_with_coverage_QC.pdf"),
       p_b2_dist_trend_combined, width = 9, height = 6.5)

################################################################################
# 10. B2 phenotype novelty relative to its own prior history (annual bins)
################################################################################
# - bin_width = 1 (annual), replacing the wider TimeBin used previously.
# - Top panel: n cultivars shared with the nearest-prior comparison, per year
#   (coverage diagnostic, same rationale as Section 9b).
# - Bottom panel: novelty boxplot + jitter + LOESS trend, full-panel.
#   X-axis kept CONTINUOUS (not factor) so every year in the observed range
#   appears in its correct position even if that year has no valid novelty
#   value -- an empty year is shown as an empty position, not coerced to 0,
#   since "no data" and "zero novelty" are not the same thing.
# - A second trend line (dashed) shows novelty computed on the fixed
#   20-cultivar core panel (core_cultivars_v2, Section 10 diagnostics),
#   confirming in-figure that the pattern holds under fixed dimensionality.

b2_novelty_annual <- compute_b2_novelty(meta_mon_filt, X_mon_filt, bin_width = 1, min_overlap = min_overlap_floor)
write_csv(b2_novelty_annual, file.path(OUTPUT_DIR, "B2_nearest_prior_phenotype_novelty_by_isolate.csv"))

b2_novelty_core_v2 <- compute_b2_novelty(meta_mon_filt, X_mon_core_v2, bin_width = 1,
                                         min_overlap = CORE_MIN_OVERLAP_V2)

b2_novelty_summary <- b2_novelty_annual %>%
  group_by(TimeBin) %>%
  summarise(
    n_B2 = n(), n_with_novelty = sum(is.finite(novelty)),
    median_novelty = ifelse(n_with_novelty > 0, median(novelty, na.rm = TRUE), NA_real_),
    q25_novelty    = ifelse(n_with_novelty > 0, quantile(novelty, 0.25, na.rm = TRUE), NA_real_),
    q75_novelty    = ifelse(n_with_novelty > 0, quantile(novelty, 0.75, na.rm = TRUE), NA_real_),
    median_n_shared = median(shared_with_nearest, na.rm = TRUE),
    .groups = "drop"
  )
print(b2_novelty_summary, n = Inf)
write_csv(b2_novelty_summary, file.path(OUTPUT_DIR, "B2_nearest_prior_phenotype_novelty_by_year.csv"))

core_trend <- b2_novelty_core_v2 %>%
  filter(is.finite(novelty)) %>%
  group_by(TimeBin) %>%
  summarise(median_novelty_core = median(novelty), .groups = "drop")

# Full observed year range, so the axis reserves space for every year
# regardless of data presence.
year_range_full <- range(meta_mon_filt$Year.listed[meta_mon_filt$mating.type == "B2"], na.rm = TRUE)

novelty_plot_data <- b2_novelty_annual %>% filter(is.finite(novelty))

p_nshared_top <- ggplot(b2_novelty_summary %>% filter(is.finite(median_n_shared)),
                        aes(TimeBin, median_n_shared)) +
  geom_hline(yintercept = MIN_PAIRWISE_SHARED_CULTIVARS, linetype = "dashed", color = "grey40") +
  geom_line() +
  geom_point(aes(size = n_B2)) +
  scale_x_continuous(limits = year_range_full) +
  theme_classic() +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(y = "n cultivars shared\n(nearest prior isolate)", size = "n B2 isolates")

MIN_N_NOVELTY_YEAR <- 5

# Years meeting the threshold, based on n_with_novelty (the actual count
# behind each year's box/jitter, from b2_novelty_summary)
years_keep <- b2_novelty_summary %>%
  filter(n_with_novelty >= MIN_N_NOVELTY_YEAR) %>%
  pull(TimeBin)

message(
  "Novelty plot: retaining ", length(years_keep), " of ", nrow(b2_novelty_summary),
  " years with n_with_novelty >= ", MIN_N_NOVELTY_YEAR
)

novelty_plot_data_filt <- novelty_plot_data %>% filter(TimeBin %in% years_keep)
core_trend_filt        <- core_trend        %>% filter(TimeBin %in% years_keep)
b2_n_labels_filt        <- b2_novelty_summary %>% filter(TimeBin %in% years_keep)

p_novelty_bottom <- ggplot(novelty_plot_data_filt, aes(x = TimeBin, y = novelty)) +
  geom_boxplot(aes(group = TimeBin), outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.9) +
  geom_smooth(aes(x = TimeBin, y = novelty), method = "loess", se = TRUE,
              color = "firebrick", fill = "firebrick", alpha = 0.12, linewidth = 0.8, inherit.aes = FALSE) +
  geom_line(data = core_trend_filt, aes(x = TimeBin, y = median_novelty_core),
            color = "steelblue", linetype = "dashed", linewidth = 0.7, inherit.aes = FALSE) +
  geom_point(data = core_trend_filt, aes(x = TimeBin, y = median_novelty_core),
             color = "steelblue", size = 1.6, inherit.aes = FALSE) +
  scale_x_continuous(limits = year_range_full, breaks = scales::pretty_breaks(n = 10)) +
  #  geom_text(data = b2_n_labels_filt,
  #            aes(x = TimeBin, y = -0.02, label = n_with_novelty),
  #            inherit.aes = FALSE, size = 2.5, angle = 90, hjust = 1, vjust = 0.5, color = "grey30") +
  coord_cartesian(ylim = c(0, 0.4), clip = "off") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        plot.margin = margin(t = 5, r = 5, b = 25, l = 5)) +
  labs(x = "Year", y = "Distance to nearest prior B2 phenotype")

print(p_novelty_bottom)

p_nshared_top <- p_nshared_top + coord_cartesian(ylim = c(0, 40))

p_novelty_combined <- p_nshared_top / p_novelty_bottom +
  plot_layout(heights = c(1, 2.3)) +
  plot_annotation(
    title = paste0(TARGET_COUNTY, ": emergence of novel B2 virulence profiles"),
    subtitle = "Red: LOESS trend, full cultivar panel. Blue dashed: median novelty on fixed 20-cultivar core panel."
  )

print(p_novelty_combined)
ggsave(file.path(OUTPUT_DIR, "B2_nearest_prior_phenotype_novelty_annual_with_coverage.pdf"),
       p_novelty_combined, width = 10, height = 7)

b2_n_check <- b2_novelty_summary %>%
  dplyr::select(TimeBin, n_B2, n_with_novelty) %>%
  mutate(label_n = paste0(n_with_novelty, "/", n_B2))
print(b2_n_check, n = Inf)



################################################################################
# 10 (revised). B2 novelty — ribbon/line/point style, matching Section 9b
################################################################################

novelty_by_year <- b2_novelty_annual %>%
  filter(is.finite(novelty)) %>%
  group_by(TimeBin) %>%
  summarise(n = n(), median_novelty = median(novelty),
            q25 = quantile(novelty, 0.25), q75 = quantile(novelty, 0.75),
            .groups = "drop") %>%
  filter(n >= MIN_N_B2_YEAR) %>%
  arrange(TimeBin)

core_trend_filt <- core_trend %>%
  rename(TimeBin_core = TimeBin) %>%
  inner_join(b2_novelty_summary %>% dplyr::select(TimeBin, n_with_novelty), by = c("TimeBin_core" = "TimeBin")) %>%
  filter(n_with_novelty >= MIN_N_B2_YEAR) %>%
  transmute(TimeBin = TimeBin_core, median_novelty_core)

nshared_novelty_by_year <- b2_novelty_summary %>%
  filter(is.finite(median_n_shared), n_with_novelty >= MIN_N_B2_YEAR) %>%
  dplyr::select(TimeBin, n = n_with_novelty, median_n_shared)

year_range_full <- range(c(novelty_by_year$TimeBin, nshared_novelty_by_year$TimeBin))

novelty_color <- "#D6604D"

p_nshared_top <- ggplot(nshared_novelty_by_year, aes(TimeBin, median_n_shared)) +
  geom_hline(yintercept = MIN_PAIRWISE_SHARED_CULTIVARS, linetype = "dashed", color = "grey40") +
  geom_line(color = novelty_color, linewidth = 0.7) +
  geom_point(aes(size = n), color = novelty_color) +
  ylim(0, 40) + 
  scale_x_continuous(limits = year_range_full) +
  theme_classic() +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(y = "n cultivars shared\n(nearest prior isolate)", size = "n B2 isolates")

p_novelty_bottom <- ggplot(novelty_by_year, aes(TimeBin, median_novelty)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, fill = novelty_color) +
  geom_line(color = novelty_color, linewidth = 0.7) +
  geom_point(aes(size = n), color = novelty_color) +
  geom_line(data = core_trend_filt, aes(x = TimeBin, y = median_novelty_core),
            color = "steelblue", linetype = "dashed", linewidth = 0.6, inherit.aes = FALSE) +
  geom_point(data = core_trend_filt, aes(x = TimeBin, y = median_novelty_core),
             color = "steelblue", size = 1.4, inherit.aes = FALSE) +
  scale_x_continuous(limits = year_range_full, breaks = scales::pretty_breaks(n = 10)) +
  coord_cartesian(ylim = c(0, 0.4)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = "Year", y = "Distance to nearest\nprior B2 phenotype", size = "n B2 isolates")

p_novelty_combined <- p_nshared_top / p_novelty_bottom +
  plot_layout(heights = c(1, 2.2), guides = "collect") +
  plot_annotation(
    title = paste0(TARGET_COUNTY, ": emergence of novel B2 virulence profiles"),
    subtitle = paste0("Red: full cultivar panel. Blue dashed: fixed ", length(core_cultivars_v2),
                      "-cultivar core panel. Years with n < ", MIN_N_B2_YEAR, " excluded.")
  )

print(p_novelty_combined)
ggsave(file.path(OUTPUT_DIR, "B2_novelty_by_year_ribbon_with_coverage.pdf"),
       p_novelty_combined, width = 9, height = 6.5)

################################################################################
# 11. Bray-Curtis year-over-year turnover: all isolates vs. B2-only
################################################################################

X_bin <- matrix(NA_real_, nrow = nrow(pheno_raw), ncol = ncol(pheno_raw), dimnames = dimnames(pheno_raw))
X_bin[pheno_raw %in% VIRULENT_STATES]  <- 1
X_bin[pheno_raw %in% AVIRULENT_STATES] <- 0
stopifnot(identical(rownames(X_bin), meta_all$isolate_id))

monterey_ids_all <- meta_all$isolate_id[
  normalize_county(meta_all$County) == normalize_county(TARGET_COUNTY) & is.finite(meta_all$Year.listed)
]
meta_monterey_all  <- meta_all[meta_all$isolate_id %in% monterey_ids_all, ]
X_bin_monterey_all <- X_bin[meta_monterey_all$isolate_id, , drop = FALSE]

message("Monterey, all isolates (mating type not required): ", nrow(meta_monterey_all))
message("  of which mating type is known: ", sum(meta_monterey_all$mating.type != "Unknown"))

monterey_ids_b2 <- meta_all$isolate_id[
  normalize_county(meta_all$County) == normalize_county(TARGET_COUNTY) &
    is.finite(meta_all$Year.listed) & meta_all$mating.type == "B2"
]
meta_monterey_b2  <- meta_all[meta_all$isolate_id %in% monterey_ids_b2, ]
X_bin_monterey_b2 <- X_bin[meta_monterey_b2$isolate_id, , drop = FALSE]

message("Monterey, B2 only: ", nrow(meta_monterey_b2))

compute_bray_turnover <- function(meta_sub, X_bin_sub, label) {
  year_counts <- meta_sub %>% count(Year.listed, name = "n_isolates") %>% filter(is.finite(Year.listed))
  valid_years <- year_counts %>% filter(n_isolates >= MIN_ISOLATES_PER_YEAR) %>% arrange(Year.listed) %>% pull(Year.listed)
  
  turnover_rows <- list(); row_i <- 0L
  
  if (length(valid_years) >= 2L) {
    for (i in seq_len(length(valid_years) - 1L)) {
      y1 <- valid_years[i]; y2 <- valid_years[i + 1L]
      if (y2 - y1 != 1) next
      
      idx1 <- which(meta_sub$Year.listed == y1)
      idx2 <- which(meta_sub$Year.listed == y2)
      
      n1 <- colSums(!is.na(X_bin_sub[idx1, , drop = FALSE]))
      n2 <- colSums(!is.na(X_bin_sub[idx2, , drop = FALSE]))
      
      freq1 <- colMeans(X_bin_sub[idx1, , drop = FALSE], na.rm = TRUE)
      freq2 <- colMeans(X_bin_sub[idx2, , drop = FALSE], na.rm = TRUE)
      
      freq1[n1 < MIN_ISOLATES_PER_CULTIVAR_YEAR] <- NA_real_
      freq2[n2 < MIN_ISOLATES_PER_CULTIVAR_YEAR] <- NA_real_
      
      shared_cultivars <- which(is.finite(freq1) & is.finite(freq2))
      if (length(shared_cultivars) < MIN_SHARED_CULTIVARS_TURNOVER) next
      
      a <- freq1[shared_cultivars]; b <- freq2[shared_cultivars]
      denom <- sum(a + b)
      bray <- if (denom == 0) 0 else sum(abs(a - b)) / denom
      
      row_i <- row_i + 1L
      turnover_rows[[row_i]] <- data.frame(
        group = label, year_from = y1, year_to = y2,
        n_isolates_from = length(idx1), n_isolates_to = length(idx2),
        n_shared_cultivars = length(shared_cultivars),
        turnover_bray_curtis = bray, mean_absolute_frequency_change = mean(abs(a - b))
      )
    }
  }
  bind_rows(turnover_rows)
}

turnover_all <- compute_bray_turnover(meta_monterey_all, X_bin_monterey_all, "All isolates")
turnover_b2  <- compute_bray_turnover(meta_monterey_b2,  X_bin_monterey_b2,  "B2 only")
turnover_monterey <- bind_rows(turnover_all, turnover_b2)

write_csv(turnover_monterey, file.path(OUTPUT_DIR, "Monterey_bray_curtis_turnover_all_vs_B2.csv"))

p_turnover <- ggplot(turnover_monterey, aes(year_to, turnover_bray_curtis, color = group, group = group)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  labs(x = "Year", y = "Bray-Curtis turnover (year-over-year)", color = NULL,
       title = "Monterey County: virulence turnover, all isolates vs. B2 only") +
  theme_bw()
print(p_turnover)
ggsave(file.path(OUTPUT_DIR, "Monterey_turnover_all_vs_B2.pdf"), p_turnover, width = 8, height = 4.5)

################################################################################
# 12. Virulence-frequency comparison of B1-I, B1-II, time-matched B2
################################################################################

pheno_cmp <- pheno_mon[rownames(X_mon_filt), , drop = FALSE]
X_bin_cmp <- matrix(NA_real_, nrow = nrow(pheno_cmp), ncol = ncol(pheno_cmp), dimnames = dimnames(pheno_cmp))
X_bin_cmp[pheno_cmp %in% VIRULENT_STATES]  <- 1
X_bin_cmp[pheno_cmp %in% AVIRULENT_STATES] <- 0

cmp_ids <- rownames(X_bin_cmp)
meta_cmp <- tibble(ID = cmp_ids) %>% left_join(meta_mon_filt, by = c("ID" = "isolate_id"))
stopifnot(nrow(meta_cmp) == length(cmp_ids), !anyNA(meta_cmp$ID))

meta_cmp <- meta_cmp %>%
  mutate(
    comparison_group = case_when(
      ID %in% B1_I_ids  ~ "B1-I",
      ID %in% B1_II_ids ~ "B1-II",
      mating.type == "B2" & Year.listed >= 2014 & Year.listed <= 2019 ~ "B2_2014_2019",
      mating.type == "B2" & Year.listed >= 2023 & Year.listed <= 2025 ~ "B2_2023_2025",
      TRUE ~ NA_character_
    )
  )

print(table(meta_cmp$comparison_group, useNA = "always"))

compare_groups_freq <- function(X_bin, meta, group_col, group1, group2, min_n1 = 5, min_n2 = 5) {
  ids1 <- meta$ID[which(meta[[group_col]] == group1)]
  ids2 <- meta$ID[which(meta[[group_col]] == group2)]
  ids1 <- intersect(ids1, rownames(X_bin))
  ids2 <- intersect(ids2, rownames(X_bin))
  
  message(group1, ": n = ", length(ids1), "  |  ", group2, ": n = ", length(ids2))
  
  cultivars <- colnames(X_bin)
  out <- vector("list", length(cultivars))
  
  for (k in seq_along(cultivars)) {
    cv <- cultivars[k]
    x1 <- X_bin[ids1, cv]; x2 <- X_bin[ids2, cv]
    x1 <- x1[!is.na(x1)]; x2 <- x2[!is.na(x2)]
    n1 <- length(x1); n2 <- length(x2)
    if (n1 < min_n1 || n2 < min_n2) next
    
    v1 <- sum(x1 == 1); a1 <- n1 - v1
    v2 <- sum(x2 == 1); a2 <- n2 - v2
    
    tab <- matrix(c(v1, a1, v2, a2), nrow = 2, dimnames = list(c("virulent", "avirulent"), c(group1, group2)))
    ft <- fisher.test(tab)
    
    out[[k]] <- data.frame(
      Cultivar = cv, group1 = group1, n1 = n1, freq1 = v1 / n1,
      group2 = group2, n2 = n2, freq2 = v2 / n2,
      delta_group2_minus_group1 = (v2 / n2) - (v1 / n1), p_value = ft$p.value
    )
  }
  
  result <- bind_rows(out)
  if (nrow(result) == 0L) {
    warning("No cultivars met min_n1/min_n2 for ", group1, " vs ", group2, ".")
    return(tibble(Cultivar = character(), group1 = character(), n1 = integer(), freq1 = double(),
                  group2 = character(), n2 = integer(), freq2 = double(),
                  delta_group2_minus_group1 = double(), p_value = double(), p_adj = double()))
  }
  result %>% mutate(p_adj = p.adjust(p_value, method = "BH")) %>% arrange(p_adj)
}

b1_1_b1_2_assoc <- compare_groups_freq(X_bin_cmp, meta_cmp, "comparison_group", "B1-I", "B1-II", min_n1 = 5, min_n2 = 5)
b1_1_b2_assoc   <- compare_groups_freq(X_bin_cmp, meta_cmp, "comparison_group", "B2_2014_2019", "B1-I", min_n1 = 10, min_n2 = 5)
b1_2_b2_assoc   <- compare_groups_freq(X_bin_cmp, meta_cmp, "comparison_group", "B2_2023_2025", "B1-II", min_n1 = 10, min_n2 = 5)

write_csv(b1_1_b1_2_assoc, file.path(OUTPUT_DIR, "B1-I_vs_B1-II_virulence_freq.csv"))
write_csv(b1_1_b2_assoc,   file.path(OUTPUT_DIR, "B2_2014_2019_vs_B1-I_virulence_freq.csv"))
write_csv(b1_2_b2_assoc,   file.path(OUTPUT_DIR, "B2_2023_2025_vs_B1-II_virulence_freq.csv"))

key_cultivars_all <- unique(c(
  b1_1_b1_2_assoc %>% filter(p_adj < P_ADJ_THRESHOLD, abs(delta_group2_minus_group1) >= FREQ_DELTA_THRESHOLD) %>% pull(Cultivar),
  b1_1_b2_assoc    %>% filter(p_adj < P_ADJ_THRESHOLD, abs(delta_group2_minus_group1) >= FREQ_DELTA_THRESHOLD) %>% pull(Cultivar),
  b1_2_b2_assoc    %>% filter(p_adj < P_ADJ_THRESHOLD, abs(delta_group2_minus_group1) >= FREQ_DELTA_THRESHOLD) %>% pull(Cultivar)
))

print(key_cultivars_all)

freq_summary <- as.data.frame(X_bin_cmp[, key_cultivars_all, drop = FALSE]) %>%
  mutate(ID = rownames(X_bin_cmp)) %>%
  left_join(meta_cmp %>% dplyr::select(ID, comparison_group), by = "ID") %>%
  filter(!is.na(comparison_group)) %>%
  pivot_longer(cols = all_of(key_cultivars_all), names_to = "Cultivar", values_to = "score") %>%
  filter(!is.na(score)) %>%
  group_by(comparison_group, Cultivar) %>%
  summarise(n = n(), n_virulent = sum(score == 1), freq = n_virulent / n, .groups = "drop") %>%
  rowwise() %>%
  mutate(ci = list(binom.test(n_virulent, n)$conf.int)) %>%
  mutate(ci_low = ci[1], ci_high = ci[2]) %>%
  ungroup() %>%
  dplyr::select(-ci) %>%
  mutate(comparison_group = factor(comparison_group, levels = c("B2_2014_2019", "B1-I", "B2_2023_2025", "B1-II")))

write_csv(freq_summary, file.path(OUTPUT_DIR, "key_cultivar_virulence_frequency_summary.csv"))

################################################################################
# 13. Heatmap: key-cultivar virulence frequency (fixed 0-1 scale, no row scaling)
################################################################################

heat_mat <- freq_summary %>%
  select(comparison_group, Cultivar, freq) %>%
  pivot_wider(names_from = comparison_group, values_from = freq) %>%
  as.data.frame()
rownames(heat_mat) <- heat_mat$Cultivar
heat_mat$Cultivar <- NULL
heat_mat <- as.matrix(heat_mat)

col_order <- c("B2_2014_2019", "B1-I", "B2_2023_2025", "B1-II")
heat_mat <- heat_mat[, intersect(col_order, colnames(heat_mat)), drop = FALSE]

n_mat <- freq_summary %>%
  select(comparison_group, Cultivar, n) %>%
  pivot_wider(names_from = comparison_group, values_from = n) %>%
  as.data.frame()
rownames(n_mat) <- n_mat$Cultivar
n_mat$Cultivar <- NULL
n_mat <- as.matrix(n_mat)[rownames(heat_mat), colnames(heat_mat), drop = FALSE]

label_mat <- matrix(
  ifelse(is.na(heat_mat), "", paste0(sprintf("%.2f", heat_mat), "\n(", n_mat, ")")),
  nrow = nrow(heat_mat), dimnames = dimnames(heat_mat)
)

pheatmap(
  heat_mat, cluster_rows = TRUE, cluster_cols = FALSE, scale = "none",
  breaks = seq(0, 1, length.out = 101),
  color = colorRampPalette(c("white", "#D73027"))(100),
  na_col = "grey85", display_numbers = label_mat, number_color = "black", fontsize_number = 6,
  main = "Virulence frequency: B1-I, B1-II, and time-matched B2 populations",
  filename = file.path(OUTPUT_DIR, "B1_B2_key_cultivar_virulence_frequency_heatmap.pdf"),
  width = 6, height = max(4, 0.28 * nrow(heat_mat))
)

pheatmap(
  heat_mat, cluster_rows = TRUE, cluster_cols = FALSE, scale = "none",
  breaks = seq(0, 1, length.out = 101),
  color = colorRampPalette(c("white", "#D73027"))(100),
  na_col = "grey85", display_numbers = label_mat, number_color = "black", fontsize_number = 6,
  main = "Virulence frequency: B1-I, B1-II, and time-matched B2 populations"
)

################################################################################
# 14. Cultivar virulence frequency over time — B1-I, B1-II, B2 CA, B2 AZ
################################################################################

TARGET_CULTIVARS <- c(
  "RYZ910457", "RYZ2164", "R4T57D",
  "Ninja", "UCDM2", "Sabine",
  "Colorado", "LSE57.15", "LSE.18",
  "Salvius"
)

missing_cultivars <- setdiff(TARGET_CULTIVARS, names(dat))
if (length(missing_cultivars) > 0) {
  stop(
    "TARGET_CULTIVARS not found in `dat`: ", paste(missing_cultivars, collapse = ", "),
    ". Run: grep('RYZ|Ninja|UCDM|Sabine|Colorado|LSE', names(dat), value = TRUE, ignore.case = TRUE)"
  )
}

meta_freq <- meta_all %>% select(isolate_id, State, Year.listed, mating.type) %>% rename(Year = Year.listed)

pheno_freq <- as.matrix(dat[, TARGET_CULTIVARS, drop = FALSE])
rownames(pheno_freq) <- dat$Unique.ID

X_bin_freq <- matrix(NA_real_, nrow = nrow(pheno_freq), ncol = ncol(pheno_freq), dimnames = dimnames(pheno_freq))
X_bin_freq[pheno_freq %in% VIRULENT_STATES]  <- 1
X_bin_freq[pheno_freq %in% AVIRULENT_STATES] <- 0

meta_freq <- meta_freq %>%
  mutate(
    group = case_when(
      isolate_id %in% B1_I_ids  ~ "B1-I",
      isolate_id %in% B1_II_ids ~ "B1-II",
      mating.type == "B2" & State == "CA" ~ "B2_California",
      mating.type == "B2" & State == "AZ" ~ "B2_Arizona",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(group), is.finite(Year))

freq_long_isolate <- as.data.frame(X_bin_freq[meta_freq$isolate_id, , drop = FALSE]) %>%
  mutate(isolate_id = meta_freq$isolate_id) %>%
  left_join(meta_freq %>% dplyr::select(isolate_id, Year, group), by = "isolate_id") %>%
  pivot_longer(cols = all_of(TARGET_CULTIVARS), names_to = "Cultivar", values_to = "score") %>%
  filter(!is.na(score))

freq_by_year <- freq_long_isolate %>%
  group_by(Cultivar, group, Year) %>%
  summarise(n = n(), n_virulent = sum(score == 1), .groups = "drop") %>%
  filter(n >= MIN_N_PER_GROUP_YEAR) %>%
  rowwise() %>%
  mutate(
    freq = n_virulent / n,
    ci_low  = binom.test(n_virulent, n)$conf.int[1],
    ci_high = binom.test(n_virulent, n)$conf.int[2]
  ) %>%
  ungroup()

write_csv(freq_by_year, file.path(OUTPUT_DIR, "cultivar_virulence_frequency_by_year_group.csv"))

group_colors <- c("B1-I" = "#E4572E", "B1-II" = "#2E4CE4", "B2_California" = "#2CA25F", "B2_Arizona" = "#B35806")

freq_lines  <- freq_by_year %>% filter(group %in% c("B2_California", "B2_Arizona"))
freq_points <- freq_by_year %>% filter(group %in% c("B1-I", "B1-II"))

p_freq_time <- ggplot() +
  geom_ribbon(data = freq_lines, aes(x = Year, ymin = ci_low, ymax = ci_high, fill = group), alpha = 0.15, color = NA) +
  geom_smooth(data = freq_lines, aes(x = Year, y = freq, color = group, weight = n),
              method = "loess", span = 0.75, se = FALSE, linewidth = 0.8) +
  geom_point(data = freq_points, aes(x = Year, y = freq, color = group, size = n), alpha = 0.85) +
  xlim(1980, 2025) + 
  scale_color_manual(values = group_colors, name = NULL) +
  scale_fill_manual(values = group_colors, guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  facet_wrap(~ Cultivar, ncol = 3, scales = "free_x") +
  theme_classic() +
  labs(x = NULL, y = "Virulence frequency", size = "n isolates")

print(p_freq_time)
ggsave(file.path(OUTPUT_DIR, "cultivar_virulence_frequency_over_time.pdf"), p_freq_time, width = 10, height = 8)

message("\nMonterey analysis complete. Outputs in: ", normalizePath(OUTPUT_DIR))
