################################################################################
# analyze_genotype_phenotype_network.R
#
# Build a genotype-based network of sequenced Bremia lactucae isolates,
# overlay phenotypically similar isolates, and formally test whether
# phenotype-similar pairs are enriched for genetic similarity.
#
# CHANGES FROM THE PREVIOUS VERSION OF THIS SCRIPT
# --------------------------------------------------------------------------
#   - Metadata is now read from a SINGLE consolidated file containing
#     sequencing ID, isolate name, karyon state, and (optionally) region,
#     replacing the separate sequenced_isolates.txt + karyon.list.txt files.
#   - Column auto-detection (find_column) was dropped since the metadata
#     format is now fixed; column names are set explicitly in Section 1.
#   - The genotype/phenotype-label permutation test (previously a separate
#     script) is now integrated here, using the same isolate/edge-building
#     functions as the plot, so the figure and the reported statistics are
#     guaranteed to be generated from identical parameters.
#   - Permutation is region-stratified by default (small regions are merged
#     into "Other" to avoid underpowered strata), with a fallback to an
#     unstratified permutation if no region column is supplied.
#   - Plot edges are split into three mutually exclusive classes -
#     genotype-only, phenotype-only, and shared (both) - so that shared
#     edges render as a single solid line in a distinct color rather than
#     two overlapping strokes. This is meant to make the PDF easy to
#     select/restyle by edge class in Illustrator.
#   - All objects needed for the companion Shiny app (shiny_app.R) are
#     saved to network_data_for_shiny.rds at the end of this script.
#
# ID systems
# --------------------------------------------------------------------------
#   IBS matrix                 sequencing ID
#   genotype_metadata.txt      sequencing ID <-> isolate name <-> karyon
#                               <-> region (region optional)
#   phenotype_metadata.zip     isolate name
#
# Internally, all network/statistical analyses use sequencing IDs.
################################################################################


################################################################################
# 0. Libraries
################################################################################

library(dplyr)
library(igraph)
library(ggplot2)


################################################################################
# 1. Input paths and tunable parameters
################################################################################

# ------------------------------------------------------------------------------
# Input files
# ------------------------------------------------------------------------------

IBS_ID_FILE <- "../nuclear/nuclear.ibs.mdist.id"
IBS_FILE    <- "../nuclear/nuclear.ibs.mdist"

PHENOTYPE_ZIP  <- "../data/phenotype_metadata.zip"
PHENOTYPE_FILE <- "phenotype_metadata.txt"

# Consolidated metadata: one row per sequenced isolate.
# Required columns: sequencing ID, isolate name, karyon state.
# Optional columns: continent/region and country (used only for
# permutation stratification and country-level exclusions).
METADATA_FILE <- "../data/genotype_metadata.txt"

OUTPUT_DIR <- "genotype_phenotype_network"


# ------------------------------------------------------------------------------
# Metadata column names
#
# Expected metadata columns: Identifier, Isolate, Consensus, Country, Continent
#
# Set REGION_COL <- NULL if your metadata file has no continent/region
# column; the permutation test will then fall back to an unstratified null.
# Set COUNTRY_COL <- NULL to disable country-level exclusions below.
# ------------------------------------------------------------------------------

SEQUENCING_ID_COL <- "Identifier"
ISOLATE_NAME_COL  <- "Isolate"
KARYON_COL        <- "Consensus"
COUNTRY_COL       <- "Country"
REGION_COL        <- "Continent"

# phenotype_metadata.txt
PHENOTYPE_ID_COL <- "Unique.ID"
PHENO_COLS       <- 8:94


# ------------------------------------------------------------------------------
# Country-level exclusions for STATISTICS ONLY
#
# The Continent column groups Mexico/Canada under "North America" together
# with the western-US production population, but they represent distinct
# introductions (see Fig. 5B/discussion) rather than the core USA
# population being tested for genotype-phenotype coherence. Isolates from
# these countries are excluded from the observed statistics and the
# permutation test (and, consequently, from the "North America"
# permutation stratum), but they are NOT removed from the plotted network
# - they still appear as nodes/edges in the figure.
#
# Set to character(0) to disable this exclusion.
# ------------------------------------------------------------------------------

EXCLUDE_COUNTRIES_FROM_STATS <- c("Mexico", "Canada", "Chile", "Australia", "Japan", "New Zealand", "Israel")


# ------------------------------------------------------------------------------
# Phenotype scoring
# ------------------------------------------------------------------------------

score_map <- c(
  "-"   = 0,
  "(-)" = 1,
  "%"   = 2,
  "(+)" = 3,
  "+"   = 4
)

MIN_PAIRWISE_SHARED_CULTIVARS <- 13L


# ------------------------------------------------------------------------------
# Genotype / phenotype network parameters
#
# NOTE: these ceilings and neighbor counts define BOTH the plotted network
# and the statistics below. Changing them changes both together, by design.
# The values below match what was validated in the permutation test
# (1 - IBS ceiling percentile-matched to the Gower ceiling; k = 3).
# ------------------------------------------------------------------------------

GENOTYPE_DISTANCE_CEILING <- 0.044
N_GENOTYPE_NEIGHBORS      <- 3L

PHENOTYPE_DISTANCE_CEILING <- 0.10
N_PHENOTYPE_NEIGHBORS      <- 3L


# ------------------------------------------------------------------------------
# Permutation test parameters
# ------------------------------------------------------------------------------

RUN_PERMUTATION_TEST <- TRUE

N_PERMUTATIONS   <- 9999L
PERMUTATION_SEED <- 1L

# Permute phenotype identities within region strata rather than globally,
# to avoid conflating genotype-phenotype coherence with continental
# population structure. Requires REGION_COL to be set.
STRATIFY_PERMUTATION_BY_REGION <- TRUE

# Strata smaller than this are merged into a single "Other" stratum so
# that small regions (e.g. n < 5) don't produce an underpowered null.
MIN_STRATUM_SIZE <- 5L


# ------------------------------------------------------------------------------
# Network layout
# ------------------------------------------------------------------------------

LAYOUT_USES_PHENOTYPE_EDGES <- TRUE
LAYOUT_SEED <- 1L


# ------------------------------------------------------------------------------
# Plot parameters
# ------------------------------------------------------------------------------

NODE_SIZE <- 4

GENOTYPE_EDGE_WIDTH  <- 0.7
PHENOTYPE_EDGE_WIDTH <- 0.8
SHARED_EDGE_WIDTH    <- 1.0

GENOTYPE_EDGE_ALPHA  <- 0.40
PHENOTYPE_EDGE_ALPHA <- 0.70
SHARED_EDGE_ALPHA    <- 0.90

KARYON_COLORS <- c(
  "Homokaryon"             = "#377EB8",
  "Heterokaryon/Ambiguous" = "#E41A1C",
  "Unknown"                = "grey70"
)

GENOTYPE_EDGE_COLOR  <- "grey50"
PHENOTYPE_EDGE_COLOR <- "#E69F00"

# Distinct color for pairs that are BOTH genotype and phenotype neighbors.
# Chosen to be visually distinct from the node and other edge colors so it
# is easy to select/restyle as its own object class in Illustrator.
SHARED_EDGE_COLOR <- "#009E73"


################################################################################
# 2. Output directory
################################################################################

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)


################################################################################
# 3. Helper functions
################################################################################

# ------------------------------------------------------------------------------
# Fixed-scale ordinal Gower distance. Scores range 0-4, so pairwise
# differences are scaled by 4.
# ------------------------------------------------------------------------------

pair_gower <- function(x, y) {
  
  ok <- !is.na(x) & !is.na(y)
  n_shared <- sum(ok)
  
  if (n_shared == 0L) {
    return(c(distance = NA_real_, n_shared = 0))
  }
  
  c(
    distance = mean(abs(x[ok] - y[ok]) / 4),
    n_shared = n_shared
  )
}


# ------------------------------------------------------------------------------
# Canonicalize unordered isolate pairs so A-B and B-A collapse together.
# Mutates isolate1/isolate2 in place to (min, max) order.
# ------------------------------------------------------------------------------

canonicalize_pairs <- function(dat, id1 = "isolate1", id2 = "isolate2") {
  
  a <- as.character(dat[[id1]])
  b <- as.character(dat[[id2]])
  
  dat[[id1]] <- pmin(a, b)
  dat[[id2]] <- pmax(a, b)
  
  dat
}


# ------------------------------------------------------------------------------
# Normalize karyotic state labels. Heterokaryon and Ambiguous are
# deliberately combined, matching the categories used in the manuscript.
# ------------------------------------------------------------------------------

normalize_karyon_state <- function(x) {
  
  x_lower <- tolower(trimws(as.character(x)))
  
  case_when(
    grepl("hetero", x_lower) ~ "Heterokaryon/Ambiguous",
    grepl("ambig",  x_lower) ~ "Heterokaryon/Ambiguous",
    grepl("homo",   x_lower) ~ "Homokaryon",
    TRUE                     ~ "Unknown"
  )
}


# ------------------------------------------------------------------------------
# Convert an unordered pair table into directed kNN candidates, then
# collapse back into unique undirected edges, flagging reciprocal
# (mutual-nearest-neighbor) edges.
# ------------------------------------------------------------------------------

build_knn_edges <- function(
    pairs_df,
    distance_col,
    ceiling,
    k,
    valid_ids,
    min_shared_col = NULL,
    min_shared = NULL
) {
  
  cand <- pairs_df %>%
    filter(
      isolate1 %in% valid_ids,
      isolate2 %in% valid_ids,
      .data[[distance_col]] <= ceiling
    )
  
  if (!is.null(min_shared_col)) {
    cand <- cand %>% filter(.data[[min_shared_col]] >= min_shared)
  }
  
  if (nrow(cand) == 0L) {
    return(data.frame(
      isolate1 = character(0), isolate2 = character(0),
      distance = numeric(0), reciprocal = logical(0)
    ))
  }
  
  directed <- bind_rows(
    cand %>% transmute(from = isolate1, to = isolate2, distance = .data[[distance_col]]),
    cand %>% transmute(from = isolate2, to = isolate1, distance = .data[[distance_col]])
  ) %>%
    group_by(from) %>%
    arrange(distance, to, .by_group = TRUE) %>%
    slice_head(n = k) %>%
    ungroup()
  
  directed %>%
    mutate(isolate1 = pmin(from, to), isolate2 = pmax(from, to)) %>%
    group_by(isolate1, isolate2) %>%
    summarise(
      distance   = min(distance),
      reciprocal = n_distinct(paste(from, to)) > 1L,
      .groups = "drop"
    )
}


# ------------------------------------------------------------------------------
# Attach plotting coordinates to an edge table.
# ------------------------------------------------------------------------------

prepare_edge_coordinates <- function(edges, node_layout) {
  
  edges %>%
    left_join(
      node_layout %>% select(sequencing_id, x, y),
      by = c("isolate1" = "sequencing_id")
    ) %>%
    left_join(
      node_layout %>% select(sequencing_id, x, y) %>% rename(xend = x, yend = y),
      by = c("isolate2" = "sequencing_id")
    )
}


# ------------------------------------------------------------------------------
# Coherence statistics for a set of phenotype edges, given a genotype
# shortest-path-distance matrix and an IBS lookup table.
#
# geno_dist_matrix: output of igraph::distances() on the genotype kNN graph
#                    (Inf for isolates in different components).
# ibs_lookup: named numeric vector keyed by "isolate1|isolate2" (already
#             canonicalized to isolate1 < isolate2).
# ------------------------------------------------------------------------------

calc_coherence <- function(edges, geno_dist_matrix, ibs_lookup) {
  
  if (nrow(edges) == 0L) {
    return(data.frame(
      n_edges = 0L, fraction_direct = NA_real_, fraction_within2 = NA_real_,
      fraction_same_component = NA_real_, mean_ibs = NA_real_
    ))
  }
  
  gd <- mapply(
    function(a, b) geno_dist_matrix[a, b],
    edges$isolate1, edges$isolate2
  )
  
  ibs_keys <- paste(edges$isolate1, edges$isolate2, sep = "|")
  ibs_vals <- unname(ibs_lookup[ibs_keys])
  
  data.frame(
    n_edges = nrow(edges),
    fraction_direct         = mean(gd == 1, na.rm = TRUE),
    fraction_within2        = mean(gd <= 2, na.rm = TRUE),
    fraction_same_component = mean(is.finite(gd)),
    mean_ibs                = mean(ibs_vals, na.rm = TRUE)
  )
}


# ------------------------------------------------------------------------------
# Empirical permutation summary: p-value, fold-effect, and z-score for an
# observed statistic against a vector of null (permuted) values.
# ------------------------------------------------------------------------------

summarize_null <- function(observed, null_vec, direction = c("greater", "less")) {
  
  direction <- match.arg(direction)
  null_vec <- null_vec[is.finite(null_vec)]
  
  if (length(null_vec) == 0L || !is.finite(observed)) {
    return(data.frame(
      observed = observed, null_mean = NA_real_, null_sd = NA_real_,
      effect = NA_real_, z_score = NA_real_, empirical_p = NA_real_
    ))
  }
  
  null_mean <- mean(null_vec)
  null_sd   <- sd(null_vec)
  
  if (direction == "greater") {
    p   <- (sum(null_vec >= observed) + 1) / (length(null_vec) + 1)
    eff <- observed / null_mean
  } else {
    p   <- (sum(null_vec <= observed) + 1) / (length(null_vec) + 1)
    eff <- null_mean / observed
  }
  
  data.frame(
    observed = observed, null_mean = null_mean, null_sd = null_sd,
    effect = eff, z_score = (observed - null_mean) / null_sd, empirical_p = p
  )
}


# ------------------------------------------------------------------------------
# Merge strata smaller than min_size into a single "Other" stratum.
# NA/blank values are treated as their own "Unknown" stratum before merging.
# ------------------------------------------------------------------------------

collapse_small_strata <- function(region_vec, min_size = 5L) {
  
  region_vec <- as.character(region_vec)
  region_vec[is.na(region_vec) | region_vec == ""] <- "Unknown"
  
  counts <- table(region_vec)
  small  <- names(counts)[counts < min_size]
  
  region_vec[region_vec %in% small] <- "Other"
  
  region_vec
}


# ------------------------------------------------------------------------------
# Permute isolate-ID labels, optionally within strata (a named character
# vector of stratum labels keyed by isolate ID).
# ------------------------------------------------------------------------------

permute_isolate_labels <- function(ids, strata = NULL) {
  
  if (is.null(strata)) {
    return(setNames(sample(ids), ids))
  }
  
  id_map <- setNames(character(length(ids)), ids)
  
  for (s in unique(strata)) {
    members <- ids[strata == s]
    id_map[members] <- sample(members)
  }
  
  id_map
}


################################################################################
# 4. Read genome-wide 1 - IBS matrix
################################################################################

sample_ids <- as.character(
  read.table(IBS_ID_FILE, header = FALSE, stringsAsFactors = FALSE)[, 2]
)

ibs_matrix <- as.matrix(
  read.table(IBS_FILE, header = FALSE, check.names = FALSE)
)

rownames(ibs_matrix) <- sample_ids
colnames(ibs_matrix) <- sample_ids
diag(ibs_matrix) <- 0

stopifnot(
  nrow(ibs_matrix) == length(sample_ids),
  ncol(ibs_matrix) == length(sample_ids),
  max(abs(ibs_matrix - t(ibs_matrix))) < 1e-10
)

pair_index <- which(upper.tri(ibs_matrix), arr.ind = TRUE)

ibs_pairs <- data.frame(
  isolate1 = rownames(ibs_matrix)[pair_index[, 1]],
  isolate2 = colnames(ibs_matrix)[pair_index[, 2]],
  ibs_distance = ibs_matrix[pair_index],
  stringsAsFactors = FALSE
) %>%
  filter(is.finite(ibs_distance)) %>%
  canonicalize_pairs()

cat(
  "\n========================================\n",
  "Genome-wide 1 - IBS\n",
  "========================================\n",
  "Individuals: ", length(sample_ids), "\n",
  sep = ""
)


################################################################################
# 5. Read consolidated isolate metadata
################################################################################

meta <- read.delim(
  METADATA_FILE, header = TRUE, check.names = FALSE,
  stringsAsFactors = FALSE, quote = "", comment.char = ""
)
names(meta) <- make.names(names(meta), unique = TRUE)

required_cols <- c(SEQUENCING_ID_COL, ISOLATE_NAME_COL, KARYON_COL)
missing_cols <- setdiff(required_cols, names(meta))

if (length(missing_cols) > 0L) {
  stop(
    "Required column(s) not found in ", METADATA_FILE, ": ",
    paste(missing_cols, collapse = ", "),
    "\nAvailable columns: ", paste(names(meta), collapse = ", ")
  )
}

if (!is.null(REGION_COL) && !REGION_COL %in% names(meta)) {
  warning(
    "REGION_COL '", REGION_COL, "' not found in ", METADATA_FILE,
    "; proceeding without region information."
  )
  REGION_COL <- NULL
}

if (!is.null(COUNTRY_COL) && !COUNTRY_COL %in% names(meta)) {
  warning(
    "COUNTRY_COL '", COUNTRY_COL, "' not found in ", METADATA_FILE,
    "; EXCLUDE_COUNTRIES_FROM_STATS will not be applied."
  )
  COUNTRY_COL <- NULL
}

if (is.null(COUNTRY_COL) && length(EXCLUDE_COUNTRIES_FROM_STATS) > 0L) {
  warning("COUNTRY_COL is NULL; ignoring EXCLUDE_COUNTRIES_FROM_STATS.")
  EXCLUDE_COUNTRIES_FROM_STATS <- character(0)
}

meta <- meta %>%
  transmute(
    sequencing_id = trimws(as.character(.data[[SEQUENCING_ID_COL]])),
    isolate_name  = trimws(as.character(.data[[ISOLATE_NAME_COL]])),
    karyon_state  = normalize_karyon_state(.data[[KARYON_COL]]),
    region        = if (!is.null(REGION_COL))  trimws(as.character(.data[[REGION_COL]]))  else NA_character_,
    country       = if (!is.null(COUNTRY_COL)) trimws(as.character(.data[[COUNTRY_COL]])) else NA_character_
  ) %>%
  filter(sequencing_id != "", isolate_name != "")

if (anyDuplicated(meta$sequencing_id)) {
  stop(
    "Duplicate sequencing IDs in ", METADATA_FILE, ": ",
    paste(unique(meta$sequencing_id[duplicated(meta$sequencing_id)]), collapse = ", ")
  )
}


################################################################################
# 6. Restrict to isolates present in both the IBS matrix and metadata
################################################################################

missing_meta <- setdiff(sample_ids, meta$sequencing_id)

if (length(missing_meta) > 0L) {
  cat("\nIBS samples missing from metadata (excluded):\n")
  print(missing_meta)
}

network_map <- meta %>% filter(sequencing_id %in% sample_ids)

cat(
  "\n========================================\n",
  "Metadata matching\n",
  "========================================\n",
  "IBS samples:            ", length(sample_ids), "\n",
  "With metadata:           ", nrow(network_map), "\n",
  "Karyon state breakdown:\n",
  sep = ""
)
print(table(network_map$karyon_state, useNA = "ifany"))

if (!is.null(REGION_COL)) {
  cat("\nContinent breakdown (all plotted isolates):\n")
  print(table(network_map$region, useNA = "ifany"))
}


################################################################################
# 6b. Define the isolate set used for STATISTICS (may exclude some
# countries, e.g. Mexico/Canada, from the "North America" population;
# see EXCLUDE_COUNTRIES_FROM_STATS in Section 1). The full network_map /
# all isolates are still used for the plotted figure.
################################################################################

if (length(EXCLUDE_COUNTRIES_FROM_STATS) > 0L) {
  stats_excluded <- network_map %>% filter(country %in% EXCLUDE_COUNTRIES_FROM_STATS)
  stats_ids <- network_map %>%
    filter(!(country %in% EXCLUDE_COUNTRIES_FROM_STATS)) %>%
    pull(sequencing_id)
} else {
  stats_excluded <- network_map[0, ]
  stats_ids <- network_map$sequencing_id
}

cat(
  "\n========================================\n",
  "Statistics population\n",
  "========================================\n",
  "Isolates excluded from statistics (", paste(EXCLUDE_COUNTRIES_FROM_STATS, collapse = ", "), "): ",
  nrow(stats_excluded), "\n",
  "Isolates retained for statistics:                        ", length(stats_ids), "\n",
  sep = ""
)

if (nrow(stats_excluded) > 0L) {
  print(stats_excluded %>% select(sequencing_id, isolate_name, country, region))
}

if (!is.null(REGION_COL)) {
  cat("\nContinent breakdown (statistics population only):\n")
  print(table(network_map$region[network_map$sequencing_id %in% stats_ids], useNA = "ifany"))
}


################################################################################
# 7. Read phenotype metadata and compute pairwise Gower distances
################################################################################

zip_members <- utils::unzip(PHENOTYPE_ZIP, list = TRUE)$Name
phenotype_member <- zip_members[basename(zip_members) == PHENOTYPE_FILE]

if (length(phenotype_member) != 1L) {
  stop(
    "Expected exactly one ", PHENOTYPE_FILE, " in ", PHENOTYPE_ZIP,
    "; found ", length(phenotype_member), "."
  )
}

phenotype_connection <- unz(PHENOTYPE_ZIP, phenotype_member, open = "rt")
dat <- read.delim(
  phenotype_connection, header = TRUE, check.names = FALSE,
  stringsAsFactors = FALSE, quote = "", comment.char = ""
)
close(phenotype_connection)
names(dat) <- make.names(names(dat), unique = TRUE)

stopifnot(
  PHENOTYPE_ID_COL %in% names(dat),
  max(PHENO_COLS) <= ncol(dat)
)

dat[[PHENOTYPE_ID_COL]] <- trimws(as.character(dat[[PHENOTYPE_ID_COL]]))

if (anyDuplicated(dat[[PHENOTYPE_ID_COL]])) {
  stop("Duplicate biological isolate names found in phenotype metadata.")
}

network_map <- network_map %>%
  mutate(has_phenotype = isolate_name %in% dat[[PHENOTYPE_ID_COL]])

phenotype_map <- network_map %>% filter(has_phenotype)

dat_seq <- dat[match(phenotype_map$isolate_name, dat[[PHENOTYPE_ID_COL]]), , drop = FALSE]

pheno_raw <- as.matrix(dat_seq[, PHENO_COLS, drop = FALSE])
rownames(pheno_raw) <- phenotype_map$sequencing_id
pheno_raw[!pheno_raw %in% names(score_map)] <- NA_character_

X_seq <- matrix(
  NA_real_, nrow = nrow(pheno_raw), ncol = ncol(pheno_raw),
  dimnames = dimnames(pheno_raw)
)
for (state in names(score_map)) {
  X_seq[pheno_raw == state] <- score_map[state]
}

n_iso <- nrow(X_seq)
stopifnot(n_iso >= 2L)

gower_list <- vector("list", choose(n_iso, 2))
counter <- 1L
for (i in seq_len(n_iso - 1L)) {
  for (j in (i + 1L):n_iso) {
    res <- pair_gower(X_seq[i, ], X_seq[j, ])
    gower_list[[counter]] <- data.frame(
      isolate1 = rownames(X_seq)[i],
      isolate2 = rownames(X_seq)[j],
      gower_distance = unname(res["distance"]),
      n_shared_cultivars = as.integer(res["n_shared"]),
      stringsAsFactors = FALSE
    )
    counter <- counter + 1L
  }
}

gower_pairs <- bind_rows(gower_list) %>% canonicalize_pairs()

cat(
  "\n========================================\n",
  "Phenotype matrix\n",
  "========================================\n",
  "Sequenced isolates with phenotype: ", nrow(X_seq), "\n",
  sep = ""
)


################################################################################
# 8. Build genotype and phenotype kNN edge sets
################################################################################

all_ids <- network_map$sequencing_id

genotype_edges <- build_knn_edges(
  ibs_pairs, "ibs_distance", GENOTYPE_DISTANCE_CEILING, N_GENOTYPE_NEIGHBORS,
  valid_ids = all_ids
)

phenotype_edges <- build_knn_edges(
  gower_pairs, "gower_distance", PHENOTYPE_DISTANCE_CEILING, N_PHENOTYPE_NEIGHBORS,
  valid_ids = all_ids,
  min_shared_col = "n_shared_cultivars", min_shared = MIN_PAIRWISE_SHARED_CULTIVARS
)

cat(
  "\n========================================\n",
  "Networks\n",
  "========================================\n",
  "Genotype ceiling:          ", GENOTYPE_DISTANCE_CEILING, "  (k = ", N_GENOTYPE_NEIGHBORS, ")\n",
  "Genotype edges:            ", nrow(genotype_edges), "\n",
  "Phenotype ceiling:         ", PHENOTYPE_DISTANCE_CEILING, "  (k = ", N_PHENOTYPE_NEIGHBORS, ")\n",
  "Phenotype edges:           ", nrow(phenotype_edges), "\n",
  sep = ""
)


################################################################################
# 9. Split edges into genotype-only / phenotype-only / shared classes
################################################################################

shared_edges <- inner_join(
  genotype_edges  %>% select(isolate1, isolate2, genotype_distance = distance),
  phenotype_edges %>% select(isolate1, isolate2, phenotype_distance = distance, reciprocal),
  by = c("isolate1", "isolate2")
)

genotype_only_edges  <- anti_join(genotype_edges,  shared_edges, by = c("isolate1", "isolate2"))
phenotype_only_edges <- anti_join(phenotype_edges, shared_edges, by = c("isolate1", "isolate2"))

cat(
  "Genotype-only edges:       ", nrow(genotype_only_edges), "\n",
  "Phenotype-only edges:      ", nrow(phenotype_only_edges), "\n",
  "Shared (both) edges:       ", nrow(shared_edges), "\n",
  sep = ""
)


################################################################################
# 10. Build the STATISTICS-population genotype network and IBS lookup
#
# This is deliberately rebuilt from scratch on stats_ids rather than reused
# from the plotted (all_ids) genotype_edges, because kNN neighbor selection
# depends on which isolates are eligible - simply dropping excluded
# isolates from the full-population edge list post hoc would leave some
# isolates without their "true" nearest neighbor within the stats
# population, and would not reselect neighbors for isolates whose original
# nearest neighbor was an excluded (e.g. Mexico/Canada) isolate.
################################################################################

genotype_edges_stats <- build_knn_edges(
  ibs_pairs, "ibs_distance", GENOTYPE_DISTANCE_CEILING, N_GENOTYPE_NEIGHBORS,
  valid_ids = stats_ids
)

genotype_graph_stats <- graph_from_data_frame(
  genotype_edges_stats %>% transmute(from = isolate1, to = isolate2),
  directed = FALSE,
  vertices = data.frame(name = stats_ids, stringsAsFactors = FALSE)
)

geno_dist_matrix_stats <- distances(genotype_graph_stats)

ibs_lookup <- setNames(
  ibs_pairs$ibs_distance,
  paste(ibs_pairs$isolate1, ibs_pairs$isolate2, sep = "|")
)

gower_pairs_stats <- gower_pairs %>%
  filter(isolate1 %in% stats_ids, isolate2 %in% stats_ids)

cat(
  "\n========================================\n",
  "Statistics-population genotype network\n",
  "========================================\n",
  "Isolates:              ", length(stats_ids), "\n",
  "Genotype edges:        ", nrow(genotype_edges_stats), "\n",
  sep = ""
)


################################################################################
# 11. Observed coherence statistics (statistics population only)
################################################################################

phenotype_edges_stats <- build_knn_edges(
  gower_pairs_stats, "gower_distance", PHENOTYPE_DISTANCE_CEILING, N_PHENOTYPE_NEIGHBORS,
  valid_ids = stats_ids,
  min_shared_col = "n_shared_cultivars", min_shared = MIN_PAIRWISE_SHARED_CULTIVARS
)
phenotype_edges_stats_recip <- phenotype_edges_stats %>% filter(reciprocal)

obs_all    <- calc_coherence(phenotype_edges_stats,       geno_dist_matrix_stats, ibs_lookup)
obs_recip  <- calc_coherence(phenotype_edges_stats_recip, geno_dist_matrix_stats, ibs_lookup)

cat(
  "\n========================================\n",
  "Observed genotype-phenotype coherence (statistics population)\n",
  "========================================\n"
)
cat("All edges:\n");        print(obs_all)
cat("Reciprocal edges:\n"); print(obs_recip)


################################################################################
# 12. Permutation test (statistics population only)
################################################################################

stats_summary <- NULL

if (RUN_PERMUTATION_TEST) {
  
  strata_vec <- NULL
  
  if (STRATIFY_PERMUTATION_BY_REGION && !is.null(REGION_COL)) {
    region_stats <- network_map$region[match(stats_ids, network_map$sequencing_id)]
    strata_vec <- collapse_small_strata(region_stats, min_size = MIN_STRATUM_SIZE)
    names(strata_vec) <- stats_ids
    
    cat("\nPermutation strata (statistics population, after merging small groups):\n")
    print(table(strata_vec))
  } else {
    cat("\nRunning UNSTRATIFIED permutation (no region stratification).\n")
  }
  
  set.seed(PERMUTATION_SEED)
  
  null_all_list   <- vector("list", N_PERMUTATIONS)
  null_recip_list <- vector("list", N_PERMUTATIONS)
  
  for (p in seq_len(N_PERMUTATIONS)) {
    
    id_map <- if (is.null(strata_vec)) {
      permute_isolate_labels(stats_ids)
    } else {
      permute_isolate_labels(stats_ids, strata = strata_vec[stats_ids])
    }
    
    perm_gower <- gower_pairs_stats
    perm_gower$isolate1 <- unname(id_map[perm_gower$isolate1])
    perm_gower$isolate2 <- unname(id_map[perm_gower$isolate2])
    perm_gower <- canonicalize_pairs(perm_gower)
    
    perm_pheno_edges <- build_knn_edges(
      perm_gower, "gower_distance", PHENOTYPE_DISTANCE_CEILING, N_PHENOTYPE_NEIGHBORS,
      valid_ids = stats_ids,
      min_shared_col = "n_shared_cultivars", min_shared = MIN_PAIRWISE_SHARED_CULTIVARS
    )
    perm_pheno_recip <- perm_pheno_edges %>% filter(reciprocal)
    
    null_all_list[[p]]   <- calc_coherence(perm_pheno_edges,  geno_dist_matrix_stats, ibs_lookup)
    null_recip_list[[p]] <- calc_coherence(perm_pheno_recip,  geno_dist_matrix_stats, ibs_lookup)
    
    if (p %% 500 == 0L) cat("Permutation ", p, " / ", N_PERMUTATIONS, "\n", sep = "")
  }
  
  null_all_df   <- bind_rows(null_all_list)
  null_recip_df <- bind_rows(null_recip_list)
  
  stat_defs <- list(
    fraction_direct         = "greater",
    fraction_within2        = "greater",
    fraction_same_component = "greater",
    mean_ibs                = "less"
  )
  
  summary_rows <- list()
  counter <- 1L
  
  for (edge_class in c("All", "Reciprocal")) {
    
    obs_row  <- if (edge_class == "All") obs_all else obs_recip
    null_df  <- if (edge_class == "All") null_all_df else null_recip_df
    
    for (stat_name in names(stat_defs)) {
      
      res <- summarize_null(
        observed = obs_row[[stat_name]],
        null_vec = null_df[[stat_name]],
        direction = stat_defs[[stat_name]]
      )
      
      summary_rows[[counter]] <- cbind(
        edge_class = edge_class,
        statistic  = stat_name,
        n_edges    = obs_row$n_edges,
        n_stats_isolates = length(stats_ids),
        n_excluded_from_stats = nrow(stats_excluded),
        excluded_countries = paste(EXCLUDE_COUNTRIES_FROM_STATS, collapse = ";"),
        stratified = !is.null(strata_vec),
        n_permutations = N_PERMUTATIONS,
        res
      )
      
      counter <- counter + 1L
    }
  }
  
  stats_summary <- bind_rows(summary_rows)
  
  cat(
    "\n========================================\n",
    "Permutation test results\n",
    "========================================\n"
  )
  print(stats_summary)
  
  write.table(
    stats_summary,
    file.path(OUTPUT_DIR, "genotype_phenotype_coherence_stats.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  saveRDS(
    list(null_all = null_all_df, null_recip = null_recip_df),
    file.path(OUTPUT_DIR, "permutation_null_distributions.rds")
  )
}


################################################################################
# 13. Node metadata and network layout
################################################################################

nodes <- network_map %>%
  transmute(
    sequencing_id, isolate_name, karyon_state, region, country, has_phenotype,
    included_in_stats = sequencing_id %in% stats_ids
  ) %>%
  mutate(
    karyon_state = factor(
      karyon_state,
      levels = c("Homokaryon", "Heterokaryon/Ambiguous", "Unknown")
    )
  )

set.seed(LAYOUT_SEED)

if (LAYOUT_USES_PHENOTYPE_EDGES) {
  layout_edges <- bind_rows(
    genotype_edges  %>% transmute(from = isolate1, to = isolate2),
    phenotype_edges %>% transmute(from = isolate1, to = isolate2)
  ) %>% distinct()
} else {
  layout_edges <- genotype_edges %>% transmute(from = isolate1, to = isolate2)
}

layout_graph <- graph_from_data_frame(
  layout_edges, directed = FALSE,
  vertices = data.frame(name = nodes$sequencing_id, stringsAsFactors = FALSE)
)

set.seed(LAYOUT_SEED)
layout_matrix <- layout_with_fr(layout_graph)

layout_df <- data.frame(
  sequencing_id = V(layout_graph)$name,
  x = layout_matrix[, 1],
  y = layout_matrix[, 2],
  stringsAsFactors = FALSE
)

nodes <- nodes %>% left_join(layout_df, by = "sequencing_id")


################################################################################
# 14. Plot: genotype scaffold only
################################################################################

genotype_plot_edges <- prepare_edge_coordinates(genotype_edges, nodes)

p_genotype <- ggplot() +
  geom_segment(
    data = genotype_plot_edges,
    aes(x = x, y = y, xend = xend, yend = yend),
    color = GENOTYPE_EDGE_COLOR, linewidth = GENOTYPE_EDGE_WIDTH, alpha = GENOTYPE_EDGE_ALPHA
  ) +
  geom_point(
    data = nodes, aes(x = x, y = y, color = karyon_state), size = NODE_SIZE
  ) +
  scale_color_manual(values = KARYON_COLORS, drop = FALSE) +
  coord_equal() + theme_void() +
  labs(
    color = "Karyotic state",
    title = "Genome-wide genotype network",
    subtitle = paste0(
      "Up to ", N_GENOTYPE_NEIGHBORS, " nearest neighbors; 1 - IBS \u2264 ", GENOTYPE_DISTANCE_CEILING
    )
  )

ggsave(file.path(OUTPUT_DIR, "genotype_network.pdf"), p_genotype, width = 9, height = 8)


################################################################################
# 15. Plot: genotype + phenotype network, three edge classes
################################################################################

genotype_only_plot  <- prepare_edge_coordinates(genotype_only_edges, nodes)  %>% mutate(edge_type = "Genotype only")
phenotype_only_plot <- prepare_edge_coordinates(phenotype_only_edges, nodes) %>% mutate(edge_type = "Phenotype only")
shared_plot          <- prepare_edge_coordinates(shared_edges, nodes)         %>% mutate(edge_type = "Genotype + Phenotype")

EDGE_TYPE_COLORS <- c(
  "Genotype only"        = GENOTYPE_EDGE_COLOR,
  "Phenotype only"       = PHENOTYPE_EDGE_COLOR,
  "Genotype + Phenotype" = SHARED_EDGE_COLOR
)

p_combined <- ggplot() +
  geom_segment(
    data = genotype_only_plot,
    aes(x = x, y = y, xend = xend, yend = yend, color = edge_type),
    linewidth = GENOTYPE_EDGE_WIDTH, alpha = GENOTYPE_EDGE_ALPHA
  ) +
  geom_curve(
    data = phenotype_only_plot,
    aes(x = x, y = y, xend = xend, yend = yend, color = edge_type),
    linewidth = PHENOTYPE_EDGE_WIDTH, alpha = PHENOTYPE_EDGE_ALPHA,
    linetype = "dashed", curvature = 0.08
  ) +
  geom_segment(
    data = shared_plot,
    aes(x = x, y = y, xend = xend, yend = yend, color = edge_type),
    linewidth = SHARED_EDGE_WIDTH, alpha = SHARED_EDGE_ALPHA
  ) +
  geom_point(
    data = nodes, aes(x = x, y = y, fill = karyon_state),
    shape = 21, color = "white", stroke = 0.3, size = NODE_SIZE
  ) +
  scale_color_manual(values = EDGE_TYPE_COLORS, name = "Edge type") +
  scale_fill_manual(values = KARYON_COLORS, name = "Karyotic state", drop = FALSE) +
  coord_equal() + theme_void() +
  labs(
    title = "Genotype-phenotype network",
    subtitle = paste0(
      "Genotype: 1 - IBS \u2264 ", GENOTYPE_DISTANCE_CEILING,
      "; phenotype: Gower \u2264 ", PHENOTYPE_DISTANCE_CEILING,
      "; \u2265 ", MIN_PAIRWISE_SHARED_CULTIVARS, " shared cultivars"
    )
  )

ggsave(file.path(OUTPUT_DIR, "genotype_phenotype_network.pdf"), p_combined, width = 9, height = 8)


################################################################################
# 16. Export tables
################################################################################

write.table(nodes, file.path(OUTPUT_DIR, "network_nodes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(genotype_only_edges, file.path(OUTPUT_DIR, "genotype_only_edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(phenotype_only_edges, file.path(OUTPUT_DIR, "phenotype_only_edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(shared_edges, file.path(OUTPUT_DIR, "shared_edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gower_pairs, file.path(OUTPUT_DIR, "pairwise_gower_distances.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


################################################################################
# 17. Save data for the companion Shiny app (shiny_app.R)
################################################################################

saveRDS(
  list(
    nodes = nodes,
    genotype_only_edges = genotype_only_edges,
    phenotype_only_edges = phenotype_only_edges,
    shared_edges = shared_edges,
    karyon_colors = KARYON_COLORS,
    edge_type_colors = EDGE_TYPE_COLORS,
    stats_summary = stats_summary,
    params = list(
      genotype_ceiling = GENOTYPE_DISTANCE_CEILING,
      n_genotype_neighbors = N_GENOTYPE_NEIGHBORS,
      phenotype_ceiling = PHENOTYPE_DISTANCE_CEILING,
      n_phenotype_neighbors = N_PHENOTYPE_NEIGHBORS,
      min_shared_cultivars = MIN_PAIRWISE_SHARED_CULTIVARS
    )
  ),
  file.path(OUTPUT_DIR, "network_data_for_shiny.rds")
)


################################################################################
# 18. Summary
################################################################################

cat(
  "\n========================================\n",
  "Genotype-phenotype network complete\n",
  "========================================\n",
  "Nodes:                      ", nrow(nodes), "\n",
  "Nodes with phenotype:       ", sum(nodes$has_phenotype), "\n",
  "Homokaryons:                ", sum(nodes$karyon_state == "Homokaryon"), "\n",
  "Heterokaryon/Ambiguous:     ", sum(nodes$karyon_state == "Heterokaryon/Ambiguous"), "\n",
  "Unknown karyon:             ", sum(nodes$karyon_state == "Unknown"), "\n",
  "Genotype-only edges:        ", nrow(genotype_only_edges), "\n",
  "Phenotype-only edges:       ", nrow(phenotype_only_edges), "\n",
  "Shared edges:                ", nrow(shared_edges), "\n",
  "Genotype ceiling:           ", GENOTYPE_DISTANCE_CEILING, "\n",
  "Phenotype ceiling:          ", PHENOTYPE_DISTANCE_CEILING, "\n",
  "Permutation test run:       ", RUN_PERMUTATION_TEST, "\n",
  "========================================\n",
  sep = "")
  
  
  
  
  ################################################################################
  # 19. Diagnostic: type-isolate genomic distance vs. regional background
  #
  # A kNN-thresholded network (Sections 8-9) only shows each isolate's top-N
  # nearest neighbors, so it can hide real but non-top-N genomic relatedness.
  # This diagnostic instead uses UNTHRESHOLDED, continuous pairwise genomic
  # distances: for a named set of "type isolates" within one region, it asks
  # where their phenotype-close pairs fall within the FULL pairwise
  # genomic-distance distribution for that region.
  ################################################################################
  
  # ------------------------------------------------------------------------------
  # Parameters
  # ------------------------------------------------------------------------------
  
  # Named isolates to evaluate (must match `isolate_name` in metadata exactly).
  TYPE_ISOLATE_NAMES <- c(
    "BL1EU", "BL2EU", "BL3EU", "BL4EU","BL5EU", "BL6EU","BL10EU.1",
    "BL14EU", "BL15EU", "BL16EU", "BL17EU", "BL19EU", "BL20EU", 
    "BL21EU", "BL22EU", "BL23EU","BL24EU", "BL26EU","BL27EU","BL28EU", "BL28EUa","BL29EU", "BL30EU",
    "BL31EU", "BL33EU", "BL34EU", "BL35EU", "BL37EU")
  
  # Region used to build the pairwise BACKGROUND distribution - should match
  # the region the type isolates above are drawn from.
  BACKGROUND_REGION <- "Europe"
  
  # ------------------------------------------------------------------------------
  # Build background: all pairwise 1 - IBS distances within BACKGROUND_REGION
  # ------------------------------------------------------------------------------
  
  background_ids <- network_map %>%
    filter(region == BACKGROUND_REGION) %>%
    pull(sequencing_id)
  
  background_pairs <- ibs_pairs %>%
    filter(isolate1 %in% background_ids, isolate2 %in% background_ids) %>%
    arrange(ibs_distance) %>%
    mutate(
      rank = row_number(),
      isolate1_name = network_map$isolate_name[match(isolate1, network_map$sequencing_id)],
      isolate2_name = network_map$isolate_name[match(isolate2, network_map$sequencing_id)]
    )
  
  cat(
    "\n========================================\n",
    "Type-isolate background diagnostic\n",
    "========================================\n",
    "Background region:          ", BACKGROUND_REGION, "\n",
    "Isolates in background:     ", length(background_ids), "\n",
    "Background pairs:           ", nrow(background_pairs), "\n",
    sep = ""
  )
  
  # ------------------------------------------------------------------------------
  # Identify phenotype-close pairs among the named type isolates, using the
  # SAME phenotype ceiling / min-shared-cultivar rule as the main network
  # (PHENOTYPE_DISTANCE_CEILING, MIN_PAIRWISE_SHARED_CULTIVARS), but WITHOUT
  # the kNN restriction - every pair at or below the ceiling counts, not just
  # each isolate's top-N nearest neighbors.
  # ------------------------------------------------------------------------------
  
  type_ids <- network_map %>%
    filter(isolate_name %in% TYPE_ISOLATE_NAMES) %>%
    pull(sequencing_id)
  
  missing_type_isolates <- setdiff(
    TYPE_ISOLATE_NAMES,
    network_map$isolate_name[network_map$sequencing_id %in% type_ids]
  )
  if (length(missing_type_isolates) > 0L) {
    warning("Type isolates not found in metadata: ", paste(missing_type_isolates, collapse = ", "))
  }
  
  type_pheno_close <- gower_pairs %>%
    filter(
      isolate1 %in% type_ids, isolate2 %in% type_ids,
      is.finite(gower_distance),
      n_shared_cultivars >= MIN_PAIRWISE_SHARED_CULTIVARS,
      gower_distance <= PHENOTYPE_DISTANCE_CEILING
    )
  
  cat(
    "Named type isolates resolved: ", length(type_ids), " of ", length(TYPE_ISOLATE_NAMES), "\n",
    "Phenotype-close type-isolate pairs (Gower <= ", PHENOTYPE_DISTANCE_CEILING, "): ",
    nrow(type_pheno_close), "\n",
    sep = ""
  )
  
  # ------------------------------------------------------------------------------
  # Flag which background pairs are the phenotype-close type-isolate pairs
  # ------------------------------------------------------------------------------
  
  background_pairs <- background_pairs %>%
    left_join(
      type_pheno_close %>%
        mutate(is_type_pheno_close = TRUE) %>%
        select(isolate1, isolate2, is_type_pheno_close),
      by = c("isolate1", "isolate2")
    ) %>%
    mutate(is_type_pheno_close = ifelse(is.na(is_type_pheno_close), FALSE, is_type_pheno_close))
  
  highlighted <- background_pairs %>% filter(is_type_pheno_close)
  
  cat(
    "Matched within ", BACKGROUND_REGION, " background distribution: ",
    nrow(highlighted), " of ", nrow(type_pheno_close), "\n",
    sep = ""
  )
  
  if (nrow(highlighted) < nrow(type_pheno_close)) {
    cat(
      "Note: some phenotype-close type-isolate pairs were not found in the ",
      BACKGROUND_REGION, " genotype background (isolate missing from IBS matrix ",
      "or not classified as ", BACKGROUND_REGION, ").\n", sep = ""
    )
  }
  
  # ------------------------------------------------------------------------------
  # Statistical comparison: phenotype-close type-isolate pairs vs. all other
  # background pairs (one-sided Wilcoxon rank-sum: highlighted < rest)
  # ------------------------------------------------------------------------------
  
  wilcox_result <- wilcox.test(
    highlighted$ibs_distance,
    background_pairs$ibs_distance[!background_pairs$is_type_pheno_close],
    alternative = "less"
  )
  
  cat(
    "\nWilcoxon rank-sum (highlighted < rest of background): W = ",
    wilcox_result$statistic, ", P = ", format.pval(wilcox_result$p.value, digits = 3), "\n",
    sep = ""
  )
  
  # ------------------------------------------------------------------------------
  # Plot: all background pairs (sorted, ranked) with phenotype-close
  # type-isolate pairs highlighted and individually labeled (left to right =
  # increasing genomic distance), plus reference lines for the LDG/near-clonal
  # threshold and the background median.
  #
  # Requires ggrepel for non-overlapping labels:
  #   install.packages("ggrepel")
  # ------------------------------------------------------------------------------
  
  library(ggrepel)
  
  background_median <- median(background_pairs$ibs_distance)
  
  highlighted <- highlighted %>%
    mutate(pair_label = paste0(isolate1_name, "\u2013", isolate2_name))
  
  p_type_isolate_rank <- ggplot() +
    geom_point(
      data = background_pairs %>% filter(!is_type_pheno_close),
      aes(x = rank, y = ibs_distance),
      color = "grey70", size = 0.6, alpha = 0.6
    ) +
    geom_point(
      data = highlighted,
      aes(x = rank, y = ibs_distance),
      shape = 21, color = "black", fill = "#D62728", size = 2.2, stroke = 0.4
    ) +
    geom_text_repel(
      data = highlighted,
      aes(x = rank, y = ibs_distance, label = pair_label),
      size = 2.6, color = "black", segment.size = 0.3, segment.color = "grey40",
      max.overlaps = Inf, min.segment.length = 0, force = 3, box.padding = 0.4
    ) +
    geom_hline(
      yintercept = GENOTYPE_DISTANCE_CEILING,
      color = "#1F77B4", linetype = "dashed", linewidth = 0.6
    ) +
    geom_hline(
      yintercept = background_median,
      color = "#2CA02C", linetype = "dotted", linewidth = 0.6
    ) +
    annotate(
      "text", x = Inf, y = GENOTYPE_DISTANCE_CEILING, hjust = 1.05, vjust = -0.5,
      label = paste0("LDG threshold (", GENOTYPE_DISTANCE_CEILING, ")"),
      color = "#1F77B4", size = 3
    ) +
    annotate(
      "text", x = Inf, y = background_median, hjust = 1.05, vjust = -0.5,
      label = paste0(BACKGROUND_REGION, " median (", round(background_median, 3), ")"),
      color = "#2CA02C", size = 3
    ) +
    labs(
      x = paste0("Rank (", BACKGROUND_REGION, " isolate pairs, sorted by increasing genomic distance)"),
      y = "Genome-wide 1 - IBS",
      title = paste0(
        "Where phenotype-close type-isolate pairs fall within the\n",
        "full ", BACKGROUND_REGION, " pairwise genomic-distance distribution"
      ),
      subtitle = paste0(
        "Red: phenotype-close type-isolate pairs (Gower \u2264 ", PHENOTYPE_DISTANCE_CEILING,
        ", n = ", nrow(highlighted), "); Wilcoxon P = ", format.pval(wilcox_result$p.value, digits = 3)
      )
    ) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank())
  
  ggsave(
    file.path(OUTPUT_DIR, "type_isolate_background_rank_plot.pdf"),
    p_type_isolate_rank, width = 11, height = 7, device = cairo_pdf
  )
  
  write.table(
    background_pairs,
    file.path(OUTPUT_DIR, "type_isolate_background_rank_data.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  # Compact left-to-right reference table for just the highlighted pairs,
  # sorted the same way they appear on the plot (increasing genomic distance).
  highlighted_summary <- highlighted %>%
    arrange(rank) %>%
    select(rank, pair_label, isolate1_name, isolate2_name, ibs_distance)
  
  write.table(
    highlighted_summary,
    file.path(OUTPUT_DIR, "type_isolate_background_highlighted_pairs.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  cat(
    "\nSaved: ", file.path(OUTPUT_DIR, "type_isolate_background_rank_plot.pdf"), "\n",
    "Saved: ", file.path(OUTPUT_DIR, "type_isolate_background_rank_data.tsv"), "\n",
    "Saved: ", file.path(OUTPUT_DIR, "type_isolate_background_highlighted_pairs.tsv"), "\n",
    sep = ""
  )
  
  cat("\nHighlighted pairs, left to right (increasing genomic distance):\n")
  print(highlighted_summary %>% select(rank, pair_label, ibs_distance))
  