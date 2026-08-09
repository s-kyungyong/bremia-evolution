#!/usr/bin/env Rscript

################################################################################
# contrast_EU_USA.R
#
# Orchestrator: sources the pure-function modules, calls each analysis
# step through run_step() for caching/timing/error-handling, and is the
# ONLY place that touches the filesystem (input file, cache .rds files,
# final output CSVs/plots). Modules themselves never read or write files.
#
# To force a specific stage to recompute even if a cache exists, flip its
# entry in FORCE below and rerun -- every stage after it will then also
# recompute automatically, since it will see fresh (differently-seeded, in
# some cases) upstream input. Stages before it are untouched and load from
# cache as usual.
#
# Requires: cluster, vegan (for the PERMDISP/PERMANOVA steps; the data
# loading step has no package dependencies beyond base R).
################################################################################

suppressPackageStartupMessages({
  library(cluster)
  library(vegan)
})

source("modules/utils_helpers.R")
source("modules/io_load_phenotype_matrix.R")
source("modules/overlap_qc.R")
source("modules/permdisp_permanova.R")
source("modules/richness.R")
source("modules/binning_utils.R")
source("modules/turnover.R")

required_functions <- c(
  "filter_by_overlap_threshold",
  "prune_zero_overlap_isolates",
  "compute_gower_distance",
  "run_permdisp"
)
missing_functions <- required_functions[
  !vapply(required_functions, exists, logical(1), mode = "function")
]
if (length(missing_functions) > 0) {
  stop(
    "Required pipeline function(s) were not loaded: ",
    paste(missing_functions, collapse = ", ")
  )
}

################################################################################
# Settings
################################################################################

INPUT_FILE <- "phenotype_metadata.txt"

CACHE_DIR <- "cache"
OUTPUT_DIR <- "outputs"
ERROR_LOG <- file.path(OUTPUT_DIR, "pipeline_errors.log")

GOWER_MIN_OVERLAP <- 1

#PERMANOVA & PERMDISP
PRIMARY_THRESHOLD <- 13
PERMDISP_PERMUTATIONS <- 999
SUBSAMPLE_N_PER_REGION <- 250
SUBSAMPLE_REPLICATES <- 999
PERMANOVA_LARGE_N_PER_REGION <- 2000
PERMANOVA_LARGE_PERMUTATIONS <- 199
PAIRWISE_CLUSTER_HEIGHTS <- seq(0.0125, 0.20, by = 0.0125)  

#RICHNESS 
RICHNESS_SUBSAMPLE_N <- 250
RICHNESS_REPLICATES <- 999
RETENTION_LOW_THRESHOLD <- 0.5  # for summarise_temporal_imbalance()

#TURNOVER
TURNOVER_BIN_WIDTH <- 1
TURNOVER_MIN_ISOLATES_PER_BIN_CULTIVAR <- 5
TURNOVER_MIN_SHARED_CULTIVARS <- 5
TURNOVER_MIN_ISOLATES_FLAG <- 10       # flag_thin_transitions()
TURNOVER_MIN_SHARED_CULTIVARS_FLAG <- 8
TURNOVER_MIN_ISOLATES_PER_YEAR <- 20   # years below this are dropped, not just flagged
TURNOVER_N_PERM <- 999
TURNOVER_EPISODICITY_TOP_FRACTION <- 0.10
TURNOVER_BOOTSTRAP_N <- 999
TURNOVER_BLOCK_LENGTH <- 3  # ~n^(1/3) for Europe's ~25 and USA's ~36 transitions
TURNOVER_BALANCED_N_PER_BIN <- 20
TURNOVER_BALANCED_REPS <- 500
TURNOVER_BALANCED_MIN_ISOLATES_RESAMPLE <- 3  # lower per-replicate threshold, see balanced_resample_turnover() docs
TURNOVER_PERM_ALPHA <- 0.05

#CORES
N_CORES <- suppressWarnings(
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA))
)
if (is.na(N_CORES) || N_CORES < 1) {
  N_CORES <- max(1L, parallel::detectCores() - 1L)
}

# Per-stage override: set any of these to TRUE to force that stage (and
# everything downstream of it, since it will consume fresh upstream
# output) to recompute rather than load from cache.
FORCE <- list(
  load_ordinal = TRUE,
  load_binary = TRUE,
  overlap_filter = TRUE,
  zero_overlap_pruning = TRUE,
  gower_raw = TRUE,
  permdisp = TRUE,
  balanced_subsampling = TRUE,
  permanova_confirmatory = TRUE,
  temporal_retention = TRUE,
  pairwise_cluster_richness = TRUE,
  turnover_freq = TRUE,
  turnover_all = TRUE,
  turnover_significance = TRUE,
  turnover_episodicity = TRUE,
  turnover_episodicity_block = TRUE,
  turnover_balanced = TRUE
)

dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

################################################################################
# Stage 1: load data (ordinal and binary encodings)
################################################################################

#ordinary data
# -, (-), %, (+), + 
# 0,   1, 2,   3, 4
ord <- run_step(
  label = "Load ordinal phenotype matrix",
  path = file.path(CACHE_DIR, "ordinal_matrix.rds"),
  expr = load_phenotype_matrix(INPUT_FILE, encoding = "ordinal"),
  force = FORCE$load_ordinal,
  log_path = ERROR_LOG
)

#binary data
# -, (-), %, (+), + 
# 0,   0, NA,  1, 1
bin <- run_step(
  label = "Load binary phenotype matrix",
  path = file.path(CACHE_DIR, "binary_matrix.rds"),
  expr = load_phenotype_matrix(INPUT_FILE, encoding = "binary"),
  force = FORCE$load_binary,
  log_path = ERROR_LOG
)

# Normalize a `year` column ONCE, here, for BOTH ord$meta and bin$meta --
# the loader carries the raw column through as Year.listed (capital Y,
# .listed suffix, per make.names()); several downstream consumers
# (richness's check_temporal_retention(), in particular) expect a plain
# `year` column and have no fallback if it's absent. Previously this
# fallback existed ONLY inline in the turnover section below (duplicated
# there, easy to forget elsewhere) -- richness's temporal retention check
# was silently receiving full_meta$year == NULL, filtering to zero rows,
# and reporting "No non-missing-year records to assess" without ever
# raising an error. Normalizing once here, immediately after load,
# guarantees every downstream stage sees a working `year` column instead
# of needing its own copy of this same fallback logic.
normalize_year_column <- function(meta, label) {
  if ("Year.listed" %in% names(meta)) {
    meta$year <- suppressWarnings(as.numeric(meta$Year.listed))
  } else if ("year" %in% names(meta)) {
    meta$year <- suppressWarnings(as.numeric(meta$year))
  } else {
    stop(
      "normalize_year_column: no collection-year column found in ", label,
      "$meta. Expected 'Year.listed' or legacy 'year'. Available columns: ",
      paste(names(meta), collapse = ", ")
    )
  }
  n_finite <- sum(is.finite(meta$year))
  message(label, "$meta year metadata: ", n_finite, " / ", nrow(meta), " isolates have a finite collection year.")
  meta
}

ord$meta <- normalize_year_column(ord$meta, "ord")
bin$meta <- normalize_year_column(bin$meta, "bin")

# Distances are intentionally NOT computed here. The canonical ordinal
# analysis population is defined first in Stage 2 by:
#
#   same-region median-overlap QC -> zero-overlap pruning
#
# Both raw and penalized Gower matrices are then computed on exactly that
# same retained set.

################################################################################
# Stage 2: canonical ordinal QC -> raw/penalized Gower -> PERMDISP
#
# The isolate set is defined ONCE:
#
#   (1) same-region median-overlap QC at PRIMARY_THRESHOLD
#   (2) remove isolates only as needed to eliminate ZERO-overlap pairs
#
# We then compute raw Gower distance on exactly this canonical set.
# (Overlap-penalized distance was tried and dropped for this pipeline --
# see the note at GOWER_MIN_OVERLAP in Settings above.)
################################################################################

overlap_filtered <- run_step(
  label = paste0(
    "Overlap-threshold filter (threshold = ",
    PRIMARY_THRESHOLD,
    ")"
  ),
  path = file.path(
    CACHE_DIR,
    paste0("overlap_filtered_primary_t", PRIMARY_THRESHOLD, "_v2.rds")
  ),
  expr = filter_by_overlap_threshold(
    ord$X,
    ord$meta$region,
    threshold = PRIMARY_THRESHOLD
  ),
  force = FORCE$overlap_filter || FORCE$load_ordinal,
  log_path = ERROR_LOG
)

if (
  !is.list(overlap_filtered) ||
  is.null(overlap_filtered$X) ||
  !is.matrix(overlap_filtered$X) ||
  is.null(overlap_filtered$region) ||
  is.null(overlap_filtered$overlap_qc)
) {
  stop(
    "Overlap-threshold filtering did not return a valid result. ",
    "Inspect ", ERROR_LOG, " for the original error."
  )
}

write.csv(
  overlap_filtered$overlap_qc,
  file.path(OUTPUT_DIR, "isolate_overlap_qc.csv"),
  row.names = FALSE
)

X_primary_pre_zero <- overlap_filtered$X
meta_primary_pre_zero <- ord$meta[
  rownames(X_primary_pre_zero),
  ,
  drop = FALSE
]
meta_primary_pre_zero$region <- overlap_filtered$region

message(
  "Primary overlap-QC population: ",
  nrow(X_primary_pre_zero),
  " isolates. Europe=",
  sum(meta_primary_pre_zero$region == "Europe"),
  ", USA=",
  sum(meta_primary_pre_zero$region == "USA"),
  "."
)

zero_pruned <- run_step(
  label = "Zero-overlap pruning",
  path = file.path(
    CACHE_DIR,
    paste0("zero_overlap_pruning_t", PRIMARY_THRESHOLD, "_v2.rds")
  ),
  expr = prune_zero_overlap_isolates(
    X_primary_pre_zero,
    groups = meta_primary_pre_zero$region,
    isolate_ids = rownames(X_primary_pre_zero),
    verbose = TRUE
  ),
  force = FORCE$zero_overlap_pruning || FORCE$overlap_filter || FORCE$load_ordinal,
  log_path = ERROR_LOG
)

if (
  !is.list(zero_pruned) ||
  is.null(zero_pruned$retained_ids) ||
  length(zero_pruned$retained_ids) < 2
) {
  stop(
    "Zero-overlap pruning did not return a valid retained isolate set. ",
    "Inspect ", ERROR_LOG, " for the original error."
  )
}

primary_ids <- zero_pruned$retained_ids
X_primary <- X_primary_pre_zero[primary_ids, , drop = FALSE]
meta_primary <- meta_primary_pre_zero[primary_ids, , drop = FALSE]
meta_primary$region <- droplevels(as.factor(meta_primary$region))

write.csv(
  zero_pruned$removal_log,
  file.path(OUTPUT_DIR, "zero_overlap_pruning_removal_log.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    isolate_id = rownames(X_primary_pre_zero),
    region = as.character(meta_primary_pre_zero$region),
    retained_after_zero_overlap_pruning =
      rownames(X_primary_pre_zero) %in% primary_ids
  ),
  file.path(OUTPUT_DIR, "zero_overlap_pruning_qc.csv"),
  row.names = FALSE
)

message(
  "Canonical ordinal QC set: ",
  nrow(X_primary),
  " isolates. Europe=",
  sum(meta_primary$region == "Europe"),
  ", USA=",
  sum(meta_primary$region == "USA"),
  "."
)

# Defensive verification: every retained pair must share >= 1 scored cultivar.
# This is intentionally a zero-overlap check only; we do NOT impose >=10.
shared_primary <- tcrossprod(!is.na(X_primary))
if (nrow(shared_primary) > 1L) {
  min_shared_primary <- min(shared_primary[upper.tri(shared_primary)])
  if (!is.finite(min_shared_primary) || min_shared_primary < 1L) {
    stop("Zero-overlap pruning failed: at least one retained pair has no shared cultivar.")
  }
  message(
    "Canonical QC verification: minimum pairwise shared cultivars = ",
    min_shared_primary, "."
  )
}
rm(shared_primary)

################################################################################
# Stage 2B: compute Gower distance (raw) on the canonical QC set
################################################################################

gower_raw <- run_step(
  label = "Gower distance (raw; canonical QC set)",
  path = file.path(
    CACHE_DIR,
    paste0("gower_raw_t", PRIMARY_THRESHOLD, "_zero_overlap_v2.rds")
  ),
  expr = compute_gower_distance(
    X_primary,
    primary_ids,
    method = "raw",
    min_overlap = GOWER_MIN_OVERLAP
  ),
  force = FORCE$gower_raw || FORCE$zero_overlap_pruning ||
    FORCE$overlap_filter || FORCE$load_ordinal,
  log_path = ERROR_LOG
)

Dmat_primary <- as.matrix(gower_raw)

# Guarantee identical sample/order.
if (
  nrow(Dmat_primary) != length(primary_ids) ||
  ncol(Dmat_primary) != length(primary_ids)
) {
  stop("Gower matrix dimensions do not match the canonical QC set.")
}
if (is.null(rownames(Dmat_primary))) {
  rownames(Dmat_primary) <- primary_ids
}
if (is.null(colnames(Dmat_primary))) {
  colnames(Dmat_primary) <- primary_ids
}
if (!identical(rownames(Dmat_primary), primary_ids) ||
    !identical(colnames(Dmat_primary), primary_ids)) {
  stop("Gower matrix IDs/order do not match the canonical QC set.")
}
if (anyNA(Dmat_primary) || any(!is.finite(Dmat_primary))) {
  stop(
    "Gower matrix contains non-finite entries after zero-overlap ",
    "pruning. Check compute_gower_distance(min_overlap = 1)."
  )
}

message(
  "Primary ordinal distance matrix ready (raw Gower, n = ",
  nrow(Dmat_primary), ")."
)

################################################################################
# Stage 2C: PERMDISP consumes the precomputed distance matrix
################################################################################

permdisp_result <- run_step(
  label = paste0("PERMDISP at threshold ", PRIMARY_THRESHOLD),
  path = file.path(
    CACHE_DIR,
    paste0("permdisp_primary_t", PRIMARY_THRESHOLD, "_zero_overlap_v2.rds")
  ),
  expr = run_permdisp(
    Dmat_primary,
    meta_primary$region,
    permutations = PERMDISP_PERMUTATIONS,
    seed = 1
  ),
  force = FORCE$permdisp,
  log_path = ERROR_LOG
)

if (
  !is.list(permdisp_result) ||
  is.null(permdisp_result$standardized_effect) ||
  length(permdisp_result$standardized_effect) != 1L
) {
  stop(
    "PERMDISP did not return a valid result. ",
    "Inspect ", ERROR_LOG, " for the original error."
  )
}

message(
  "PERMDISP: Cohen's d = ",
  round(permdisp_result$standardized_effect, 3),
  ", p = ",
  permdisp_result$permutation_p
)

# Compatibility alias used by downstream code. No further pruning occurs.
meta_primary_pruned <- meta_primary

################################################################################
# Stage 3: balanced subsampling robustness (mean pairwise Gower + PERMANOVA
# R2 distribution)
################################################################################

balanced_result <- run_step(
  label = "Balanced subsampling",
  path = file.path(CACHE_DIR, "balanced_subsampling_v2.rds"),
  expr = run_balanced_subsampling(
    Dmat_primary,
    meta_primary_pruned$region,
    n_per_region = SUBSAMPLE_N_PER_REGION,
    n_reps = SUBSAMPLE_REPLICATES,
    seed = 1
  ),
  force = FORCE$balanced_subsampling,
  log_path = ERROR_LOG
)

message(
  "Balanced subsampling: mean pairwise Gower difference = ",
  round(mean(balanced_result$pairwise_gower_difference), 4),
  " (", round(100 * mean(balanced_result$pairwise_gower_difference > 0), 1),
  "% of replicates positive)"
)

################################################################################
# Stage 3B: Richness (pairwise-cluster substrate)
#
# This is the sole richness method now used for inference (classic
# exact-profile/complete-case richness was dropped due to severe,
# temporally-confounded retention imbalance -- see richness.R header
# comment). The temporal-retention check below confirms this substrate
# doesn't share that problem before trusting the richness numbers.
#
# meta_primary is the canonical ordinal QC population after threshold-13
# filtering plus zero-overlap pruning. Dmat_primary has exactly the same
# isolates regardless of raw vs penalized distance, so richness differences
# between distance methods cannot be caused by changing sample composition.
################################################################################

retention_check <- run_step(
  label = "Temporal retention check (pairwise-cluster substrate)",
  path = file.path(CACHE_DIR, "richness_retention_check_zero_overlap_v3.rds"),
  expr = check_temporal_retention(
    retained_ids = rownames(Dmat_primary),
    full_meta = meta_primary_pre_zero
  ),
  force = FORCE$temporal_retention,
  log_path = ERROR_LOG
)

imbalance_summary <- summarise_temporal_imbalance(
  retention_check,
  low_thresh = RETENTION_LOW_THRESHOLD
)

write.csv(
  retention_check,
  file.path(OUTPUT_DIR, "richness_temporal_retention.csv"),
  row.names = FALSE
)
write.csv(
  imbalance_summary,
  file.path(OUTPUT_DIR, "richness_temporal_imbalance_summary.csv"),
  row.names = FALSE
)

richness_result <- run_step(
  label = "Pairwise-cluster richness sweep",
  path = file.path(CACHE_DIR, "pairwise_cluster_richness_v2.rds"),
  expr = run_pairwise_cluster_richness(
    Dmat_primary,
    meta_primary_pruned$region,
    heights = PAIRWISE_CLUSTER_HEIGHTS,
    n_sub_requested = RICHNESS_SUBSAMPLE_N,
    n_reps = RICHNESS_REPLICATES,
    seed = 1
  ),
  force = FORCE$pairwise_cluster_richness,
  log_path = ERROR_LOG
)

write.csv(
  richness_result$summary,
  file.path(OUTPUT_DIR, "pairwise_cluster_richness_summary.csv"),
  row.names = FALSE
)

message("\nPairwise-cluster richness summary:")
print(richness_result$summary[, c(
  "cluster_height", "n_clusters_total", "status",
  "fraction_europe_richer", "mean_richness_difference"
)])

richness_plots <- plot_pairwise_cluster_richness(richness_result$summary)
if (!is.null(richness_plots)) {
  ggplot2::ggsave(
    file.path(OUTPUT_DIR, "pairwise_cluster_richness_effect.png"),
    richness_plots$effect, width = 8, height = 5, dpi = 300
  )
  ggplot2::ggsave(
    file.path(OUTPUT_DIR, "pairwise_cluster_richness_n_clusters.png"),
    richness_plots$n_clusters, width = 8, height = 5, dpi = 300
  )
}

################################################################################
# Stage 3C: Temporal turnover in virulence frequency
#
# Uses bin$X / bin$meta -- the FULL binary-encoded population from Stage
# 1 -- rather than X_primary/meta_primary (the overlap-threshold-filtered
# subset used for PERMDISP/PERMANOVA/richness). Turnover is inherently
# about tracking frequency over the full temporal record; applying an
# isolate-level overlap QC filter here would distort exactly the temporal
# coverage this analysis needs, the same distortion problem diagnosed for
# complete-case richness in Stage 3B.
#
# TURNOVER_BIN_WIDTH tradeoff: annual bins (width=1) give the finest
# temporal resolution, but in sparsely-sampled years/regions (especially
# pre-2000 USA -- see the year-retention diagnostics from the richness
# analysis), many cultivars in a given year-bin won't clear
# TURNOVER_MIN_ISOLATES_PER_BIN_CULTIVAR, which can produce gaps or
# n_shared_cultivars values too low to compute a transition at all
# (min_shared_cultivars). A wider fixed width (e.g. 5 years) pools more
# isolates per bin at the cost of temporal resolution. Adaptive binning
# (build_adaptive_bins() in binning_utils.R) is a middle ground -- it
# naturally collapses to ~1-year bins once sampling density is high
# enough and only pools sparser historical eras into wider bins -- but
# note compute_turnover()'s require_equal_calendar_gap check must be set
# to FALSE for adaptive bins, since calendar width legitimately varies
# bin to bin; any turnover magnitude comparison across adaptive-mode
# transitions should not be read as equal-time-step comparisons.
#
# Includes the two robustness checks flagged in an earlier session and
# never run before the turnover contrast (USA episodic, Europe
# comparatively flat) was treated as established -- see turnover.R header.
################################################################################

# bin$meta$year was normalized once, right after Stage 1 loading, so it's
# guaranteed to exist here -- no need to re-derive/fall back per-consumer.
turnover_year <- bin$meta$year

turnover_bin_label_raw <- get_bin_label(
  turnover_year, mode = "fixed", width = TURNOVER_BIN_WIDTH
)
turnover_bin_mid <- get_bin_mid(
  turnover_bin_label_raw, mode = "fixed", width = TURNOVER_BIN_WIDTH
)
turnover_bin_index <- get_bin_index(
  turnover_bin_label_raw, mode = "fixed", width = TURNOVER_BIN_WIDTH
)

# Drop (not just flag) region-years below TURNOVER_MIN_ISOLATES_PER_YEAR:
# per-request, present confident results only rather than stretching to
# cover the full historical span at the cost of noisy per-year estimates.
# compute_turnover()'s existing calendar-adjacency check means a dropped
# year correctly breaks the series at that point rather than silently
# bridging across the gap (verified in modules/turnover.R testing).
coverage_filtered <- filter_bins_by_min_isolates(
  bin$meta, turnover_bin_label_raw, min_isolates = TURNOVER_MIN_ISOLATES_PER_YEAR
)
turnover_bin_label <- coverage_filtered$bin_label

write.csv(
  coverage_filtered$counts,
  file.path(OUTPUT_DIR, "turnover_year_coverage.csv"),
  row.names = FALSE
)
dropped_years <- coverage_filtered$counts[!coverage_filtered$counts$keep, ]
message(
  "Turnover: dropped ", nrow(dropped_years), " of ",
  nrow(coverage_filtered$counts), " region-years for having fewer than ",
  TURNOVER_MIN_ISOLATES_PER_YEAR, " isolates:"
)
if (nrow(dropped_years) > 0) print(dropped_years)

turnover_freq <- run_step(
  label = "Virulence frequency by region/bin/cultivar",
  path = file.path(CACHE_DIR, "turnover_freq.rds"),
  expr = compute_freq_by_bin(
    bin$X, bin$meta, turnover_bin_label, turnover_bin_mid, turnover_bin_index,
    min_isolates_per_bin_cultivar = TURNOVER_MIN_ISOLATES_PER_BIN_CULTIVAR
  ),
  force = FORCE$turnover_freq,
  log_path = ERROR_LOG
)

turnover_result <- run_step(
  label = "Bin-to-bin turnover (Bray-Curtis)",
  path = file.path(CACHE_DIR, "turnover_all.rds"),
  expr = compute_turnover_all(
    turnover_freq,
    min_shared_cultivars = TURNOVER_MIN_SHARED_CULTIVARS,
    require_equal_calendar_gap = TRUE,
    fixed_width = TURNOVER_BIN_WIDTH
  ),
  force = FORCE$turnover_all,
  log_path = ERROR_LOG
)

turnover_bin_sizes <- summarise_bin_sample_sizes(
  bin$X, bin$meta, turnover_bin_label
)

turnover_flagged <- flag_thin_transitions(
  turnover_result,
  turnover_bin_sizes,
  min_isolates_flag = TURNOVER_MIN_ISOLATES_FLAG,
  min_shared_cultivars_flag = TURNOVER_MIN_SHARED_CULTIVARS_FLAG
)

write.csv(
  turnover_flagged,
  file.path(OUTPUT_DIR, "turnover_all.csv"),
  row.names = FALSE
)
write.csv(
  turnover_bin_sizes,
  file.path(OUTPUT_DIR, "turnover_bin_sample_sizes.csv"),
  row.names = FALSE
)

message("\nTurnover transitions flagged as thin-sample: ",
  sum(turnover_flagged$flagged), " of ", nrow(turnover_flagged))
print(turnover_flagged[turnover_flagged$flagged, c(
  "region", "bin_from", "bin_to", "n_isolates_from", "n_isolates_to",
  "n_shared_cultivars", "turnover_bray_curtis"
)])

# Per-transition permutation significance: pools isolates from both
# adjacent bins, randomly reassigns to groups of the same sizes, and
# tests whether observed turnover exceeds what pure sampling noise would
# produce given those actual bin sizes. This is the principled per-point
# reliability signal (answers "is each plotted point significant?"),
# more informative than the fixed isolate-count flag above since it
# accounts for each transition's specific sample sizes rather than a
# single threshold.
turnover_tested <- run_step(
  label = "Per-transition permutation significance test",
  path = file.path(CACHE_DIR, "turnover_significance.rds"),
  expr = permute_turnover_significance(
    bin$X, bin$meta, turnover_bin_label, turnover_flagged,
    min_isolates_per_bin_cultivar = TURNOVER_MIN_ISOLATES_PER_BIN_CULTIVAR,
    min_shared_cultivars = TURNOVER_MIN_SHARED_CULTIVARS,
    n_perm = TURNOVER_N_PERM,
    alpha = TURNOVER_PERM_ALPHA,
    seed = 1
  ),
  force = FORCE$turnover_significance,
  log_path = ERROR_LOG
)

write.csv(
  turnover_tested,
  file.path(OUTPUT_DIR, "turnover_all.csv"),
  row.names = FALSE
)

message(
  "\nTurnover transitions significant at p_perm < ", TURNOVER_PERM_ALPHA, ": ",
  sum(turnover_tested$significant, na.rm = TRUE), " of ",
  sum(!is.na(turnover_tested$significant))
)

# FDR correction within each region: report raw p_perm descriptively,
# use significant_fdr for claims about individual turnover events.
turnover_tested <- add_fdr_correction(turnover_tested, alpha = TURNOVER_PERM_ALPHA)
message(
  "Significant after within-region BH-FDR correction: ",
  sum(turnover_tested$significant_fdr, na.rm = TRUE), " of ",
  sum(!is.na(turnover_tested$significant_fdr))
)
write.csv(
  turnover_tested,
  file.path(OUTPUT_DIR, "turnover_all.csv"),
  row.names = FALSE
)

# Do Bray-Curtis and mean absolute frequency change agree in temporal
# pattern? Disagreement means Bray-Curtis is partly reflecting regional
# baseline virulence frequency rather than pure change.
turnover_metric_agreement <- check_metric_agreement(turnover_tested)
write.csv(
  turnover_metric_agreement,
  file.path(OUTPUT_DIR, "turnover_metric_agreement.csv"),
  row.names = FALSE
)
message("\nBray-Curtis vs. mean absolute frequency change agreement, by region:")
print(turnover_metric_agreement)

# Fixed common-panel coverage check: how many cultivars would survive as
# a fixed panel under three scopes? ALWAYS check this before treating a
# fixed panel as primary -- can collapse to very few cultivars (as
# happened with complete-case richness elsewhere in this project).
turnover_panel_coverage <- check_common_panel_coverage(
  bin$X, bin$meta, turnover_bin_label,
  min_isolates_per_bin_cultivar = TURNOVER_MIN_ISOLATES_PER_BIN_CULTIVAR
)
write.csv(
  turnover_panel_coverage,
  file.path(OUTPUT_DIR, "turnover_common_panel_coverage.csv"),
  row.names = FALSE
)
message("\nFixed common-panel coverage (cultivars surviving in every bin):")
print(turnover_panel_coverage)

# Complementary to the per-point significance test above: does turnover
# magnitude still show a SYSTEMATIC relationship with sample size across
# all transitions in a region, even among individually-significant
# points? A residual correlation would suggest part of a region's
# overall volatility level (not just individual points) tracks its raw
# sampling-intensity variability (see Fig 1C) rather than being purely
# biological.
turnover_size_dependence <- check_turnover_sample_size_dependence(
  turnover_tested, size_metric = "min_endpoint"
)
write.csv(
  turnover_size_dependence,
  file.path(OUTPUT_DIR, "turnover_size_dependence_check.csv"),
  row.names = FALSE
)
message("\nResidual sample-size dependence of turnover magnitude, by region:")
print(turnover_size_dependence)

# Regional episodicity: direct summary statistics plus a bootstrap test
# of the paper's actual claim ("USA is more episodic than Europe"),
# rather than inferring it from which individual points are significant.
turnover_episodicity <- run_step(
  label = "Regional episodicity summary",
  path = file.path(CACHE_DIR, "turnover_episodicity_top_fraction.rds"),
  expr = compute_episodicity(
    turnover_tested,
    top_fraction = TURNOVER_EPISODICITY_TOP_FRACTION
  ),
  force = FORCE$turnover_episodicity,
  log_path = ERROR_LOG
)
write.csv(
  turnover_episodicity,
  file.path(OUTPUT_DIR, "turnover_episodicity_summary.csv"),
  row.names = FALSE
)
message("\nRegional episodicity summary:")
print(turnover_episodicity)

turnover_episodicity_bootstrap <- do.call(rbind, lapply(
  c(
    "gini",
    "concentration_top_fraction",
    "variance",
    "cv",
    "mad",
    "max_turnover"
  ),
  function(m) {
    bootstrap_episodicity_difference(
      turnover_tested,
      top_fraction = TURNOVER_EPISODICITY_TOP_FRACTION,
      n_boot = TURNOVER_BOOTSTRAP_N,
      metric = m,
      seed = 1
    )
  }
))
write.csv(
  turnover_episodicity_bootstrap,
  file.path(OUTPUT_DIR, "turnover_episodicity_bootstrap.csv"),
  row.names = FALSE
)
message("\nBootstrap comparison of episodicity (USA - Europe), by metric:")
print(turnover_episodicity_bootstrap)

# Block-bootstrap companion: bootstrap_episodicity_difference() above
# treats transitions as independent, but adjacent transitions share an
# endpoint bin and can be genuinely correlated (confirmed empirically:
# USA lag-1 autocorrelation ~0.45, p<0.01; Europe ~0.08, not
# significant). The block bootstrap resamples contiguous runs of
# transitions instead of individual ones, so a substantially wider
# interval here versus the i.i.d. version above indicates the latter was
# overconfident. Requires turnover_tested sorted in temporal order within
# each region -- compute_turnover_all() already produces this ordering
# (each region's transitions arranged by bin_index internally, regions
# stacked in sequence), reasserted here defensively.
turnover_tested_ordered <- turnover_tested[
  order(turnover_tested$region, turnover_tested$bin_index_from),
]

turnover_episodicity_bootstrap_block <- run_step(
  label = "Block-bootstrap episodicity comparison",
  path = file.path(CACHE_DIR, "turnover_episodicity_bootstrap_block.rds"),
  expr = do.call(rbind, lapply(
    c(
      "gini",
      "concentration_top_fraction",
      "variance",
      "cv",
      "mad",
      "max_turnover"
    ),
    function(m) {
      bootstrap_episodicity_difference_block(
        turnover_tested_ordered,
        top_fraction = TURNOVER_EPISODICITY_TOP_FRACTION,
        block_length = TURNOVER_BLOCK_LENGTH,
        n_boot = TURNOVER_BOOTSTRAP_N,
        metric = m,
        seed = 1
      )
    }
  )),
  force = FORCE$turnover_episodicity_block,
  log_path = ERROR_LOG
)
write.csv(
  turnover_episodicity_bootstrap_block,
  file.path(OUTPUT_DIR, "turnover_episodicity_bootstrap_block.csv"),
  row.names = FALSE
)

episodicity_comparison <- merge(
  turnover_episodicity_bootstrap[, c("metric", "q025", "q975", "fraction_usa_greater")],
  turnover_episodicity_bootstrap_block[, c("metric", "q025", "q975", "fraction_usa_greater")],
  by = "metric", suffixes = c("_iid", "_block")
)
episodicity_comparison$width_ratio_block_over_iid <-
  (episodicity_comparison$q975_block - episodicity_comparison$q025_block) /
  (episodicity_comparison$q975_iid - episodicity_comparison$q025_iid)
write.csv(
  episodicity_comparison,
  file.path(OUTPUT_DIR, "turnover_episodicity_iid_vs_block_comparison.csv"),
  row.names = FALSE
)
message(
  "\nBlock-bootstrap comparison (block_length=", TURNOVER_BLOCK_LENGTH,
  "): interval width ratio vs. i.i.d. bootstrap, by metric (>1 = i.i.d. ",
  "was narrower / potentially overconfident):"
)
print(episodicity_comparison[, c("metric", "width_ratio_block_over_iid", "fraction_usa_greater_iid", "fraction_usa_greater_block")])

# Balanced-resampling turnover: equalizes precision across transitions of
# very different total N (the >=20 floor alone does not).
turnover_balanced <- run_step(
  label = "Balanced-resampling turnover",
  path = file.path(CACHE_DIR, "turnover_balanced.rds"),
  expr = balanced_resample_turnover(
    bin$X, bin$meta, turnover_bin_label, turnover_tested,
    n_per_bin = TURNOVER_BALANCED_N_PER_BIN,
    min_isolates_per_bin_cultivar = TURNOVER_MIN_ISOLATES_PER_BIN_CULTIVAR,
    min_isolates_per_bin_cultivar_resample = TURNOVER_BALANCED_MIN_ISOLATES_RESAMPLE,
    min_shared_cultivars = TURNOVER_MIN_SHARED_CULTIVARS,
    n_reps = TURNOVER_BALANCED_REPS,
    seed = 1
  ),
  force = FORCE$turnover_balanced,
  log_path = ERROR_LOG
)
write.csv(
  turnover_balanced,
  file.path(OUTPUT_DIR, "turnover_balanced_resampling.csv"),
  row.names = FALSE
)
message(
  "\nBalanced-resampling turnover: ",
  sum(turnover_balanced$n_reps_valid == 0), " of ", nrow(turnover_balanced),
  " transitions could not be resampled (insufficient isolates at n_per_bin=",
  TURNOVER_BALANCED_N_PER_BIN, ")"
)

turnover_plot <- tryCatch(
  plot_turnover(turnover_tested, bin_mode_label = "fixed"),
  error = function(e) {
    message("plot_turnover() failed (likely ggplot2 unavailable): ", conditionMessage(e))
    NULL
  }
)
if (!is.null(turnover_plot)) {
  ggplot2::ggsave(
    file.path(OUTPUT_DIR, "turnover_by_region.pdf"),
    turnover_plot, width = 9, height = 5, dpi = 300
  )
}

################################################################################
# Stage 4: large balanced confirmatory PERMANOVA
################################################################################

permanova_result <- run_step(
  label = "Large balanced confirmatory PERMANOVA",
  path = file.path(CACHE_DIR, "permanova_confirmatory_v2.rds"),
  expr = run_permanova_confirmatory(
    Dmat_primary,
    meta_primary_pruned$region,
    n_per_region = PERMANOVA_LARGE_N_PER_REGION,
    permutations = PERMANOVA_LARGE_PERMUTATIONS,
    parallel_cores = N_CORES,
    seed = 1
  ),
  force = FORCE$permanova_confirmatory,
  log_path = ERROR_LOG
)

message(
  "PERMANOVA: R2 = ", round(permanova_result$r2, 3),
  ", p = ", permanova_result$permutation_p
)

################################################################################
# Stage 5+: richness, cultivar heterogeneity, binary confirmation, network,
# turnover -- each follows the identical pattern: a pure function in its
# own module file, called here via run_step() with its own cache path and
# FORCE entry. Add them incrementally; nothing above needs to change.
################################################################################

message(
  "\nPipeline complete. Cached results in: ", normalizePath(CACHE_DIR)
)
