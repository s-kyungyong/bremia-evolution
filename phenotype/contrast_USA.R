#!/usr/bin/env Rscript

################################################################################
# geographic_structure_analysis.R
#
# Geographic structure of USA virulence phenotypes.
#
# Workflow
#   1) Load and ordinal-encode phenotype data.
#   2) Apply isolate-level shared-cultivar overlap QC.
#   3) Compute one master fixed-scale ordinal Gower distance matrix.
#   4) For each configured categorical geographic analysis:
#        - QC: counts per group
#        - QC: group x time-bin counts
#        - PERMANOVA: raw geographic effect
#        - PERMANOVA: TimeBin first, then geographic effect (by = "terms")
#        - PERMDISP: test for unequal within-group dispersion
#        - optional equal-N repeated-resampling robustness analysis
#   5) Mantel: county-centroid geographic distance vs phenotype distance.
#   6) Partial Mantel: control for pairwise difference in collection year.
#
# Phenotype distance is fixed-scale ordinal Gower:
#   d_ijk = |x_ik - x_jk| / 4
# averaged over cultivars scored in both isolates.
#
# IMPORTANT INTERPRETATION OF TIME-CONTROLLED PERMANOVA
#   Model: D ~ TimeBin + Group, by = "terms"
#   Terms are fitted sequentially. TimeBin is intentionally entered first so
#   the Group row quantifies additional geographic structure after temporal
#   structure has first been accounted for. Term order therefore matters.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(vegan)
  library(geosphere)
  library(tigris)
  library(sf)
})

set.seed(1)

################################################################################
# 0. Parameters
################################################################################

INPUT_FILE <- "../US_vs_EU/phenotype_metadata.txt"
OUTPUT_DIR <- "USA_geographic_structure"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

PHENO_COLS <- 8:94

SCORE_MAP <- c(
  "-"   = 0,
  "(-)" = 1,
  "%"   = 2,
  "(+)" = 3,
  "+"   = 4
)

KEEP_REGION <- "USA"

MIN_MEDIAN_SHARED_CULTIVARS <- 13
TIME_BIN_WIDTH <- 5

MIN_ISOLATES_PER_GROUP <- 30
MIN_GROUP_TIME_CELL_DIAGNOSTIC <- 5

# Final inferential runs.
N_PERM <- 999

# Equal-N repeated-resampling robustness check.
# Each replicate samples the same number of isolates from every geographic
# group and records both raw Group R2 and Group R2 after TimeBin is fitted first.
N_BALANCED_REPS <- 99
N_BALANCED_PERM <- 999

# -----------------------------------------------------------------------------
# Geographic analyses
#
# Each entry is an independent analysis. This makes the primary and
# supplementary tiers explicit rather than silently mixing problematic groups
# into the headline comparison.
#
# SubRegion_primary excludes:
#   - Other CA: undefined catch-all group and previously observed dispersion
#     concern.
#   - San Joaquin Valley: strongly temporally concentrated sampling, making
#     geographic and temporal effects difficult to separate.
#
# SubRegion_all retains these groups as a supplementary sensitivity analysis.
# Add "Other Desert" to SubRegion_all$levels only if it is actually present in
# the current data pull and you want it included.
#
# Set levels = NULL to use every observed level that passes
# MIN_ISOLATES_PER_GROUP.
# Set run_balanced = FALSE to skip repeated equal-N resampling for an analysis.
# -----------------------------------------------------------------------------

GEOGRAPHIC_ANALYSES <- list(
  
  State = list(
    group_col = "State",
    levels = c("CA", "AZ"),
    role = "primary",
    run_balanced = TRUE,
    note = paste(
      "Primary state comparison: California versus Arizona.",
      "TimeBin is fitted before State in the adjusted PERMANOVA."
    )
  ),
  
  SubRegion_primary = list(
    group_col = "SubRegion",
    levels = c(
      "Central Coast",
      "Southern Desert"
    ),
    role = "primary",
    run_balanced = TRUE,
    note = paste(
      "Primary sub-region comparison.",
      "Other CA excluded because it is an undefined catch-all with a",
      "dispersion concern; San Joaquin Valley excluded because sampling is",
      "strongly concentrated in a narrow temporal window."
    )
  ),
  
  SubRegion_all = list(
    group_col = "SubRegion",
    levels = c(
      "Central Coast",
      "Southern Desert",
      "San Joaquin Valley",
      "Other CA"
    ),
    role = "supplementary",
    run_balanced = FALSE,
    note = paste(
      "Supplementary broad sub-region comparison retained to show the result",
      "when temporally concentrated and heterogeneous catch-all groups are",
      "included. Interpret together with Group x TimeBin QC and PERMDISP."
    )
  )
)

# States included in the final Mantel analysis.
# Set to NULL to use all states with valid county-centroid coordinates.
MANTEL_STATES <- c("CA", "AZ")

################################################################################
# 1. Helper functions
################################################################################

clean_character <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}

normalize_state <- function(x) {
  x <- clean_character(x)
  xu <- toupper(x)
  
  case_when(
    xu %in% c("CA", "CALIFORNIA") ~ "CA",
    xu %in% c("AZ", "ARIZONA")    ~ "AZ",
    TRUE                           ~ x
  )
}

normalize_county_display <- function(x) {
  x <- clean_character(x)
  sub("\\s+County$", "", x, ignore.case = TRUE)
}

# Case-insensitive join key while retaining the original county spelling for
# reporting. This makes the tigris join robust to capitalization differences.
normalize_county_key <- function(x) {
  tolower(normalize_county_display(x))
}

make_time_bin <- function(year, width = 5) {
  start <- floor(year / width) * width
  
  ifelse(
    is.na(start),
    NA_character_,
    paste0(start, "-", start + width - 1)
  )
}

compute_raw_gower <- function(X) {
  
  n <- nrow(X)
  
  numerator <- matrix(0, n, n)
  overlap <- matrix(0L, n, n)
  
  for (j in seq_len(ncol(X))) {
    
    x <- X[, j]
    idx <- which(!is.na(x))
    
    if (length(idx) < 2L) next
    
    delta <- abs(
      outer(x[idx], x[idx], "-")
    ) / 4
    
    numerator[idx, idx] <-
      numerator[idx, idx] + delta
    
    overlap[idx, idx] <-
      overlap[idx, idx] + 1L
  }
  
  D <- numerator / overlap
  D[overlap == 0L] <- NA_real_
  diag(D) <- 0
  
  dimnames(D) <- list(
    rownames(X),
    rownames(X)
  )
  
  dimnames(overlap) <- dimnames(D)
  
  list(
    D = D,
    overlap = overlap
  )
}

write_adonis <- function(fit, path) {
  
  out <- as.data.frame(fit)
  out$term <- rownames(out)
  rownames(out) <- NULL
  
  out <- out %>%
    relocate(term)
  
  write.csv(
    out,
    path,
    row.names = FALSE
  )
}

write_permdisp <- function(fit, path) {
  
  out <- as.data.frame(fit$tab)
  out$term <- rownames(out)
  rownames(out) <- NULL
  
  out <- out %>%
    relocate(term)
  
  write.csv(
    out,
    path,
    row.names = FALSE
  )
}

get_adonis_term <- function(fit, term) {
  
  if (is.null(fit) || !term %in% rownames(fit)) {
    return(
      tibble(
        R2 = NA_real_,
        F = NA_real_,
        p = NA_real_
      )
    )
  }
  
  tibble(
    R2 = unname(fit[term, "R2"]),
    F = unname(fit[term, "F"]),
    p = unname(fit[term, "Pr(>F)"])
  )
}

summarize_balanced_metric <- function(x, metric_name) {
  
  x <- x[is.finite(x)]
  
  if (length(x) == 0L) {
    return(
      tibble(
        metric = metric_name,
        n_success = 0L,
        mean = NA_real_,
        median = NA_real_,
        q025 = NA_real_,
        q975 = NA_real_
      )
    )
  }
  
  tibble(
    metric = metric_name,
    n_success = length(x),
    mean = mean(x),
    median = median(x),
    q025 = unname(quantile(x, 0.025)),
    q975 = unname(quantile(x, 0.975))
  )
}

################################################################################
# 2. County centroid lookup
#
# County centroids are used only for the final Mantel analysis.
# Categorical State/SubRegion analyses do not require coordinates.
################################################################################

options(tigris_use_cache = TRUE)

county_shapes <- bind_rows(
  counties(state = "CA", cb = TRUE, year = 2022),
  counties(state = "AZ", cb = TRUE, year = 2022)
) %>%
  mutate(
    State = case_when(
      STATEFP == "06" ~ "CA",
      STATEFP == "04" ~ "AZ",
      TRUE ~ NA_character_
    )
  )

# Calculate centroids in a projected CRS, then return to WGS84.
county_centroid_sf <- county_shapes %>%
  st_transform(5070) %>%
  st_centroid() %>%
  st_transform(4326)

county_xy <- st_coordinates(county_centroid_sf)

county_centroids <- county_centroid_sf %>%
  st_drop_geometry() %>%
  transmute(
    County_tigris = normalize_county_display(NAME),
    CountyKey = normalize_county_key(NAME),
    State = State,
    lat = county_xy[, "Y"],
    lon = county_xy[, "X"]
  )

################################################################################
# 3. Load and encode phenotype data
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

required_columns <- c(
  "Unique.ID",
  "Country",
  "Continent",
  "Year.listed",
  "County",
  "State",
  "Region"
)

stopifnot(
  all(required_columns %in% names(dat)),
  !anyDuplicated(dat$Unique.ID),
  max(PHENO_COLS) <= ncol(dat)
)

region <- ifelse(
  dat$Country == "United States",
  "USA",
  ifelse(
    dat$Continent == "Europe",
    "Europe",
    NA_character_
  )
)

pheno_raw <- as.matrix(
  dat[, PHENO_COLS, drop = FALSE]
)

rownames(pheno_raw) <- dat$Unique.ID

pheno_raw[] <- trimws(pheno_raw)
pheno_raw[pheno_raw == ""] <- NA_character_
pheno_raw[!pheno_raw %in% names(SCORE_MAP)] <- NA_character_

X_ord <- matrix(
  SCORE_MAP[as.character(pheno_raw)],
  nrow = nrow(pheno_raw),
  ncol = ncol(pheno_raw),
  dimnames = dimnames(pheno_raw)
)

storage.mode(X_ord) <- "numeric"

meta <- tibble(
  isolate_id = dat$Unique.ID,
  Country = dat$Country,
  County = normalize_county_display(dat$County),
  CountyKey = normalize_county_key(dat$County),
  State = normalize_state(dat$State),
  SubRegion = clean_character(dat$Region),
  Year = suppressWarnings(as.numeric(dat$Year.listed)),
  region = region
)

keep <- !is.na(region) & region == KEEP_REGION

X_ord <- X_ord[
  keep,
  ,
  drop = FALSE
]

meta <- meta[
  keep,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(X_ord),
    meta$isolate_id
  ),
  all(meta$region == KEEP_REGION)
)

message(
  "Loaded ",
  nrow(X_ord),
  " ",
  KEEP_REGION,
  " isolates x ",
  ncol(X_ord),
  " cultivars."
)

################################################################################
# 4. Phenotype overlap QC
################################################################################

observed <- !is.na(X_ord)

shared_all <- tcrossprod(observed)
diag(shared_all) <- NA_real_

median_shared <- apply(
  shared_all,
  1,
  median,
  na.rm = TRUE
)

keep_qc <- is.finite(median_shared) &
  median_shared >= MIN_MEDIAN_SHARED_CULTIVARS

X_primary <- X_ord[
  keep_qc,
  ,
  drop = FALSE
]

meta_primary <- meta[
  keep_qc,
  ,
  drop = FALSE
]

meta_primary$median_shared_cultivars <-
  median_shared[keep_qc]

stopifnot(
  identical(
    rownames(X_primary),
    meta_primary$isolate_id
  )
)

message(
  "After phenotype overlap QC: ",
  nrow(X_primary),
  " / ",
  nrow(X_ord),
  " isolates retained."
)

write.csv(
  meta_primary %>%
    select(
      isolate_id,
      State,
      County,
      SubRegion,
      Year,
      median_shared_cultivars
    ),
  file.path(
    OUTPUT_DIR,
    "phenotype_qc_retained_isolates.csv"
  ),
  row.names = FALSE
)

################################################################################
# 5. Compute one phenotype distance matrix for all QC-passing isolates
################################################################################

gower_raw <- compute_raw_gower(X_primary)

D <- gower_raw$D
overlap <- gower_raw$overlap

pair_overlap <- overlap[upper.tri(overlap)]

message(
  "Pairwise shared-cultivar overlap after QC: min=",
  min(pair_overlap),
  ", median=",
  median(pair_overlap),
  ", max=",
  max(pair_overlap),
  "."
)

if (any(pair_overlap == 0L)) {
  stop(
    "At least one retained isolate pair shares zero scored cultivars. ",
    "adonis2/betadisper require a complete distance matrix."
  )
}

if (anyNA(D)) {
  stop(
    "Gower distance matrix contains missing pairwise distances."
  )
}

stopifnot(
  identical(
    rownames(D),
    meta_primary$isolate_id
  ),
  identical(
    colnames(D),
    meta_primary$isolate_id
  )
)

message(
  "Raw Gower distance matrix ready (n=",
  nrow(D),
  ")."
)

################################################################################
# 6. Add time bins and county centroids
################################################################################

meta_primary <- meta_primary %>%
  mutate(
    TimeBin = make_time_bin(
      Year,
      width = TIME_BIN_WIDTH
    )
  ) %>%
  left_join(
    county_centroids,
    by = c("CountyKey", "State")
  )

unmatched_counties <- meta_primary %>%
  filter(
    !is.na(County),
    !is.na(State),
    is.na(lat)
  ) %>%
  distinct(
    State,
    County
  )

if (nrow(unmatched_counties) > 0) {
  message(
    "Counties without centroid match (retained for categorical analyses, ",
    "excluded only from Mantel): ",
    paste(
      paste(
        unmatched_counties$State,
        unmatched_counties$County,
        sep = ":"
      ),
      collapse = ", "
    )
  )
}

################################################################################
# 7. Reusable categorical geographic analysis
################################################################################

run_geographic_analysis <- function(
    analysis_id,
    group_col,
    include_levels,
    role,
    note,
    run_balanced,
    meta,
    D,
    output_dir,
    min_group_n,
    min_cell_n,
    n_perm,
    n_balanced_reps,
    n_balanced_perm) {
  
  analysis_dir <- file.path(
    output_dir,
    analysis_id
  )
  
  dir.create(
    analysis_dir,
    showWarnings = FALSE,
    recursive = TRUE
  )
  
  message(
    "\n",
    paste(rep("=", 78), collapse = ""),
    "\n",
    analysis_id,
    " [",
    role,
    "] -- ",
    group_col,
    "\n",
    paste(rep("=", 78), collapse = "")
  )
  
  write.csv(
    tibble(
      analysis_id = analysis_id,
      group_variable = group_col,
      role = role,
      requested_levels = if (is.null(include_levels)) {
        "ALL_LEVELS_PASSING_QC"
      } else {
        paste(include_levels, collapse = "; ")
      },
      run_balanced = run_balanced,
      note = note
    ),
    file.path(
      analysis_dir,
      "analysis_definition.csv"
    ),
    row.names = FALSE
  )
  
  base_meta <- meta %>%
    transmute(
      isolate_id,
      Year,
      TimeBin,
      Group = clean_character(.data[[group_col]])
    ) %>%
    filter(
      !is.na(Group)
    )
  
  # User-controlled level selection.
  if (!is.null(include_levels)) {
    
    missing_requested <- setdiff(
      include_levels,
      unique(base_meta$Group)
    )
    
    if (length(missing_requested) > 0) {
      warning(
        analysis_id,
        ": requested levels absent from data: ",
        paste(missing_requested, collapse = ", ")
      )
    }
    
    base_meta <- base_meta %>%
      filter(
        Group %in% include_levels
      )
    
    # Use only requested levels actually present in this data pull.
    present_requested <- include_levels[
      include_levels %in% unique(base_meta$Group)
    ]
    
    base_meta$Group <- factor(
      base_meta$Group,
      levels = present_requested
    )
    
  } else {
    
    base_meta$Group <- factor(
      base_meta$Group
    )
  }
  
  # ---------------------------------------------------------------------------
  # QC 1: counts per geographic group
  #
  # n_total includes isolates with missing collection year.
  # n_with_time is the common sample used for raw PERMANOVA, adjusted
  # PERMANOVA, and PERMDISP so these analyses are directly comparable.
  # ---------------------------------------------------------------------------
  
  group_counts <- base_meta %>%
    group_by(Group, .drop = FALSE) %>%
    summarise(
      n_total = n(),
      n_with_time = sum(!is.na(TimeBin)),
      n_missing_time = sum(is.na(TimeBin)),
      .groups = "drop"
    ) %>%
    mutate(
      passes_min_n = n_with_time >= min_group_n
    )
  
  print(group_counts)
  
  write.csv(
    group_counts,
    file.path(
      analysis_dir,
      "qc_group_counts.csv"
    ),
    row.names = FALSE
  )
  
  retained_groups <- group_counts %>%
    filter(
      passes_min_n,
      n_with_time > 0
    ) %>%
    pull(Group) %>%
    as.character()
  
  if (length(retained_groups) < 2L) {
    stop(
      analysis_id,
      ": fewer than two groups pass MIN_ISOLATES_PER_GROUP = ",
      min_group_n,
      "."
    )
  }
  
  dropped_groups <- setdiff(
    as.character(group_counts$Group[group_counts$n_with_time > 0]),
    retained_groups
  )
  
  if (length(dropped_groups) > 0) {
    message(
      analysis_id,
      ": dropping groups below minimum n: ",
      paste(dropped_groups, collapse = ", ")
    )
  }
  
  analysis_meta <- base_meta %>%
    filter(
      as.character(Group) %in% retained_groups,
      !is.na(TimeBin)
    ) %>%
    mutate(
      Group = droplevels(Group),
      TimeBin = droplevels(factor(TimeBin))
    )
  
  # ---------------------------------------------------------------------------
  # QC 2: geographic group x time-bin counts
  # ---------------------------------------------------------------------------
  
  group_time_counts <- analysis_meta %>%
    count(
      Group,
      TimeBin,
      name = "n",
      .drop = FALSE
    )
  
  print(
    xtabs(
      n ~ Group + TimeBin,
      data = group_time_counts
    )
  )
  
  write.csv(
    group_time_counts,
    file.path(
      analysis_dir,
      "qc_group_x_time_counts.csv"
    ),
    row.names = FALSE
  )
  
  n_empty <- sum(group_time_counts$n == 0)
  n_sparse <- sum(
    group_time_counts$n > 0 &
      group_time_counts$n < min_cell_n
  )
  
  message(
    analysis_id,
    " Group x TimeBin QC: ",
    n_empty,
    " empty cells; ",
    n_sparse,
    " non-empty cells with n < ",
    min_cell_n,
    "."
  )
  
  # Number of geographic groups represented in each time bin.
  time_coverage <- group_time_counts %>%
    filter(n > 0) %>%
    count(
      TimeBin,
      name = "n_groups_present"
    )
  
  write.csv(
    time_coverage,
    file.path(
      analysis_dir,
      "qc_timebin_group_coverage.csv"
    ),
    row.names = FALSE
  )
  
  # ---------------------------------------------------------------------------
  # Explicit distance-matrix alignment by isolate ID
  # ---------------------------------------------------------------------------
  
  ids <- analysis_meta$isolate_id
  
  stopifnot(
    !anyDuplicated(ids),
    all(ids %in% rownames(D)),
    all(ids %in% colnames(D))
  )
  
  D_analysis <- D[
    ids,
    ids,
    drop = FALSE
  ]
  
  stopifnot(
    identical(
      rownames(D_analysis),
      analysis_meta$isolate_id
    ),
    identical(
      colnames(D_analysis),
      analysis_meta$isolate_id
    )
  )
  
  if (anyNA(D_analysis)) {
    stop(
      analysis_id,
      ": analysis distance matrix contains NA values."
    )
  }
  
  # ---------------------------------------------------------------------------
  # PERMANOVA 1: raw geographic effect
  # ---------------------------------------------------------------------------
  
  set.seed(1)
  
  permanova_raw <- adonis2(
    as.dist(D_analysis) ~ Group,
    data = analysis_meta,
    permutations = n_perm
  )
  
  print(permanova_raw)
  
  write_adonis(
    permanova_raw,
    file.path(
      analysis_dir,
      "permanova_raw.csv"
    )
  )
  
  # ---------------------------------------------------------------------------
  # PERMANOVA 2: geographic effect after accounting for time
  #
  # Sequential partition by design:
  #   1) TimeBin is fitted first.
  #   2) Group is fitted second.
  # Therefore the Group row is the additional variation explained by geography
  # after temporal structure has first received attribution.
  # ---------------------------------------------------------------------------
  
  permanova_time <- NULL
  
  if (nlevels(analysis_meta$TimeBin) >= 2L) {
    
    set.seed(1)
    
    permanova_time <- adonis2(
      as.dist(D_analysis) ~ TimeBin + Group,
      data = analysis_meta,
      permutations = n_perm,
      by = "terms"
    )
    
    print(permanova_time)
    
    write_adonis(
      permanova_time,
      file.path(
        analysis_dir,
        "permanova_control_time.csv"
      )
    )
    
  } else {
    
    warning(
      analysis_id,
      ": only one TimeBin is represented; ",
      "time-controlled PERMANOVA skipped."
    )
  }
  
  # ---------------------------------------------------------------------------
  # PERMDISP: test for unequal within-group dispersion
  # ---------------------------------------------------------------------------
  
  bd <- betadisper(
    as.dist(D_analysis),
    group = analysis_meta$Group,
    type = "median",
    bias.adjust = TRUE
  )
  
  set.seed(1)
  
  bd_perm <- permutest(
    bd,
    permutations = n_perm
  )
  
  print(bd_perm)
  
  write_permdisp(
    bd_perm,
    file.path(
      analysis_dir,
      "permdisp.csv"
    )
  )
  
  dispersion_summary <- tibble(
    Group = analysis_meta$Group,
    distance_to_median = bd$distances
  ) %>%
    group_by(Group) %>%
    summarise(
      n = n(),
      mean_distance_to_median = mean(distance_to_median),
      median_distance_to_median = median(distance_to_median),
      .groups = "drop"
    )
  
  print(dispersion_summary)
  
  write.csv(
    dispersion_summary,
    file.path(
      analysis_dir,
      "permdisp_group_summary.csv"
    ),
    row.names = FALSE
  )
  
  # ---------------------------------------------------------------------------
  # Equal-N repeated-resampling robustness check
  #
  # This addresses unequal total group size. It does NOT repair absent or
  # severely imbalanced Group x TimeBin cells; interpret together with the QC
  # crosstab above.
  #
  # For each replicate:
  #   - sample the same N from every Group
  #   - fit raw D ~ Group
  #   - fit sequential D ~ TimeBin + Group, with TimeBin first
  #   - retain Group R2, F, and permutation P from both models
  # ---------------------------------------------------------------------------
  
  balanced_results <- NULL
  balanced_summary <- NULL
  
  if (isTRUE(run_balanced)) {
    
    group_sizes <- table(analysis_meta$Group)
    n_per_group <- min(group_sizes)
    
    message(
      analysis_id,
      ": balanced resampling n=",
      n_per_group,
      " per group; reps=",
      n_balanced_reps,
      "."
    )
    
    balanced_list <- vector(
      "list",
      n_balanced_reps
    )
    
    set.seed(1)
    
    for (i in seq_len(n_balanced_reps)) {
      
      bal_ids <- analysis_meta %>%
        group_by(Group) %>%
        slice_sample(n = n_per_group) %>%
        ungroup() %>%
        pull(isolate_id)
      
      # Preserve exactly the same ID order in metadata and D.
      bal_meta <- analysis_meta[
        match(bal_ids, analysis_meta$isolate_id),
        ,
        drop = FALSE
      ] %>%
        mutate(
          Group = droplevels(Group),
          TimeBin = droplevels(TimeBin)
        )
      
      D_bal <- D[
        bal_ids,
        bal_ids,
        drop = FALSE
      ]
      
      stopifnot(
        identical(rownames(D_bal), bal_meta$isolate_id),
        identical(colnames(D_bal), bal_meta$isolate_id)
      )
      
      fit_raw <- tryCatch(
        adonis2(
          as.dist(D_bal) ~ Group,
          data = bal_meta,
          permutations = n_balanced_perm,
          by = "terms"
        ),
        error = function(e) NULL
      )
      
      fit_time <- NULL
      
      if (nlevels(bal_meta$TimeBin) >= 2L) {
        fit_time <- tryCatch(
          adonis2(
            as.dist(D_bal) ~ TimeBin + Group,
            data = bal_meta,
            permutations = n_balanced_perm,
            by = "terms"
          ),
          error = function(e) NULL
        )
      }
      
      raw_term <- get_adonis_term(
        fit_raw,
        "Group"
      )
      
      time_term <- get_adonis_term(
        fit_time,
        "Group"
      )
      
      balanced_list[[i]] <- tibble(
        replicate = i,
        n_per_group = n_per_group,
        raw_group_R2 = raw_term$R2,
        raw_group_F = raw_term$F,
        raw_group_p = raw_term$p,
        adjusted_group_R2 = time_term$R2,
        adjusted_group_F = time_term$F,
        adjusted_group_p = time_term$p
      )
    }
    
    balanced_results <- bind_rows(
      balanced_list
    )
    
    write.csv(
      balanced_results,
      file.path(
        analysis_dir,
        "balanced_resampling_replicates.csv"
      ),
      row.names = FALSE
    )
    
    balanced_summary <- bind_rows(
      summarize_balanced_metric(
        balanced_results$raw_group_R2,
        "raw_group_R2"
      ),
      summarize_balanced_metric(
        balanced_results$adjusted_group_R2,
        "adjusted_group_R2_after_TimeBin"
      ),
      summarize_balanced_metric(
        balanced_results$raw_group_F,
        "raw_group_F"
      ),
      summarize_balanced_metric(
        balanced_results$adjusted_group_F,
        "adjusted_group_F_after_TimeBin"
      )
    ) %>%
      mutate(
        analysis_id = analysis_id,
        role = role,
        n_per_group = n_per_group,
        n_reps_requested = n_balanced_reps,
        permutations_per_rep = n_balanced_perm,
        .before = 1
      )
    
    print(balanced_summary)
    
    write.csv(
      balanced_summary,
      file.path(
        analysis_dir,
        "balanced_resampling_summary.csv"
      ),
      row.names = FALSE
    )
  }
  
  list(
    analysis_id = analysis_id,
    role = role,
    note = note,
    metadata = analysis_meta,
    distance = D_analysis,
    group_counts = group_counts,
    group_time_counts = group_time_counts,
    time_coverage = time_coverage,
    permanova_raw = permanova_raw,
    permanova_time = permanova_time,
    permdisp = bd_perm,
    permdisp_object = bd,
    balanced_results = balanced_results,
    balanced_summary = balanced_summary
  )
}

################################################################################
# 8. Run configured categorical analyses
################################################################################

geographic_results <- list()

for (analysis_id in names(GEOGRAPHIC_ANALYSES)) {
  
  cfg <- GEOGRAPHIC_ANALYSES[[analysis_id]]
  
  required_cfg <- c(
    "group_col",
    "levels",
    "role",
    "run_balanced",
    "note"
  )
  
  if (!all(required_cfg %in% names(cfg))) {
    stop(
      "Analysis config '",
      analysis_id,
      "' is missing required fields: ",
      paste(
        setdiff(required_cfg, names(cfg)),
        collapse = ", "
      )
    )
  }
  
  if (!cfg$group_col %in% names(meta_primary)) {
    stop(
      "Configured geographic column not found in metadata: ",
      cfg$group_col
    )
  }
  
  geographic_results[[analysis_id]] <-
    run_geographic_analysis(
      analysis_id = analysis_id,
      group_col = cfg$group_col,
      include_levels = cfg$levels,
      role = cfg$role,
      note = cfg$note,
      run_balanced = cfg$run_balanced,
      meta = meta_primary,
      D = D,
      output_dir = OUTPUT_DIR,
      min_group_n = MIN_ISOLATES_PER_GROUP,
      min_cell_n = MIN_GROUP_TIME_CELL_DIAGNOSTIC,
      n_perm = N_PERM,
      n_balanced_reps = N_BALANCED_REPS,
      n_balanced_perm = N_BALANCED_PERM
    )
}

################################################################################
# 9. Mantel analysis
#
# Uses all phenotype-QC isolates with:
#   - valid county-centroid coordinates
#   - valid collection year
#   - optional State restriction from MANTEL_STATES
#
# This is intentionally independent of MIN_ISOLATES_PER_GROUP because that
# threshold is for categorical PERMANOVA/PERMDISP, not isolation-by-distance.
# County centroids mean isolates from the same county share coordinates; thus
# interpret this as county-scale geographic separation, not isolate-level GPS
# isolation-by-distance.
################################################################################

mantel_dir <- file.path(
  OUTPUT_DIR,
  "Mantel"
)

dir.create(
  mantel_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

mantel_meta <- meta_primary %>%
  filter(
    !is.na(lat),
    !is.na(lon),
    !is.na(Year)
  )

if (!is.null(MANTEL_STATES)) {
  mantel_meta <- mantel_meta %>%
    filter(
      State %in% MANTEL_STATES
    )
}

mantel_meta <- mantel_meta %>%
  arrange(isolate_id)

mantel_ids <- mantel_meta$isolate_id

stopifnot(
  length(mantel_ids) >= 3L,
  !anyDuplicated(mantel_ids),
  all(mantel_ids %in% rownames(D))
)

D_mantel <- D[
  mantel_ids,
  mantel_ids,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(D_mantel),
    mantel_meta$isolate_id
  ),
  identical(
    colnames(D_mantel),
    mantel_meta$isolate_id
  )
)

# QC for Mantel sample.
mantel_county_counts <- mantel_meta %>%
  count(
    State,
    County,
    sort = TRUE
  )

mantel_state_time_counts <- mantel_meta %>%
  mutate(
    TimeBin = factor(
      make_time_bin(
        Year,
        TIME_BIN_WIDTH
      )
    )
  ) %>%
  count(
    State,
    TimeBin,
    .drop = FALSE
  )

write.csv(
  mantel_county_counts,
  file.path(
    mantel_dir,
    "qc_mantel_county_counts.csv"
  ),
  row.names = FALSE
)

write.csv(
  mantel_state_time_counts,
  file.path(
    mantel_dir,
    "qc_mantel_state_x_time_counts.csv"
  ),
  row.names = FALSE
)

message(
  "\nMantel sample: ",
  nrow(mantel_meta),
  " isolates from ",
  n_distinct(
    interaction(
      mantel_meta$State,
      mantel_meta$County,
      drop = TRUE
    )
  ),
  " State/County combinations."
)

coords <- as.matrix(
  mantel_meta[, c("lon", "lat")]
)

geo_dist <- distm(
  coords,
  fun = distHaversine
) / 1000

rownames(geo_dist) <-
  colnames(geo_dist) <-
  mantel_ids

year_dist <- as.matrix(
  dist(
    mantel_meta$Year,
    method = "euclidean"
  )
)

rownames(year_dist) <-
  colnames(year_dist) <-
  mantel_ids

stopifnot(
  identical(
    rownames(geo_dist),
    rownames(D_mantel)
  ),
  identical(
    rownames(year_dist),
    rownames(D_mantel)
  )
)

set.seed(1)

mantel_raw <- mantel(
  as.dist(geo_dist),
  as.dist(D_mantel),
  method = "pearson",
  permutations = N_PERM
)

print(mantel_raw)

set.seed(1)

mantel_partial <- mantel.partial(
  as.dist(geo_dist),
  as.dist(D_mantel),
  as.dist(year_dist),
  method = "pearson",
  permutations = N_PERM
)

print(mantel_partial)

mantel_summary <- tibble(
  test = c(
    "mantel_raw",
    "mantel_partial_control_year"
  ),
  statistic_r = c(
    unname(mantel_raw$statistic),
    unname(mantel_partial$statistic)
  ),
  p_value = c(
    mantel_raw$signif,
    mantel_partial$signif
  ),
  n_isolates = nrow(mantel_meta),
  n_counties = n_distinct(
    interaction(
      mantel_meta$State,
      mantel_meta$County,
      drop = TRUE
    )
  ),
  n_permutations = N_PERM
)

print(mantel_summary)

write.csv(
  mantel_summary,
  file.path(
    mantel_dir,
    "mantel_results.csv"
  ),
  row.names = FALSE
)

message(
  "\nDone. Outputs written to: ",
  normalizePath(OUTPUT_DIR)
)
