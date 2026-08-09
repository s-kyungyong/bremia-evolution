################################################################################
# io_load_phenotype_matrix.R
#
# Single source of truth for loading and encoding the Bremia phenotype
# matrix, AND for computing phenotype (Gower-style) distance from it.
# Previously there were three independent derivations of the same
# ordinal-to-binary recode logic scattered across the pipeline -- a
# maintenance risk, since a fix applied to one path could silently be
# missed in the others. The same risk existed for distance itself: raw
# Gower distance was computed independently in the Monterey pipeline and
# the EU/USA v6 pipeline via daisy(..., type = list(ordratio = ...)), and
# the overlap-PENALIZED version existed only as a Monterey-specific
# add-on. All downstream analyses -- t-SNE, PERMDISP, lineage clustering,
# nearest-historical-distance searches, EU vs USA comparisons -- should
# now obtain BOTH the phenotype matrix and any distance matrix from this
# file.
#
# DISTANCE IMPLEMENTATION, REVISED: daisy(..., ordratio = ...) was
# dropped entirely (see below) after discovering it produces a SAMPLE-
# DEPENDENT distance -- the same isolate pair, same raw scores, gets a
# different Gower distance depending on which other isolates were passed
# into the same call. Mechanism (corrected from an earlier, less precise
# explanation): daisy() uses fixed integer codes for the five ordered
# states (this part was never the problem), but then divides each
# cultivar's contribution by the OBSERVED RANGE of that cultivar WITHIN
# THE SPECIFIC SUBSET SUPPLIED to daisy() -- not the true 0-4 range. If a
# subset happens not to include an isolate scored at the extreme "+"
# state for some cultivar, that cultivar's divisor shrinks below 4,
# inflating the apparent distance for isolates that do differ on it. This
# was confirmed directly: two independently-scoped daisy() calls (one
# over a Monterey-only isolate set, one over the full USA-wide set)
# disagreed on the identical isolate pair's distance.
#
# FIX: distance is now computed directly as a FIXED-SCALE ordinal
# distance -- d_ijk = |x_ik - x_jk| / 4 per cultivar, averaged over
# cultivars scored in BOTH isolates -- rather than via daisy(). This
# makes distance an intrinsic, sample-independent property of any two
# isolates' own scores: Monterey-only, USA-wide, EU+USA pooled, or any
# temporal subset now all agree on a given pair's distance, with no
# "must use the same isolate_ids" caveat required. This still respects
# the ordinal (not continuous-measurement) nature of the five states --
# it assigns fixed, equally-spaced scores to the five ORDERED assay
# categories, which is a different and much better-justified claim than
# treating the raw phenotype as a continuous biological quantity. Note
# this is a genuinely different statistical treatment than the ordinal
# RANK-BISERIAL correlation used for single-cultivar EU-vs-USA contrasts
# elsewhere in this pipeline -- aggregating many (~87) quasi-independent
# ordinal cultivars into one Gower distance is a different operation than
# comparing two groups on one ordinal variable, and averaging across that
# many items is a standard, defensible reason an aggregate score can
# behave near-interval even when each individual item is strictly
# ordinal. The two tools are answering different questions, not
# contradicting each other.
#
# CONFIRMED RAW COLUMN LAYOUT (source file, before make.names()):
#   Year listed, Unique ID, Initial ID, Code, Pathotype, Type, Cultivar,
#   <87 cultivar phenotype columns>,
#   Mating type, B1-associated groups, Collection Date, Provider,
#   Location, Region, County, State, Country, Continent
# i.e. 7 metadata columns before phenotypes, 87 phenotype columns, then 10
# trailing metadata columns -- matching pheno_cols' existing default of
# 8:94 exactly.
# make.names() (already applied to every column name below) converts
# spaces/hyphens to dots: "Year listed" -> "Year.listed", "Mating type" ->
# "Mating.type", "B1-associated groups" -> "B1.associated.groups", etc.
#
# meta's schema: isolate_id and region (derived USA/Europe) come first,
# then EVERY OTHER RAW COLUMN outside pheno_cols is carried through
# unchanged and dynamically -- EXCEPT Unique.ID, which is dropped from
# the passthrough since it's identical to isolate_id (previously both
# appeared, redundantly).
#
# MODULE DESIGN: pure functions only, no file I/O beyond load_phenotype_
# matrix()'s own input-file read. run_pipeline.R remains the only place
# that touches the cache/output filesystem, calling compute_gower_
# distance() below through run_step() for caching (expensive at EU/USA
# scale -- see PERFORMANCE NOTE in that function's docstring).
################################################################################

DEFAULT_SCORE_MAP <- c(
  "-"   = 0,
  "(-)" = 1,
  "%"   = 2,
  "(+)" = 3,
  "+"   = 4
)

EXPECTED_N_PHENO_COLS <- 87  # <-- VERIFY if the differential set changes

#' Load and encode the Bremia phenotype matrix
#'
#' @param input_file Path to the phenotype/metadata table (tab-delimited,
#'   one row per isolate).
#' @param encoding "ordinal" (five-state, coded 0-4; unrecognized states
#'   become NA) or "binary" (0 = avirulent, 1 = virulent; "%" and any
#'   unrecognized state become NA).
#' @param pheno_cols Integer column indices holding phenotype reactions.
#'   Validated against expected_n_pheno_cols below -- a silent column-
#'   shift (e.g. a new metadata column inserted before the cultivar
#'   block) would otherwise misinterpret one metadata column as phenotype
#'   and drop one real cultivar, with no error.
#' @param expected_n_pheno_cols Expected length of pheno_cols; mismatch
#'   is a hard stop(), not a warning, since this specific failure mode is
#'   silent and consequential.
#' @param score_map Named vector mapping raw state strings to 0-4 ordinal
#'   codes. Change this in exactly one place if a new state is added or an
#'   existing mapping needs to change -- both encodings derive from it.
#' @param max_invalid_state_rate Per-cultivar-column threshold: if more
#'   than this fraction of a single phenotype column's entries are
#'   unrecognized states, stop() rather than message() and convert to NA.
#'   A LOW rate scattered across many columns is ordinary data-entry
#'   noise (message() + NA, as before); a HIGH rate concentrated in ONE
#'   column is the signature of an entire non-phenotype column having
#'   been accidentally included in pheno_cols.
#' @param regions Character vector of region labels to retain (isolates
#'   outside these regions are dropped). Region is currently derived as
#'   "USA" if Country == "United States", else "Europe" if Continent ==
#'   "Europe", else NA.
#'
#' @return A list with:
#'   X        -- isolate x cultivar numeric matrix in the requested
#'                encoding, row order matches meta
#'   meta     -- data.frame: isolate_id, region (derived USA/Europe), then
#'                EVERY OTHER RAW METADATA COLUMN carried through unchanged
#'                EXCEPT Unique.ID (redundant with isolate_id, dropped).
#'                One row per retained isolate, rownames = isolate_id,
#'                same row order as X.
#'   encoding -- the encoding actually used ("ordinal" or "binary")
#'   score_map -- the score_map used, returned for provenance/logging
#'
#' @examples
#' \dontrun{
#'   ord <- load_phenotype_matrix("phenotype_metadata.txt", encoding = "ordinal")
#'   bin <- load_phenotype_matrix("phenotype_metadata.txt", encoding = "binary")
#'   # ord$X and bin$X have identical dimnames/row order; only encoding differs.
#' }
load_phenotype_matrix <- function(
  input_file,
  encoding = c("ordinal", "binary"),
  pheno_cols = 8:94,
  expected_n_pheno_cols = EXPECTED_N_PHENO_COLS,
  score_map = DEFAULT_SCORE_MAP,
  max_invalid_state_rate = 0.10,
  regions = c("Europe", "USA")
) {
  encoding <- match.arg(encoding)

  if (!file.exists(input_file)) {
    stop("Input file does not exist: ", input_file)
  }

  if (length(pheno_cols) != expected_n_pheno_cols) {
    stop(
      "pheno_cols has length ", length(pheno_cols), ", expected exactly ",
      expected_n_pheno_cols, ". This usually means the source file's column ",
      "layout shifted (e.g. a metadata column inserted before the cultivar ",
      "block) -- update pheno_cols/expected_n_pheno_cols only after ",
      "confirming the new layout directly, not by silently adjusting this ",
      "check."
    )
  }

  dat <- read.delim(
    input_file,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
  names(dat) <- make.names(names(dat), unique = TRUE)

  required_columns <- c("Unique.ID", "Country", "Continent")
  missing_columns <- setdiff(required_columns, names(dat))
  if (length(missing_columns) > 0) {
    stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
  }

  if (max(pheno_cols) > ncol(dat)) {
    stop(
      "pheno_cols extends beyond the input table: maximum requested ",
      "column ", max(pheno_cols), ", but the table contains ", ncol(dat),
      " columns."
    )
  }

  if (anyDuplicated(dat$Unique.ID)) {
    stop("Unique.ID contains duplicated values.")
  }
  if (anyNA(dat$Unique.ID) || any(dat$Unique.ID == "")) {
    stop("Unique.ID contains missing or empty values.")
  }

  region <- ifelse(
    dat$Country == "United States",
    "USA",
    ifelse(dat$Continent == "Europe", "Europe", NA_character_)
  )

  pheno_raw <- as.matrix(dat[, pheno_cols, drop = FALSE])
  rownames(pheno_raw) <- dat$Unique.ID

  # Per-column invalid-state check, BEFORE converting anything to NA --
  # distinguishes ordinary scattered typos (message, proceed) from an
  # entire misplaced non-phenotype column (stop). A single column with a
  # high invalid rate is the signature of a column-shift error; a low
  # rate spread across many columns is not.
  invalid_mask <- matrix(
    !(as.character(pheno_raw) %in% names(score_map)) & !is.na(pheno_raw) & pheno_raw != "",
    nrow = nrow(pheno_raw), ncol = ncol(pheno_raw), dimnames = dimnames(pheno_raw)
  )
  invalid_rate_by_col <- colMeans(invalid_mask)
  bad_cols <- names(invalid_rate_by_col)[invalid_rate_by_col > max_invalid_state_rate]
  if (length(bad_cols) > 0) {
    stop(
      "Column(s) with an unexpectedly high rate of unrecognized phenotype ",
      "states (>", max_invalid_state_rate * 100, "%): ", paste(bad_cols, collapse = ", "),
      ". This is the signature of a column-shift error (e.g. a non-phenotype ",
      "column landed inside pheno_cols) rather than ordinary data-entry noise ",
      "-- check the source file's column layout before proceeding."
    )
  }

  observed_states <- sort(unique(as.character(pheno_raw)))
  observed_states <- observed_states[
    !is.na(observed_states) & observed_states != ""
  ]
  invalid_states <- setdiff(observed_states, names(score_map))
  if (length(invalid_states) > 0) {
    message(
      "load_phenotype_matrix: unrecognized phenotype states converted to ",
      "NA: ", paste(invalid_states, collapse = ", ")
    )
  }
  pheno_raw[!pheno_raw %in% names(score_map)] <- NA_character_

  X_numeric <- matrix(
    score_map[as.character(pheno_raw)],
    nrow = nrow(pheno_raw),
    ncol = ncol(pheno_raw),
    dimnames = dimnames(pheno_raw)
  )
  storage.mode(X_numeric) <- "numeric"

  keep_region <- region %in% regions

  X_ordinal <- X_numeric[keep_region, , drop = FALSE]

  # Carry forward EVERY column outside pheno_cols, unchanged, EXCEPT
  # Unique.ID (redundant with isolate_id below -- previously both
  # appeared in meta).
  meta_col_idx <- setdiff(seq_len(ncol(dat)), pheno_cols)
  meta_col_idx <- meta_col_idx[names(dat)[meta_col_idx] != "Unique.ID"]
  meta_extra <- dat[keep_region, meta_col_idx, drop = FALSE]

  meta <- data.frame(
    isolate_id = dat$Unique.ID[keep_region],
    region = factor(region[keep_region], levels = regions),
    stringsAsFactors = FALSE,
    row.names = dat$Unique.ID[keep_region]
  )
  meta <- cbind(meta, meta_extra)

  if (encoding == "ordinal") {
    X <- X_ordinal
  } else {
    # Binary: avirulent (codes 0,1) -> 0; virulent (codes 3,4) -> 1;
    # "%" (code 2) and any unrecognized/missing state -> NA.
    X <- matrix(
      NA_real_,
      nrow = nrow(X_ordinal),
      ncol = ncol(X_ordinal),
      dimnames = dimnames(X_ordinal)
    )
    X[X_ordinal %in% c(0, 1)] <- 0
    X[X_ordinal %in% c(3, 4)] <- 1
  }

  message(
    "load_phenotype_matrix: ", nrow(X), " isolates x ", ncol(X),
    " cultivars loaded (encoding = '", encoding, "'); regions retained: ",
    paste(regions, collapse = ", "), " (",
    paste(
      vapply(
        regions,
        function(r) paste0(r, "=", sum(meta$region == r)),
        character(1)
      ),
      collapse = ", "
    ),
    ")"
  )
  message(
    "load_phenotype_matrix: meta columns available: ",
    paste(names(meta), collapse = ", ")
  )

  list(
    X = X,
    meta = meta,
    encoding = encoding,
    score_map = score_map
  )
}

################################################################################
# Phenotype (Gower-style) distance -- fixed-scale, sample-independent
################################################################################

#' Compute pairwise phenotype distance for a given isolate set.
#'
#' d_ijk = |x_ik - x_jk| / 4 for cultivar k, scored on the FIXED 0-4 scale
#' (not the observed range within whatever subset is passed in). D_ij is
#' the mean of d_ijk over cultivars scored in BOTH isolates i and j. This
#' is an intrinsic, sample-independent property of any two isolates: a
#' Monterey-only call and a USA-wide call now agree on the distance for
#' any pair present in both, unlike the earlier daisy(...,
#' ordratio = ...) implementation (see header).
#'
#' PERFORMANCE NOTE: loops over cultivars (~87), not isolate pairs, using
#' a vectorized outer-difference per cultivar -- substantially faster
#' than daisy() at EU/USA scale. Memory is still O(n^2) for the distance
#' matrix itself: at n ~ 10,500 isolates, one such matrix is ~0.9 GB;
#' the penalized method briefly holds D_raw, D_adj, and overlap_counts
#' simultaneously (~2.5-3 GB). Manageable but not casual -- avoid holding
#' multiple large isolate sets' distance matrices in memory at once if
#' this becomes a practical constraint.
#'
#' @param X Isolate x cultivar ordinal matrix (0-4), e.g. the $X returned
#'   by load_phenotype_matrix(..., encoding = "ordinal").
#' @param isolate_ids Which rows of X to include.
#' @param method "raw" (default) or "penalized".
#' @param min_overlap Minimum shared cultivars for a pair to receive a
#'   distance at all (both methods) -- pairs below this get NA rather
#'   than a distance built on too little data to mean anything.
#' @param reference_min_overlap ("penalized" only) minimum shared
#'   cultivars for a pair to contribute to the reference (population-
#'   typical) distance used for shrinkage -- should be comfortably above
#'   min_overlap so the reference itself isn't contaminated by the same
#'   thin-overlap noise it's meant to correct for.
#' @param shrinkage_k ("penalized" only) pseudo-count controlling
#'   shrinkage strength: adjusted = (n*raw + k*reference) / (n + k). NOT
#'   validated against ground truth -- treat as a SENSITIVITY ANALYSIS
#'   against the raw distance, not a primary replacement for it. Also
#'   note reference_distance depends on which population is passed in --
#'   a pooled EU+USA reference could partly reflect the EU-USA difference
#'   itself; compute region-specific references separately if that's a
#'   concern for a specific comparison.
#' @return If method == "raw": the plain distance matrix. If method ==
#'   "penalized": list(D_raw, D_adj, overlap_counts, reference_distance).
compute_gower_distance <- function(
    X, isolate_ids, method = c("raw", "penalized"),
    min_overlap = 10, reference_min_overlap = 30, shrinkage_k = 10
) {
  method <- match.arg(method)
  Xs <- X[isolate_ids, , drop = FALSE]
  n <- nrow(Xs)
  p <- ncol(Xs)

  total_diff <- matrix(0, n, n, dimnames = list(rownames(Xs), rownames(Xs)))
  total_count <- matrix(0L, n, n, dimnames = list(rownames(Xs), rownames(Xs)))

  for (k in seq_len(p)) {
    xk <- Xs[, k]
    valid <- !is.na(xk)
    if (sum(valid) < 2) next
    idx <- which(valid)
    diff_k <- abs(outer(xk[valid], xk[valid], "-")) / 4
    total_diff[idx, idx] <- total_diff[idx, idx] + diff_k
    total_count[idx, idx] <- total_count[idx, idx] + 1L
  }

  D <- total_diff / total_count
  diag(D) <- 0
  D[total_count < min_overlap] <- NA_real_

  if (method == "raw") {
    return(D)
  }

  upper <- upper.tri(D)
  ref_valid <- upper & (total_count >= reference_min_overlap) & !is.na(D)
  reference_distance <- median(D[ref_valid], na.rm = TRUE)
  if (is.na(reference_distance)) {
    stop(
      "compute_gower_distance: no pairs meet reference_min_overlap = ",
      reference_min_overlap, " for this isolate subset -- lower it, or ",
      "check total_count's distribution first."
    )
  }

  D_adj <- (total_count * D + shrinkage_k * reference_distance) / (total_count + shrinkage_k)
  diag(D_adj) <- 0

  list(D_raw = D, D_adj = D_adj, overlap_counts = total_count, reference_distance = reference_distance)
}
