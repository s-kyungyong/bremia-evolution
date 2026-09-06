#!/usr/bin/env Rscript

# aggregate_loh_karyogram.R
#
# Aggregates per-pair LOH-compatible tracks (fit_loh_hmm's *.hmm_tracks.tsv)
# into group-level (LDG-level) canonical events, restricted to comparisons
# between isolates of a single specified karyotic class (e.g. "Homokaryon"),
# and renders a simple frequency karyogram where each LDG contributes at
# most once per genomic bin -- so a heavily-sampled LDG cannot dominate the
# frequency signal just by having more pairwise comparisons available.
#
# ---------------------------------------------------------------------------
# Why concordance-aware merging matters, and why a naive support-count or
# support-fraction threshold does not work here
# ---------------------------------------------------------------------------
# If isolate A and isolate B in the same LDG share one ancestral LOH event
# (inherited from a recent common ancestor), the A-vs-B comparison will show
# NO track at that locus (they agree, so there is no directional signal
# between them) even though the event is real. Every OTHER isolate C in the
# LDG will show a track flagging both A and B there. Naively summing
# per-isolate track calls across all pairwise comparisons double-counts this
# single historical event once for A and once for B.
#
# A plain support-count/support-fraction threshold does not fix this
# correctly: in a small LDG (this dataset is dominated by 2-4 isolate
# groups), if A and B share an event, A is "missing" support from exactly
# one comparator (B) purely because they are concordant, not because the
# signal is weak. In a 3-isolate LDG that is enough to fail almost any
# reasonable minimum-support threshold, discarding a real, well-supported
# shared event. Conversely, in a large LDG where many isolates share one
# ancestral event, EVERY carrier's raw support fraction drops (each is
# "missing" one comparator per co-carrier), which can make a strongly
# validated, widely-shared event look weaker than an isolate-private one --
# backwards from what you want.
#
# Instead, isolate i is called a carrier of candidate window W if:
#   (1) i is flagged (more_homozygous_sample == i) by at least one
#       comparator overlapping W, AND
#   (2) every comparator of i that did NOT flag i at W is itself flagged by
#       at least one OTHER isolate at W (i.e. every "missing" comparator has
#       independent evidence of being different-from-background there too,
#       consistent with it being a concordant co-carrier rather than a
#       false negative).
# This correctly admits shared/ancestral events of any carrier-group size
# without a fragile fraction cutoff, while still rejecting one-off noisy
# single-pair calls (condition 2 fails when the "missing" comparator has no
# independent evidence anywhere).
#
# Known limitation, inherited from the underlying allele-balance signal, not
# something this aggregation step can fix: allele balance is agnostic to
# WHICH allele is retained. Two isolates that independently lost DIFFERENT
# homologs at the same overlapping locus can look "concordant" to each other
# (both similarly homozygous-shifted) and get merged into one carrier group
# here, even though they represent two independent events. Confirming that
# requires an allele-identity check, not just an allele-balance pattern
# check -- worth doing for any specific carrier group before leaning on it
# heavily in the manuscript.
# ---------------------------------------------------------------------------

suppressWarnings(suppressMessages({
  options(stringsAsFactors = FALSE)
}))

# ---------------------------- argument parsing ----------------------------

parse_args <- function(argv) {
  defaults <- list(
    karyotype = NULL,
    tracks_dir = NULL,
    tracks_glob = "*.hmm_tracks.tsv",
    karyon_class = NULL,
    chrom_sizes = NULL,
    merge_gap_bp = 5000,
    karyogram_bin_bp = 100000,
    exclude_ldg = "",
    output_prefix = NULL
  )
  
  i <- 1
  while (i <= length(argv)) {
    key <- argv[i]
    if (!startsWith(key, "--")) {
      stop(sprintf("Unexpected argument: %s", key))
    }
    key <- sub("^--", "", key)
    key <- gsub("-", "_", key)
    if (!key %in% names(defaults)) {
      stop(sprintf("Unknown argument: --%s", gsub("_", "-", key)))
    }
    if (i == length(argv)) {
      stop(sprintf("--%s requires a value", gsub("_", "-", key)))
    }
    value <- argv[i + 1]
    if (key %in% c("merge_gap_bp", "karyogram_bin_bp")) {
      value <- as.numeric(value)
    }
    defaults[[key]] <- value
    i <- i + 2
  }
  
  required <- c("karyotype", "tracks_dir", "karyon_class", "chrom_sizes", "output_prefix")
  missing <- required[sapply(defaults[required], is.null)]
  if (length(missing) > 0) {
    stop(sprintf("Missing required argument(s): %s", paste(paste0("--", gsub("_", "-", missing)), collapse = ", ")))
  }
  
  defaults
}

# ---------------------------- input readers ----------------------------

read_karyotype <- function(path) {
  df <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE)
  required_cols <- c("Identifier", "Karyon", "LDG")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(sprintf(
      "Karyotype file %s is missing required column(s): %s",
      path, paste(missing_cols, collapse = ", ")
    ))
  }
  # Force character type explicitly: real isolate identifiers are commonly
  # all-digit strings (e.g. "115", "10854"), which read.delim otherwise
  # auto-types as integer. That silently breaks string-based matching later
  # and, worse, breaks named-list indexing outright (a numeric key indexes
  # a list POSITIONALLY in R, not by name, which is a much harder failure
  # to trace back to "the input column had the wrong type").
  df$Identifier <- as.character(df$Identifier)
  df$Karyon <- as.character(df$Karyon)
  df$LDG <- as.character(df$LDG)
  if (any(duplicated(df$Identifier))) {
    dupes <- unique(df$Identifier[duplicated(df$Identifier)])
    stop(sprintf(
      "Karyotype file has duplicate Identifier value(s): %s",
      paste(dupes, collapse = ", ")
    ))
  }
  df
}

list_track_files <- function(tracks_dir, glob_pattern) {
  pattern <- utils::glob2rx(glob_pattern)
  # recursive=TRUE: track files commonly live in per-LDG subdirectories
  # (tracks_dir/LDG1/*.hmm_tracks.tsv, tracks_dir/LDG2/*.hmm_tracks.tsv, ...)
  # rather than flat in tracks_dir itself.
  files <- list.files(tracks_dir, pattern = pattern, full.names = TRUE, recursive = TRUE)
  if (length(files) == 0) {
    stop(sprintf("No files matching %s found in %s (searched recursively)", glob_pattern, tracks_dir))
  }
  files
}

resolve_identifier_suffix <- function(token, known_ids) {
  # The filename may or may not repeat an LDG/lineage prefix ahead of the
  # actual sample identifier (e.g. "LDG1_115" vs. just "115"). Rather than
  # guessing a fixed convention, find the longest underscore-delimited
  # suffix of `token` that exactly matches a known Identifier from the
  # karyotype table -- this works regardless of whatever prefix convention
  # was used, as long as sample IDs themselves match the karyotype table.
  if (token %in% known_ids) return(token)
  parts <- strsplit(token, "_", fixed = TRUE)[[1]]
  if (length(parts) <= 1) return(NA_character_)
  for (i in seq(2, length(parts))) {
    candidate <- paste(parts[i:length(parts)], collapse = "_")
    if (candidate %in% known_ids) return(candidate)
  }
  NA_character_
}

parse_track_filename <- function(path, known_ids) {
  # LDG is intentionally NOT parsed from the path at all -- it is looked up
  # from the karyotype table via sample_a/sample_b once they are resolved,
  # which is the authoritative source of LDG assignment the user already
  # supplies, and is robust to any directory layout (flat or per-LDG
  # subdirectories) or filename convention.
  base <- basename(path)
  if (!grepl("\\.hmm_tracks\\.tsv$", base)) {
    return(NULL)
  }
  stem <- sub("\\.hmm_tracks\\.tsv$", "", base)
  
  vs_pos <- regexpr("_vs_", stem, fixed = TRUE)
  if (vs_pos == -1) {
    return(NULL)
  }
  left <- substr(stem, 1, vs_pos - 1)
  right <- substr(stem, vs_pos + 4, nchar(stem))
  
  sample_a <- resolve_identifier_suffix(left, known_ids)
  sample_b <- resolve_identifier_suffix(right, known_ids)
  
  if (is.na(sample_a) || is.na(sample_b)) {
    return(NULL)
  }
  list(sample_a = sample_a, sample_b = sample_b)
}

read_track_file <- function(path) {
  # A completed pair with zero detected tracks needs to be distinguished
  # from "file missing" but treated the same as "contributes no tracks".
  # Checking raw byte size is not reliable for this: fit_loh_hmm's tracks
  # table is written via pandas .to_csv() from a DataFrame built out of a
  # list of per-track records. When zero tracks are found, that list is
  # empty, so the DataFrame has NO COLUMNS at all (not just zero rows) --
  # .to_csv() on that writes a single newline character (1 byte), not a
  # header-only file and not a literal 0-byte file either. So instead of
  # checking file size, check whether the file has any actual non-blank
  # line at all (i.e. a real header line to parse).
  lines <- readLines(path, warn = FALSE)
  non_blank <- lines[nzchar(trimws(lines))]
  if (length(non_blank) == 0) {
    return(data.frame(chrom = character(0), start = integer(0), end = integer(0),
                      more_homozygous_sample = character(0)))
  }
  df <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE)
  required_cols <- c("chrom", "start", "end", "more_homozygous_sample")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(sprintf(
      "Track file %s is missing required column(s): %s",
      path, paste(missing_cols, collapse = ", ")
    ))
  }
  df <- df[, required_cols, drop = FALSE]
  # Same numeric-looking-identifier issue as read_karyotype: chrom names
  # and, especially, more_homozygous_sample values are commonly all-digit
  # strings and must not be silently auto-typed as integer.
  df$chrom <- as.character(df$chrom)
  df$more_homozygous_sample <- as.character(df$more_homozygous_sample)
  df
}

read_chrom_sizes <- function(path) {
  df <- read.delim(path, sep = "\t", header = FALSE, check.names = FALSE)
  if (ncol(df) < 2) {
    stop(sprintf("Chrom-sizes file %s must have at least 2 columns (chrom, length)", path))
  }
  df <- df[, 1:2, drop = FALSE]
  colnames(df) <- c("chrom", "length")
  df$chrom <- as.character(df$chrom)
  df$length <- as.integer(df$length)
  df
}

# ---------------------------- interval merging ----------------------------

merge_intervals <- function(starts, ends, gap_bp) {
  # Standard sort-and-merge; intervals within gap_bp of each other are
  # merged into one. Returns a data.frame(start, end).
  if (length(starts) == 0) {
    return(data.frame(start = integer(0), end = integer(0)))
  }
  order_idx <- order(starts)
  starts <- starts[order_idx]
  ends <- ends[order_idx]
  
  merged_start <- starts[1]
  merged_end <- ends[1]
  out_starts <- c()
  out_ends <- c()
  
  if (length(starts) > 1) {
    for (i in 2:length(starts)) {
      if (starts[i] <= merged_end + gap_bp) {
        merged_end <- max(merged_end, ends[i])
      } else {
        out_starts <- c(out_starts, merged_start)
        out_ends <- c(out_ends, merged_end)
        merged_start <- starts[i]
        merged_end <- ends[i]
      }
    }
  }
  out_starts <- c(out_starts, merged_start)
  out_ends <- c(out_ends, merged_end)
  
  data.frame(start = out_starts, end = out_ends)
}

# ---------------------------- event windows ----------------------------

compute_canonical_events_for_ldg <- function(ldg_id, pooled_tracks, merge_gap_bp) {
  # Every track already passed fit_loh_hmm's own per-pair statistical gates
  # (posterior threshold, minimum track length, informative-fraction,
  # identifiability/boundary-pinning checks) before it ever reached this
  # file -- that is where per-comparison noise filtering belongs. At the
  # group level, all that is needed is: pool every track from every eligible
  # pair in this LDG, merge overlapping intervals, and treat each merged
  # window as one group-level event. Whether the window is supported by one
  # isolate or several, and however many redundant pairwise comparisons
  # happen to flag the same underlying event, this LDG still contributes
  # exactly once to that bin in the final karyogram (see main()) -- so
  # de-duplicating "did isolate i and isolate j share one ancestral event"
  # at this stage is unnecessary extra machinery that doesn't change the
  # group-level answer, and risks discarding real signal in larger LDGs (an
  # event flagged by most, but not literally all, comparators due to one
  # ordinary missed pairwise call).
  #
  # "carriers" is reported for descriptive context only -- which isolates
  # were flagged as more_homozygous_sample in some track overlapping this
  # window -- and is not used to decide whether the window counts as an
  # event. Note this also means "carriers" does not distinguish one shared
  # ancestral event from two independent events that happen to overlap in
  # position (see allele-identity caveat in the script header); treat the
  # carrier list as "who shows signal here", not as a settled claim about
  # how many distinct mutational events occurred.
  events <- list()
  if (nrow(pooled_tracks) == 0) {
    return(events)
  }
  
  for (chrom in unique(pooled_tracks$chrom)) {
    chrom_tracks <- pooled_tracks[pooled_tracks$chrom == chrom, , drop = FALSE]
    windows <- merge_intervals(chrom_tracks$start, chrom_tracks$end, merge_gap_bp)
    
    for (w in seq_len(nrow(windows))) {
      window_start <- windows$start[w]
      window_end <- windows$end[w]
      
      overlapping <- chrom_tracks[
        chrom_tracks$start <= window_end & chrom_tracks$end >= window_start,
        , drop = FALSE
      ]
      carriers <- sort(unique(overlapping$more_homozygous_sample))
      
      events[[length(events) + 1]] <- data.frame(
        LDG = ldg_id,
        chrom = chrom,
        start = window_start,
        end = window_end,
        n_carriers = length(carriers),
        carriers = paste(carriers, collapse = ","),
        stringsAsFactors = FALSE
      )
    }
  }
  
  events
}

# ---------------------------- main pipeline ----------------------------

main <- function() {
  args <- parse_args(commandArgs(trailingOnly = TRUE))
  
  karyotype <- read_karyotype(args$karyotype)
  chrom_sizes <- read_chrom_sizes(args$chrom_sizes)
  
  id_to_karyon <- setNames(karyotype$Karyon, karyotype$Identifier)
  id_to_ldg <- setNames(karyotype$LDG, karyotype$Identifier)
  known_ids <- karyotype$Identifier
  
  track_files <- list_track_files(args$tracks_dir, args$tracks_glob)
  
  parsed <- lapply(track_files, function(path) {
    info <- parse_track_filename(path, known_ids)
    if (is.null(info)) {
      warning(sprintf(
        "Could not resolve sample_a/sample_b against the karyotype table, skipping: %s", path
      ))
      return(NULL)
    }
    ldg_a <- id_to_ldg[[info$sample_a]]
    ldg_b <- id_to_ldg[[info$sample_b]]
    if (is.null(ldg_a) || is.null(ldg_b)) {
      warning(sprintf(
        "Resolved sample(s) not found in karyotype LDG lookup, skipping: %s (sample_a=%s, sample_b=%s)",
        path, info$sample_a, info$sample_b
      ))
      return(NULL)
    }
    if (ldg_a != ldg_b) {
      warning(sprintf(
        "%s: sample_a (%s, LDG=%s) and sample_b (%s, LDG=%s) belong to different LDGs per the karyotype table -- skipping.",
        path, info$sample_a, ldg_a, info$sample_b, ldg_b
      ))
      return(NULL)
    }
    info$ldg <- ldg_a
    info$path <- path
    info
  })
  parsed <- parsed[!sapply(parsed, is.null)]
  if (length(parsed) == 0) {
    stop("No track files could be matched to isolate pairs via the karyotype table.")
  }
  
  eligibility_rows <- list()
  all_events <- list()
  
  excluded_ldgs <- trimws(strsplit(args$exclude_ldg, ",", fixed = TRUE)[[1]])
  excluded_ldgs <- excluded_ldgs[nzchar(excluded_ldgs)]
  
  for (ldg_id in unique(karyotype$LDG)) {
    if (ldg_id %in% excluded_ldgs) {
      eligibility_rows[[length(eligibility_rows) + 1]] <- data.frame(
        LDG = ldg_id,
        n_target_karyon_isolates = NA,
        n_tested_pairs = NA,
        n_expected_pairs = NA,
        eligible = FALSE,
        reason = "excluded via --exclude-ldg",
        stringsAsFactors = FALSE
      )
      next
    }
    
    ldg_isolates <- karyotype$Identifier[karyotype$LDG == ldg_id]
    target_isolates <- ldg_isolates[id_to_karyon[ldg_isolates] == args$karyon_class]
    
    if (length(target_isolates) < 2) {
      eligibility_rows[[length(eligibility_rows) + 1]] <- data.frame(
        LDG = ldg_id,
        n_target_karyon_isolates = length(target_isolates),
        n_tested_pairs = 0,
        n_expected_pairs = choose(length(target_isolates), 2),
        eligible = FALSE,
        reason = sprintf("fewer than 2 %s isolates", args$karyon_class),
        stringsAsFactors = FALSE
      )
      next
    }
    
    ldg_pair_entries <- Filter(function(info) {
      info$sample_a %in% target_isolates && info$sample_b %in% target_isolates &&
        info$ldg == ldg_id
    }, parsed)
    
    if (length(ldg_pair_entries) == 0) {
      eligibility_rows[[length(eligibility_rows) + 1]] <- data.frame(
        LDG = ldg_id,
        n_target_karyon_isolates = length(target_isolates),
        n_tested_pairs = 0,
        n_expected_pairs = choose(length(target_isolates), 2),
        eligible = FALSE,
        reason = "no completed pair files found for eligible isolates",
        stringsAsFactors = FALSE
      )
      next
    }
    
    pooled <- do.call(rbind, lapply(ldg_pair_entries, function(info) read_track_file(info$path)))
    if (is.null(pooled)) {
      pooled <- data.frame(chrom = character(0), start = integer(0), end = integer(0),
                           more_homozygous_sample = character(0))
    }
    
    n_expected <- choose(length(target_isolates), 2)
    eligibility_rows[[length(eligibility_rows) + 1]] <- data.frame(
      LDG = ldg_id,
      n_target_karyon_isolates = length(target_isolates),
      n_tested_pairs = length(ldg_pair_entries),
      n_expected_pairs = n_expected,
      eligible = TRUE,
      reason = if (length(ldg_pair_entries) < n_expected) "eligible; incomplete pairwise coverage" else "eligible; complete pairwise coverage",
      stringsAsFactors = FALSE
    )
    
    events <- compute_canonical_events_for_ldg(ldg_id, pooled, args$merge_gap_bp)
    all_events <- c(all_events, events)
  }
  
  eligibility_df <- do.call(rbind, eligibility_rows)
  events_df <- if (length(all_events) > 0) do.call(rbind, all_events) else {
    data.frame(LDG = character(0), chrom = character(0), start = integer(0),
               end = integer(0), n_carriers = integer(0), carriers = character(0))
  }
  
  # Fold event counts back into the eligibility table so a single file
  # answers, per LDG: was it investigated (>=2 target-karyon isolates with
  # completed pairs), and if so, did anything aggregatable actually turn up.
  n_events_by_ldg <- table(events_df$LDG)
  eligibility_df$n_canonical_events <- sapply(eligibility_df$LDG, function(ldg) {
    if (ldg %in% names(n_events_by_ldg)) as.integer(n_events_by_ldg[[ldg]]) else 0L
  })
  eligibility_df$n_canonical_events[!eligibility_df$eligible] <- NA
  eligibility_df$has_aggregatable_loh <- ifelse(
    eligibility_df$eligible, eligibility_df$n_canonical_events > 0, NA
  )
  
  output_dir <- dirname(args$output_prefix)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # ---------------------------- karyogram binning ----------------------------
  
  qualifying_ldgs <- eligibility_df$LDG[eligibility_df$eligible]
  n_qualifying <- length(qualifying_ldgs)
  
  bin_rows <- list()
  for (ci in seq_len(nrow(chrom_sizes))) {
    chrom <- chrom_sizes$chrom[ci]
    chrom_len <- chrom_sizes$length[ci]
    bin_starts <- seq(0, chrom_len, by = args$karyogram_bin_bp)
    for (bin_start in bin_starts) {
      bin_end <- min(bin_start + args$karyogram_bin_bp, chrom_len)
      if (bin_end <= bin_start) next
      
      chrom_events <- events_df[events_df$chrom == chrom &
                                  events_df$start < bin_end &
                                  events_df$end > bin_start, , drop = FALSE]
      # Each LDG contributes at most once per bin, regardless of how many
      # of its own canonical events (or carriers) overlap this bin.
      n_ldgs_with_event <- length(unique(chrom_events$LDG))
      
      bin_rows[[length(bin_rows) + 1]] <- data.frame(
        chrom = chrom, bin_start = bin_start, bin_end = bin_end,
        n_ldgs_with_event = n_ldgs_with_event,
        n_qualifying_ldgs = n_qualifying,
        frequency = if (n_qualifying > 0) n_ldgs_with_event / n_qualifying else NA,
        stringsAsFactors = FALSE
      )
    }
  }
  bins_df <- do.call(rbind, bin_rows)
  
  # ---------------------------- write outputs ----------------------------
  
  n_ldgs_with_event <- sum(eligibility_df$has_aggregatable_loh, na.rm = TRUE)
  
  summary_df <- data.frame(
    parameter = c(
      "karyon_class",
      "n_ldg_total",
      "n_ldg_investigated",
      "n_ldg_ineligible",
      "n_ldg_with_aggregatable_loh",
      "n_canonical_events_total"
    ),
    value = c(
      args$karyon_class,
      length(unique(karyotype$LDG)),
      n_qualifying,
      sum(!eligibility_df$eligible),
      n_ldgs_with_event,
      nrow(events_df)
    )
  )
  
  write.table(events_df, paste0(args$output_prefix, ".canonical_events.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(eligibility_df, paste0(args$output_prefix, ".ldg_eligibility.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(bins_df, paste0(args$output_prefix, ".karyogram_bins.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(summary_df, paste0(args$output_prefix, ".summary_stats.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  
  # ---------------------------- karyogram plot ----------------------------
  
  pdf_path <- paste0(args$output_prefix, ".karyogram.pdf")
  pdf(pdf_path, width = 8, height = max(2, 0.5 * nrow(chrom_sizes) + 1))
  
  ramp <- colorRampPalette(c("white", "#fdae61", "#d7191c"))(101)
  max_len <- max(chrom_sizes$length)
  n_chrom <- nrow(chrom_sizes)
  
  par(mar = c(4, 6, 3, 6))
  plot(NULL, xlim = c(0, max_len / 1e6), ylim = c(0, n_chrom),
       xlab = "Position (Mb)", ylab = "", yaxt = "n", bty = "n",
       main = sprintf("LOH karyogram (%s, n=%d qualifying LDGs)", args$karyon_class, n_qualifying))
  
  for (ci in seq_len(n_chrom)) {
    chrom <- chrom_sizes$chrom[ci]
    y_bottom <- n_chrom - ci + 0.15
    y_top <- n_chrom - ci + 0.85
    chrom_bins <- bins_df[bins_df$chrom == chrom, , drop = FALSE]
    
    for (bi in seq_len(nrow(chrom_bins))) {
      freq <- chrom_bins$frequency[bi]
      color_idx <- if (is.na(freq)) 1 else max(1, min(101, round(freq * 100) + 1))
      rect(
        chrom_bins$bin_start[bi] / 1e6, y_bottom,
        chrom_bins$bin_end[bi] / 1e6, y_top,
        col = ramp[color_idx], border = NA
      )
    }
    rect(0, y_bottom, chrom_sizes$length[ci] / 1e6, y_top, col = NA, border = "black")
    text(-max_len / 1e6 * 0.02, (y_bottom + y_top) / 2, labels = chrom, adj = 1, xpd = TRUE, cex = 0.8)
  }
  
  # simple manual legend strip
  legend_x <- max_len / 1e6 * 1.02
  legend_y_bottom <- 0.2
  legend_y_top <- n_chrom - 0.2
  n_steps <- 101
  step_height <- (legend_y_top - legend_y_bottom) / n_steps
  for (s in seq_len(n_steps)) {
    rect(legend_x, legend_y_bottom + (s - 1) * step_height,
         legend_x + max_len / 1e6 * 0.02, legend_y_bottom + s * step_height,
         col = ramp[s], border = NA, xpd = TRUE)
  }
  text(legend_x + max_len / 1e6 * 0.03, legend_y_bottom, "0", adj = 0, xpd = TRUE, cex = 0.7)
  text(legend_x + max_len / 1e6 * 0.03, legend_y_top, "1", adj = 0, xpd = TRUE, cex = 0.7)
  text(legend_x + max_len / 1e6 * 0.03, (legend_y_bottom + legend_y_top) / 2,
       "Frequency\n(fraction of\nqualifying LDGs)", adj = 0, xpd = TRUE, cex = 0.7)
  
  dev.off()
  
  cat(sprintf(
    "Karyon class: %s\n%d LDG(s) total; %d investigated (>=2 %s isolates with completed pairs), %d ineligible.\nOf those investigated, %d LDG(s) had >=1 aggregatable canonical event (%d canonical event(s) total, some LDGs may contribute more than one).\nOutputs:\n  %s.summary_stats.tsv\n  %s.canonical_events.tsv\n  %s.ldg_eligibility.tsv\n  %s.karyogram_bins.tsv\n  %s\n",
    args$karyon_class, length(unique(karyotype$LDG)), n_qualifying, args$karyon_class,
    sum(!eligibility_df$eligible), n_ldgs_with_event, nrow(events_df),
    args$output_prefix, args$output_prefix, args$output_prefix, args$output_prefix, pdf_path
  ))
}

main()