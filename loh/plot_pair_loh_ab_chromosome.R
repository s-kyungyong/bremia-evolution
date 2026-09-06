library(ggplot2)
library(patchwork)
library(scales)

usage <- function() {
  cat(
    "Usage:
  Rscript plot_pair_loh_ab_chromosome.R \\
    --hmm-bins PREFIX.hmm_bins.tsv.gz \\
    --hmm-tracks PREFIX.hmm_tracks.tsv \\
    --coverage-summary mosdepth_1kb_confident_summary.tsv \\
    --window-class-dir confident_windows_1kb \\
    --isolate 115 \\
    --comparator 10854 \\
    --chromosome Chr12 \\
    --output 115_vs_10854.Chr12.pdf

Required:
  --hmm-bins FILE           HMM posterior-bin table.
  --hmm-tracks FILE         HMM posterior-supported track table.
  --coverage-summary FILE   Refined median-depth summary.
  --window-class-dir DIR    Directory containing SAMPLE.window_classes_1kb.bed.
  --isolate ID              Focal isolate.
  --comparator ID           Comparator.
  --chromosome CHROM        Chromosome to plot.
  --output FILE             PDF/PNG/SVG output.

Optional:
  --coverage-ymax X         Coverage y maximum [2].
  --delta-ymax X            Median |delta AB| y maximum [automatic].
  --direction-ymax X        Signed focal delta-MAB limit [0.5].
  --min-informative N       Hide AB points below this count [1].
  --show-diagnostics BOOL   Show |delta AB| and coherence panels [TRUE].
  --coverage-smooth-windows N  Gap-aware rolling-median width; 0 disables [0].
  --sv-breakpoints FILE     Optional combined Manta-breakpoint TSV.
  --sv-min-alt-support N    Minimum PR_alt + SR_alt for an SV breakpoint [5].
  --sv-min-split-support N  Minimum SR_alt for an SV breakpoint [0].
  --sv-require-pass BOOL    Require record FILTER=PASS [FALSE].
  --sv-require-precise BOOL Require PRECISE breakpoints [FALSE].
  --sv-buffer-bp N          Maximum distance from either LOH-track endpoint to an
                            SV breakpoint confidence interval [10000].
  --mapping-gap-bp N        Minimum full length of a continuous pair-filtered run;
                            only runs longer than this can support a mapping break [15000].
  --mapping-buffer-bp N     Maximum distance from either LOH-track endpoint to a
                            qualifying pair-filtered run [5000].
  --break-max-gap-bp N      Maximum internal LOH gap to evaluate; 0 means unlimited [0].
  --break-summary FILE      Output table for classified internal LOH interruptions
                            [OUTPUT basename + .breaks.tsv].
  --show-sv-panel BOOL      Add the breakpoint panel when SV input is supplied [TRUE].
  --width X                 Figure width [14].
  --height X                Figure height [automatic].
  --dpi N                   Raster resolution [300].
",
    sep = ""
  )
}

parse_args <- function(x) {
  if (!length(x) || any(x %in% c("--help", "-h"))) {
    usage()
    quit(status = 0)
  }
  out <- list()
  i <- 1
  while (i <= length(x)) {
    key <- sub("^--", "", x[[i]])
    if (i == length(x)) stop("Missing value after ", x[[i]], call. = FALSE)
    out[[key]] <- x[[i + 1]]
    i <- i + 2
  }
  out
}

as_flag <- function(x, default = FALSE) {
  if (is.null(x)) return(default)
  value <- tolower(as.character(x))
  if (value %in% c("true", "t", "1", "yes", "y")) return(TRUE)
  if (value %in% c("false", "f", "0", "no", "n")) return(FALSE)
  stop("Expected TRUE/FALSE value, observed: ", x, call. = FALSE)
}

find_column <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (!length(hit)) {
    stop(
      "Missing required column; expected one of: ",
      paste(candidates, collapse = ", "),
      call. = FALSE
    )
  }
  hit[[1]]
}

read_refined_median <- function(summary, sample_id) {
  sample_candidates <- c("sample", "Sample", "Identifier", "identifier")
  median_candidates <- c(
    "refined_median_nuclear_depth",
    "refined_median_depth",
    "refined_median",
    "median_nuclear_depth",
    "median_depth",
    "median"
  )
  
  sample_hit <- intersect(sample_candidates, names(summary))
  median_hit <- intersect(median_candidates, names(summary))
  
  if (!length(sample_hit) || !length(median_hit)) {
    warning(
      "Coverage summary does not contain a recognized sample/median-depth column; ",
      "the plot will use already-normalized coverage values and omit raw median depth.",
      call. = FALSE
    )
    return(NA_real_)
  }
  
  row <- summary[
    as.character(summary[[sample_hit[[1]]]]) == as.character(sample_id),
    ,
    drop = FALSE
  ]
  if (nrow(row) != 1) {
    warning(
      "Expected one coverage-summary row for ", sample_id,
      "; omitting raw median depth from the subtitle.",
      call. = FALSE
    )
    return(NA_real_)
  }
  
  value <- suppressWarnings(as.numeric(row[[median_hit[[1]]]][[1]]))
  if (!is.finite(value)) return(NA_real_)
  value
}

require_columns <- function(df, columns, label) {
  missing <- setdiff(columns, names(df))
  if (length(missing)) {
    stop(
      label,
      " is missing required column(s): ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

interval_distance <- function(a_start, a_end, b_start, b_end) {
  if (!all(is.finite(c(a_start, a_end, b_start, b_end)))) return(NA_real_)
  if (a_end < b_start) return(b_start - a_end)
  if (b_end < a_start) return(a_start - b_end)
  0
}

merge_intervals <- function(df) {
  if (!nrow(df)) return(data.frame(start = numeric(0), end = numeric(0)))
  df <- df[is.finite(df$start) & is.finite(df$end), c("start", "end"), drop = FALSE]
  if (!nrow(df)) return(data.frame(start = numeric(0), end = numeric(0)))
  original_start <- df$start
  original_end <- df$end
  df$start <- pmin(original_start, original_end)
  df$end <- pmax(original_start, original_end)
  df <- df[order(df$start, df$end), , drop = FALSE]
  out_start <- numeric(0)
  out_end <- numeric(0)
  current_start <- df$start[[1]]
  current_end <- df$end[[1]]
  if (nrow(df) > 1) {
    for (i in 2:nrow(df)) {
      if (df$start[[i]] <= current_end) {
        current_end <- max(current_end, df$end[[i]])
      } else {
        out_start <- c(out_start, current_start)
        out_end <- c(out_end, current_end)
        current_start <- df$start[[i]]
        current_end <- df$end[[i]]
      }
    }
  }
  data.frame(
    start = c(out_start, current_start),
    end = c(out_end, current_end)
  )
}

make_internal_track_breaks <- function(track_df, max_gap_bp = 0) {
  empty <- data.frame(
    break_id = character(0), display_sample = character(0),
    left_track_start = numeric(0), left_track_end = numeric(0),
    right_track_start = numeric(0), right_track_end = numeric(0),
    gap_start = numeric(0), gap_end = numeric(0), gap_bp = numeric(0),
    stringsAsFactors = FALSE
  )
  if (!nrow(track_df)) return(empty)
  pieces <- lapply(split(track_df, as.character(track_df$display_sample)), function(x) {
    x <- x[order(x$start, x$end), , drop = FALSE]
    if (nrow(x) < 2) return(empty)
    rows <- vector("list", nrow(x) - 1L)
    kept <- 0L
    for (i in seq_len(nrow(x) - 1L)) {
      gap_start <- x$end[[i]] + 1
      gap_end <- x$start[[i + 1L]] - 1
      gap_bp <- max(0, gap_end - gap_start + 1)
      if (gap_bp <= 0) next
      if (max_gap_bp > 0 && gap_bp > max_gap_bp) next
      kept <- kept + 1L
      rows[[kept]] <- data.frame(
        break_id = paste0(as.character(x$display_sample[[i]]), "_break_", kept),
        display_sample = as.character(x$display_sample[[i]]),
        left_track_start = x$start[[i]],
        left_track_end = x$end[[i]],
        right_track_start = x$start[[i + 1L]],
        right_track_end = x$end[[i + 1L]],
        gap_start = gap_start,
        gap_end = gap_end,
        gap_bp = gap_bp,
        stringsAsFactors = FALSE
      )
    }
    if (!kept) return(empty)
    do.call(rbind, rows[seq_len(kept)])
  })
  pieces <- pieces[vapply(pieces, nrow, integer(1)) > 0]
  if (!length(pieces)) return(empty)
  do.call(rbind, pieces)
}

read_sv_breakpoints <- function(path, chromosome, allowed_samples) {
  sv <- read.delim(
    path,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = "",
    quote = ""
  )
  require_columns(
    sv,
    c("sample", "chrom", "pos", "ci_start", "ci_end", "svtype", "id",
      "filter", "precise", "pr_alt", "sr_alt"),
    "SV-breakpoint table"
  )
  sv <- sv[
    as.character(sv$chrom) == chromosome &
      as.character(sv$sample) %in% as.character(allowed_samples),
    ,
    drop = FALSE
  ]
  numeric_columns <- c("pos", "ci_start", "ci_end", "pr_alt", "sr_alt")
  for (column in numeric_columns) sv[[column]] <- suppressWarnings(as.numeric(sv[[column]]))
  sv$precise <- tolower(as.character(sv$precise)) %in%
    c("true", "t", "1", "yes", "y", "precise")
  sv$alt_support <- rowSums(cbind(sv$pr_alt, sv$sr_alt), na.rm = TRUE)
  sv$display_y <- ifelse(as.character(sv$sample) == isolate, 2, 1)
  sv
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
required_args <- c(
  "hmm-bins",
  "hmm-tracks",
  "coverage-summary",
  "window-class-dir",
  "isolate",
  "comparator",
  "chromosome",
  "output"
)
missing_args <- required_args[!required_args %in% names(args)]
if (length(missing_args)) {
  usage()
  stop(
    "Missing required arguments: ",
    paste0("--", missing_args, collapse = ", "),
    call. = FALSE
  )
}

for (key in c("hmm-bins", "hmm-tracks", "coverage-summary")) {
  if (!file.exists(args[[key]])) {
    stop("File not found: ", args[[key]], call. = FALSE)
  }
}
if (!dir.exists(args[["window-class-dir"]])) {
  stop("Directory not found: ", args[["window-class-dir"]], call. = FALSE)
}

isolate <- as.character(args[["isolate"]])
comparator <- as.character(args[["comparator"]])
chromosome <- as.character(args[["chromosome"]])
output <- args[["output"]]

coverage_ymax <- as.numeric(ifelse(
  is.null(args[["coverage-ymax"]]), 2, args[["coverage-ymax"]]
))
direction_ymax <- as.numeric(ifelse(
  is.null(args[["direction-ymax"]]), 0.5, args[["direction-ymax"]]
))
min_informative <- as.integer(ifelse(
  is.null(args[["min-informative"]]), 1, args[["min-informative"]]
))
show_diagnostics <- as_flag(args[["show-diagnostics"]], TRUE)
coverage_smooth_windows <- as.integer(ifelse(
  is.null(args[["coverage-smooth-windows"]]), 0, args[["coverage-smooth-windows"]]
))
sv_breakpoints_file <- if (is.null(args[["sv-breakpoints"]])) NULL else args[["sv-breakpoints"]]
sv_min_alt_support <- as.integer(ifelse(
  is.null(args[["sv-min-alt-support"]]), 5, args[["sv-min-alt-support"]]
))
sv_min_split_support <- as.integer(ifelse(
  is.null(args[["sv-min-split-support"]]), 0, args[["sv-min-split-support"]]
))
sv_require_pass <- as_flag(args[["sv-require-pass"]], FALSE)
sv_require_precise <- as_flag(args[["sv-require-precise"]], FALSE)
sv_buffer_bp <- as.numeric(ifelse(
  is.null(args[["sv-buffer-bp"]]), 10000, args[["sv-buffer-bp"]]
))
mapping_gap_bp <- as.numeric(ifelse(
  is.null(args[["mapping-gap-bp"]]), 15000, args[["mapping-gap-bp"]]
))
mapping_buffer_bp <- as.numeric(ifelse(
  is.null(args[["mapping-buffer-bp"]]), 5000, args[["mapping-buffer-bp"]]
))
break_max_gap_bp <- as.numeric(ifelse(
  is.null(args[["break-max-gap-bp"]]), 0, args[["break-max-gap-bp"]]
))
show_sv_panel <- as_flag(args[["show-sv-panel"]], TRUE)
output_stem <- sub("\\.[^.]+$", "", output)
break_summary_file <- if (is.null(args[["break-summary"]])) {
  paste0(output_stem, ".breaks.tsv")
} else {
  args[["break-summary"]]
}
width <- as.numeric(ifelse(is.null(args[["width"]]), 14, args[["width"]]))
height_default <- if (show_diagnostics) 10 else 7.5
if (!is.null(sv_breakpoints_file) && show_sv_panel) height_default <- height_default + 0.8
height <- as.numeric(ifelse(is.null(args[["height"]]), height_default, args[["height"]]))
dpi <- as.numeric(ifelse(is.null(args[["dpi"]]), 300, args[["dpi"]]))

if (!is.finite(coverage_ymax) || coverage_ymax <= 0) {
  stop("--coverage-ymax must be positive", call. = FALSE)
}
if (!is.finite(direction_ymax) || direction_ymax <= 0) {
  stop("--direction-ymax must be positive", call. = FALSE)
}
if (min_informative < 1) {
  stop("--min-informative must be positive", call. = FALSE)
}
if (coverage_smooth_windows < 0) {
  stop("--coverage-smooth-windows must be nonnegative", call. = FALSE)
}
if (coverage_smooth_windows > 0 && coverage_smooth_windows %% 2 == 0) {
  coverage_smooth_windows <- coverage_smooth_windows + 1
  warning("Using odd coverage smoothing width: ", coverage_smooth_windows, call. = FALSE)
}
if (!is.null(sv_breakpoints_file) && !file.exists(sv_breakpoints_file)) {
  stop("SV-breakpoint file not found: ", sv_breakpoints_file, call. = FALSE)
}
if (sv_min_alt_support < 0 || sv_min_split_support < 0) {
  stop("SV support thresholds must be nonnegative", call. = FALSE)
}
if (!is.finite(sv_buffer_bp) || sv_buffer_bp < 0) {
  stop("--sv-buffer-bp must be nonnegative", call. = FALSE)
}
if (!is.finite(mapping_gap_bp) || mapping_gap_bp < 0) {
  stop("--mapping-gap-bp must be nonnegative", call. = FALSE)
}
if (!is.finite(mapping_buffer_bp) || mapping_buffer_bp < 0) {
  stop("--mapping-buffer-bp must be nonnegative", call. = FALSE)
}
if (!is.finite(break_max_gap_bp) || break_max_gap_bp < 0) {
  stop("--break-max-gap-bp must be nonnegative", call. = FALSE)
}

bins <- read.delim(
  args[["hmm-bins"]],
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)
tracks <- read.delim(
  args[["hmm-tracks"]],
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)
summary <- read.delim(
  args[["coverage-summary"]],
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

require_columns(
  bins,
  c(
    "sample_a", "sample_b", "chrom", "bin_start", "bin_end",
    "pair_class", "n_informative_sites", "median_delta_mab",
    "posterior_BG", "posterior_A_MORE_HOMOZYGOUS",
    "posterior_B_MORE_HOMOZYGOUS", "posterior_directional_loh",
    "viterbi_state", "fitted_model"
  ),
  "HMM-bin table"
)
require_columns(
  tracks,
  c(
    "sample_a", "sample_b", "chrom", "start", "end", "state",
    "more_homozygous_sample", "mean_posterior", "minimum_posterior",
    "informative_fraction", "fitted_model"
  ),
  "HMM-track table"
)

keep_bins <- (
  (
    as.character(bins$sample_a) == isolate
    & as.character(bins$sample_b) == comparator
  )
  | (
    as.character(bins$sample_a) == comparator
    & as.character(bins$sample_b) == isolate
  )
) & as.character(bins$chrom) == chromosome
bins <- bins[keep_bins, , drop = FALSE]

keep_tracks <- (
  (
    as.character(tracks$sample_a) == isolate
    & as.character(tracks$sample_b) == comparator
  )
  | (
    as.character(tracks$sample_a) == comparator
    & as.character(tracks$sample_b) == isolate
  )
) & as.character(tracks$chrom) == chromosome
tracks <- tracks[keep_tracks, , drop = FALSE]

if (!nrow(bins)) {
  stop("No matching annotated bins for this pair and chromosome", call. = FALSE)
}

numeric_bin_columns <- intersect(
  c(
    "chromosome_end", "bin_start", "bin_end", "n_atomic_bins",
    "n_informative_sites", "median_delta_mab", "median_abs_delta_ab",
    "abs_median_delta_mab", "directional_consistency",
    "posterior_BG", "posterior_A_MORE_HOMOZYGOUS",
    "posterior_B_MORE_HOMOZYGOUS", "posterior_directional_loh"
  ),
  names(bins)
)
for (column in numeric_bin_columns) {
  bins[[column]] <- as.numeric(bins[[column]])
}
if ("fraction_shifted" %in% names(bins)) {
  bins$fraction_shifted <- as.numeric(bins$fraction_shifted)
}
if ("directional_consistency" %in% names(bins)) {
  bins$directional_consistency <- as.numeric(bins$directional_consistency)
}

forward <- as.character(bins$sample_a) == isolate

# Stage 1 defines delta MAB as MAB_B - MAB_A. Reorient so that positive
# values mean the focal isolate is more homozygous-like than the comparator.
bins$focal_delta_mab <- ifelse(
  forward,
  -bins$median_delta_mab,
  bins$median_delta_mab
)

bins$bin_midpoint <- (bins$bin_start + bins$bin_end) / 2
chromosome_end <- max(c(if ("chromosome_end" %in% names(bins)) bins$chromosome_end else numeric(0), bins$bin_end), na.rm = TRUE)
x_breaks <- pretty(c(0, chromosome_end), n = 9)

ab_bins <- bins[
  tolower(as.character(bins$pair_class)) %in% c("strict", "soft")
  & bins$n_informative_sites >= min_informative,
  ,
  drop = FALSE
]

# Reorient HMM probabilities to the requested focal/comparator order.
if (all(as.character(bins$sample_a) == isolate)) {
  bins$posterior_focal_more_homozygous <- bins$posterior_A_MORE_HOMOZYGOUS
  bins$posterior_comparator_more_homozygous <- bins$posterior_B_MORE_HOMOZYGOUS
} else if (all(as.character(bins$sample_b) == isolate)) {
  bins$posterior_focal_more_homozygous <- bins$posterior_B_MORE_HOMOZYGOUS
  bins$posterior_comparator_more_homozygous <- bins$posterior_A_MORE_HOMOZYGOUS
} else {
  stop("HMM bins contain inconsistent sample ordering for the requested pair", call. = FALSE)
}

posterior_threshold <- 0.9
if (nrow(tracks) && "minimum_posterior" %in% names(tracks)) {
  # The HMM track table does not explicitly store the threshold. Keep the
  # model default unless a future output column supplies it.
  posterior_threshold <- 0.9
}

ab_bins$posterior_focal_more_homozygous <- bins$posterior_focal_more_homozygous[
  match(paste(ab_bins$chrom, ab_bins$bin_start, ab_bins$bin_end),
        paste(bins$chrom, bins$bin_start, bins$bin_end))
]
ab_bins$posterior_comparator_more_homozygous <- bins$posterior_comparator_more_homozygous[
  match(paste(ab_bins$chrom, ab_bins$bin_start, ab_bins$bin_end),
        paste(bins$chrom, bins$bin_start, bins$bin_end))
]
ab_bins$posterior_directional_loh <- bins$posterior_directional_loh[
  match(paste(ab_bins$chrom, ab_bins$bin_start, ab_bins$bin_end),
        paste(bins$chrom, bins$bin_start, bins$bin_end))
]

ab_bins$point_support <- ifelse(
  ab_bins$posterior_focal_more_homozygous >= posterior_threshold,
  paste0(isolate, " more homozygous-like"),
  ifelse(
    ab_bins$posterior_comparator_more_homozygous >= posterior_threshold,
    paste0(comparator, " more homozygous-like"),
    "Background"
  )
)
support_levels <- c(
  "Background",
  paste0(comparator, " more homozygous-like"),
  paste0(isolate, " more homozygous-like")
)
ab_bins$point_support <- factor(ab_bins$point_support, levels = support_levels)
point_palette <- setNames(
  c("#777777", "#D28E2B", "#1F5A94"),
  support_levels
)
point_alpha <- setNames(c(0.40, 0.82, 0.88), support_levels)

# Create plotting columns even when no LOH tracks are present on this chromosome.
# ggplot2 still evaluates mapped aesthetics for a zero-row data frame, so the
# columns must exist to avoid errors such as "object 'display_y' not found".
tracks$start <- as.numeric(tracks$start)
tracks$end <- as.numeric(tracks$end)
tracks$mean_posterior <- as.numeric(tracks$mean_posterior)
tracks$minimum_posterior <- as.numeric(tracks$minimum_posterior)
tracks$informative_fraction <- as.numeric(tracks$informative_fraction)
tracks$display_sample <- as.character(tracks$more_homozygous_sample)
tracks$display_y <- ifelse(tracks$display_sample == isolate, 2, 1)
tracks$track_direction <- factor(
  tracks$display_sample,
  levels = c(comparator, isolate)
)

focal_median <- read_refined_median(summary, isolate)
comparator_median <- read_refined_median(summary, comparator)

base_theme <- theme_bw(base_size = 10.5) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    axis.title.y = element_text(margin = margin(r = 8)),
    plot.margin = margin(4, 8, 4, 18)
  )

x_scale <- scale_x_continuous(
  limits = c(0, chromosome_end),
  breaks = x_breaks,
  labels = label_number(scale = 1e-6, accuracy = 0.1),
  expand = expansion(mult = c(0, 0))
)

track_palette <- setNames(
  c("#D28E2B", "#1F5A94"),
  c(comparator, isolate)
)

track_plot <- ggplot() +
  geom_segment(
    data = tracks,
    aes(
      x = start,
      xend = end,
      y = display_y,
      yend = display_y,
      color = track_direction
    ),
    linewidth = 2.0,
    lineend = "butt",
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = track_palette,
    drop = FALSE,
    name = "More homozygous-like sample"
  ) +
  x_scale +
  scale_y_continuous(
    limits = c(0.5, 2.5),
    breaks = c(1, 2),
    labels = c(comparator, isolate)
  ) +
  labs(title = "Posterior-supported LOH-compatible tracks", x = NULL, y = "More homozygous") +
  base_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

make_gap_aware_smoother <- function(plot_data, window_width) {
  if (window_width < 3 || !nrow(plot_data)) return(plot_data[0, , drop = FALSE])
  plot_data <- plot_data[order(plot_data$bin_start), , drop = FALSE]
  usable <- plot_data$coverage_use == "Eligible for analysis" & is.finite(plot_data$normalized_depth)
  segment <- integer(nrow(plot_data))
  segment_id <- 0L
  previous_end <- NA_real_
  previous_usable <- FALSE
  for (i in seq_len(nrow(plot_data))) {
    contiguous <- isTRUE(previous_usable) && isTRUE(usable[[i]]) &&
      is.finite(previous_end) && plot_data$bin_start[[i]] <= previous_end
    if (isTRUE(usable[[i]])) {
      if (!contiguous) segment_id <- segment_id + 1L
      segment[[i]] <- segment_id
    }
    previous_end <- plot_data$bin_end[[i]]
    previous_usable <- usable[[i]]
  }
  plot_data$segment <- segment
  pieces <- lapply(split(plot_data[usable, , drop = FALSE], plot_data$segment[usable]), function(x) {
    if (nrow(x) < window_width) return(x[0, , drop = FALSE])
    x$smoothed_depth <- stats::runmed(
      x$normalized_depth,
      k = window_width,
      endrule = "median"
    )
    x
  })
  pieces <- pieces[vapply(pieces, nrow, integer(1)) > 0]
  if (!length(pieces)) return(plot_data[0, , drop = FALSE])
  do.call(rbind, pieces)
}

read_window_classes <- function(window_class_dir, sample_id, chromosome) {
  path <- file.path(
    window_class_dir,
    paste0(sample_id, ".window_classes_1kb.bed")
  )
  if (!file.exists(path)) {
    stop("Window-class BED not found: ", path, call. = FALSE)
  }
  
  coverage <- read.delim(
    path,
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = "",
    fill = TRUE
  )
  if (ncol(coverage) < 6) {
    stop(
      "Window-class BED requires at least six columns: chromosome, start, end, ",
      "class, raw depth, and normalized depth. File: ", path,
      call. = FALSE
    )
  }
  names(coverage)[1:6] <- c(
    "chrom", "bin_start", "bin_end", "coverage_class",
    "raw_depth", "normalized_depth"
  )
  coverage <- coverage[
    as.character(coverage$chrom) == chromosome,
    ,
    drop = FALSE
  ]
  if (!nrow(coverage)) {
    stop(
      "No coverage windows for ", sample_id, " on ", chromosome,
      " in ", path,
      call. = FALSE
    )
  }
  
  coverage$bin_start <- as.numeric(coverage$bin_start)
  coverage$bin_end <- as.numeric(coverage$bin_end)
  coverage$normalized_depth <- as.numeric(coverage$normalized_depth)
  coverage$midpoint <- (coverage$bin_start + coverage$bin_end) / 2
  coverage$n_atomic_bins <- 1
  coverage$coverage_class <- tolower(as.character(coverage$coverage_class))
  coverage$coverage_use <- ifelse(
    coverage$coverage_class %in% c("strict", "soft"),
    "Eligible for analysis",
    "Coverage filtered"
  )
  coverage$coverage_use <- factor(
    coverage$coverage_use,
    levels = c("Coverage filtered", "Eligible for analysis")
  )
  coverage
}

make_coverage_plot <- function(
    plot_data,
    sample_id,
    refined_median,
    show_title = FALSE,
    show_coverage_legend = FALSE
) {
  smoother <- make_gap_aware_smoother(plot_data, coverage_smooth_windows)
  
  coverage_palette <- c(
    "Coverage filtered" = "#C7C7C7",
    "Eligible for analysis" = "#303030"
  )
  
  plot <- ggplot() +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4) +
    geom_point(
      data = plot_data[plot_data$coverage_use == "Coverage filtered", , drop = FALSE],
      aes(midpoint, normalized_depth, color = coverage_use),
      size = 0.55,
      alpha = 0.25,
      na.rm = TRUE
    ) +
    geom_point(
      data = plot_data[plot_data$coverage_use == "Eligible for analysis", , drop = FALSE],
      aes(midpoint, normalized_depth, color = coverage_use),
      size = 0.62,
      alpha = 0.68,
      na.rm = TRUE
    ) +
    scale_color_manual(values = coverage_palette, drop = FALSE) +
    x_scale +
    coord_cartesian(ylim = c(0, coverage_ymax)) +
    labs(
      title = if (show_title) paste0(isolate, " vs ", comparator, " — ", chromosome) else NULL,
      subtitle = if (is.finite(refined_median)) {
        sprintf("%s coverage; refined median %.2fx", sample_id, refined_median)
      } else {
        sprintf("%s coverage", sample_id)
      },
      x = NULL,
      y = paste0("Coverage: ", sample_id)
    ) +
    base_theme +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      legend.position = if (show_coverage_legend) "bottom" else "none"
    )
  
  if (nrow(smoother)) {
    plot <- plot + geom_line(
      data = smoother,
      aes(midpoint, smoothed_depth, group = segment),
      color = "#111111",
      linewidth = 0.55,
      na.rm = TRUE
    )
  }
  plot
}

focal_coverage <- read_window_classes(
  args[["window-class-dir"]],
  isolate,
  chromosome
)
comparator_coverage <- read_window_classes(
  args[["window-class-dir"]],
  comparator,
  chromosome
)

coverage_focal_plot <- make_coverage_plot(
  focal_coverage,
  isolate,
  focal_median,
  show_title = TRUE,
  show_coverage_legend = TRUE
)
coverage_comparator_plot <- make_coverage_plot(
  comparator_coverage,
  comparator,
  comparator_median,
  show_title = FALSE,
  show_coverage_legend = FALSE
)

# Pair-level unusable coverage is defined conservatively: a 1-kb window is
# unusable when either sample is outside the strict/soft analysis classes.
pair_coverage <- merge(
  focal_coverage[, c("bin_start", "bin_end", "coverage_use", "coverage_class")],
  comparator_coverage[, c("bin_start", "bin_end", "coverage_use", "coverage_class")],
  by = c("bin_start", "bin_end"),
  all = TRUE,
  suffixes = c("_focal", "_comparator")
)
pair_coverage$pair_usable <- (
  as.character(pair_coverage$coverage_use_focal) == "Eligible for analysis" &
    as.character(pair_coverage$coverage_use_comparator) == "Eligible for analysis"
)
pair_coverage$pair_usable[is.na(pair_coverage$pair_usable)] <- FALSE
filtered_runs <- merge_intervals(data.frame(
  start = pair_coverage$bin_start[!pair_coverage$pair_usable],
  end = pair_coverage$bin_end[!pair_coverage$pair_usable]
))

track_breaks <- make_internal_track_breaks(tracks, break_max_gap_bp)

sv_breakpoints_all <- data.frame()
sv_breakpoints <- data.frame()
if (!is.null(sv_breakpoints_file)) {
  sv_breakpoints_all <- read_sv_breakpoints(
    sv_breakpoints_file,
    chromosome,
    c(isolate, comparator)
  )
  keep_sv <- is.finite(sv_breakpoints_all$alt_support) &
    sv_breakpoints_all$alt_support >= sv_min_alt_support &
    is.finite(sv_breakpoints_all$sr_alt) &
    sv_breakpoints_all$sr_alt >= sv_min_split_support
  if (sv_require_pass) {
    keep_sv <- keep_sv & as.character(sv_breakpoints_all$filter) == "PASS"
  }
  if (sv_require_precise) {
    keep_sv <- keep_sv & sv_breakpoints_all$precise
  }
  sv_breakpoints <- sv_breakpoints_all[keep_sv, , drop = FALSE]
}

if (nrow(track_breaks)) {
  # Descriptive coverage fields summarize the complete inter-track gap.
  track_breaks$filtered_bp <- 0
  track_breaks$filtered_fraction <- 0
  track_breaks$n_pair_filtered_windows <- 0L
  track_breaks$focal_filtered_classes <- ""
  track_breaks$comparator_filtered_classes <- ""
  
  # Mapping association is endpoint-specific. A mapping hit requires:
  #   (1) a continuous pair-filtered run whose FULL length is > mapping_gap_bp,
  #   (2) that run to lie within mapping_buffer_bp of either final track endpoint.
  track_breaks$mapping_associated <- FALSE
  track_breaks$mapping_at_left_boundary <- FALSE
  track_breaks$mapping_at_right_boundary <- FALSE
  track_breaks$n_mapping_runs <- 0L
  track_breaks$n_mapping_runs_left <- 0L
  track_breaks$n_mapping_runs_right <- 0L
  track_breaks$max_filtered_run_bp <- 0
  track_breaks$nearest_mapping_boundary_distance_bp <- NA_real_
  
  # SV association is also endpoint-specific. A retained Manta confidence
  # interval must lie within sv_buffer_bp of either final track endpoint.
  track_breaks$sv_associated <- FALSE
  track_breaks$sv_at_left_boundary <- FALSE
  track_breaks$sv_at_right_boundary <- FALSE
  track_breaks$n_sv_breakpoints <- 0L
  track_breaks$n_sv_breakpoints_left <- 0L
  track_breaks$n_sv_breakpoints_right <- 0L
  track_breaks$nearest_sv_distance_bp <- NA_real_
  track_breaks$sv_samples <- ""
  track_breaks$sv_types <- ""
  track_breaks$sv_ids <- ""
  
  filtered_run_bp <- if (nrow(filtered_runs)) {
    # Window-class files use BED-style half-open coordinates.
    pmax(0, filtered_runs$end - filtered_runs$start)
  } else {
    numeric(0)
  }
  
  for (i in seq_len(nrow(track_breaks))) {
    gap_start <- track_breaks$gap_start[[i]]
    gap_end <- track_breaks$gap_end[[i]]
    left_boundary <- track_breaks$left_track_end[[i]]
    right_boundary <- track_breaks$right_track_start[[i]]
    
    # Descriptive statistics for the full gap. These values are not themselves
    # used to assign the endpoint-specific mapping classification.
    pair_window_hit <- (
      pair_coverage$bin_end > gap_start &
        pair_coverage$bin_start < (gap_end + 1)
    )
    pair_filtered_hit <- pair_window_hit & !pair_coverage$pair_usable
    track_breaks$n_pair_filtered_windows[[i]] <- sum(pair_filtered_hit, na.rm = TRUE)
    
    focal_bad <- pair_filtered_hit &
      as.character(pair_coverage$coverage_use_focal) != "Eligible for analysis"
    focal_bad[is.na(focal_bad)] <- pair_filtered_hit[is.na(focal_bad)]
    comparator_bad <- pair_filtered_hit &
      as.character(pair_coverage$coverage_use_comparator) != "Eligible for analysis"
    comparator_bad[is.na(comparator_bad)] <- pair_filtered_hit[is.na(comparator_bad)]
    
    focal_classes <- as.character(pair_coverage$coverage_class_focal[focal_bad])
    focal_classes[is.na(focal_classes) | !nzchar(focal_classes)] <- "missing_window"
    comparator_classes <- as.character(pair_coverage$coverage_class_comparator[comparator_bad])
    comparator_classes[is.na(comparator_classes) | !nzchar(comparator_classes)] <- "missing_window"
    track_breaks$focal_filtered_classes[[i]] <- paste(
      sort(unique(focal_classes)), collapse = ","
    )
    track_breaks$comparator_filtered_classes[[i]] <- paste(
      sort(unique(comparator_classes)), collapse = ","
    )
    
    if (nrow(filtered_runs)) {
      # Amount of pair-filtered sequence inside the entire inter-track gap.
      # Convert the inclusive gap [gap_start, gap_end] to half-open form.
      overlap_bp <- pmax(
        0,
        pmin(gap_end + 1, filtered_runs$end) -
          pmax(gap_start, filtered_runs$start)
      )
      track_breaks$filtered_bp[[i]] <- sum(overlap_bp)
      track_breaks$filtered_fraction[[i]] <- min(
        1,
        track_breaks$filtered_bp[[i]] / track_breaks$gap_bp[[i]]
      )
      
      qualifying <- is.finite(filtered_run_bp) &
        filtered_run_bp > mapping_gap_bp
      
      if (any(qualifying)) {
        left_mapping_distances <- mapply(
          interval_distance,
          left_boundary,
          left_boundary,
          filtered_runs$start,
          filtered_runs$end
        )
        right_mapping_distances <- mapply(
          interval_distance,
          right_boundary,
          right_boundary,
          filtered_runs$start,
          filtered_runs$end
        )
        
        finite_mapping_distances <- c(
          left_mapping_distances[qualifying],
          right_mapping_distances[qualifying]
        )
        finite_mapping_distances <- finite_mapping_distances[
          is.finite(finite_mapping_distances)
        ]
        if (length(finite_mapping_distances)) {
          track_breaks$nearest_mapping_boundary_distance_bp[[i]] <-
            min(finite_mapping_distances)
        }
        
        left_mapping_hit <- qualifying &
          is.finite(left_mapping_distances) &
          left_mapping_distances <= mapping_buffer_bp
        right_mapping_hit <- qualifying &
          is.finite(right_mapping_distances) &
          right_mapping_distances <= mapping_buffer_bp
        mapping_hit <- left_mapping_hit | right_mapping_hit
        
        track_breaks$mapping_at_left_boundary[[i]] <- any(left_mapping_hit)
        track_breaks$mapping_at_right_boundary[[i]] <- any(right_mapping_hit)
        track_breaks$mapping_associated[[i]] <- any(mapping_hit)
        track_breaks$n_mapping_runs_left[[i]] <- sum(left_mapping_hit)
        track_breaks$n_mapping_runs_right[[i]] <- sum(right_mapping_hit)
        track_breaks$n_mapping_runs[[i]] <- sum(mapping_hit)
        
        if (any(mapping_hit)) {
          track_breaks$max_filtered_run_bp[[i]] <-
            max(filtered_run_bp[mapping_hit], na.rm = TRUE)
        }
      }
    }
    
    if (nrow(sv_breakpoints)) {
      left_sv_distances <- mapply(
        interval_distance,
        left_boundary,
        left_boundary,
        sv_breakpoints$ci_start,
        sv_breakpoints$ci_end
      )
      right_sv_distances <- mapply(
        interval_distance,
        right_boundary,
        right_boundary,
        sv_breakpoints$ci_start,
        sv_breakpoints$ci_end
      )
      
      finite_sv_distances <- c(left_sv_distances, right_sv_distances)
      finite_sv_distances <- finite_sv_distances[is.finite(finite_sv_distances)]
      if (length(finite_sv_distances)) {
        track_breaks$nearest_sv_distance_bp[[i]] <- min(finite_sv_distances)
      }
      
      left_sv_hit <- is.finite(left_sv_distances) &
        left_sv_distances <= sv_buffer_bp
      right_sv_hit <- is.finite(right_sv_distances) &
        right_sv_distances <= sv_buffer_bp
      sv_hit <- left_sv_hit | right_sv_hit
      
      track_breaks$sv_at_left_boundary[[i]] <- any(left_sv_hit)
      track_breaks$sv_at_right_boundary[[i]] <- any(right_sv_hit)
      track_breaks$sv_associated[[i]] <- any(sv_hit)
      track_breaks$n_sv_breakpoints_left[[i]] <- sum(left_sv_hit)
      track_breaks$n_sv_breakpoints_right[[i]] <- sum(right_sv_hit)
      track_breaks$n_sv_breakpoints[[i]] <- sum(sv_hit)
      
      if (any(sv_hit)) {
        track_breaks$sv_samples[[i]] <- paste(
          sort(unique(sv_breakpoints$sample[sv_hit])), collapse = ","
        )
        track_breaks$sv_types[[i]] <- paste(
          sort(unique(sv_breakpoints$svtype[sv_hit])), collapse = ","
        )
        track_breaks$sv_ids[[i]] <- paste(
          unique(sv_breakpoints$id[sv_hit]), collapse = ","
        )
      }
    }
  }
  
  track_breaks$classification <- ifelse(
    track_breaks$mapping_associated & track_breaks$sv_associated,
    "Mapping + SV",
    ifelse(
      track_breaks$mapping_associated,
      "Mapping only",
      ifelse(track_breaks$sv_associated, "SV only", "Unexplained")
    )
  )
  track_breaks$chrom <- chromosome
  track_breaks$isolate <- isolate
  track_breaks$comparator <- comparator
  track_breaks$sv_buffer_bp <- sv_buffer_bp
  track_breaks$mapping_gap_bp <- mapping_gap_bp
  track_breaks$mapping_buffer_bp <- mapping_buffer_bp
} else {
  track_breaks$filtered_bp <- numeric(0)
  track_breaks$filtered_fraction <- numeric(0)
  track_breaks$n_pair_filtered_windows <- integer(0)
  track_breaks$focal_filtered_classes <- character(0)
  track_breaks$comparator_filtered_classes <- character(0)
  track_breaks$mapping_associated <- logical(0)
  track_breaks$mapping_at_left_boundary <- logical(0)
  track_breaks$mapping_at_right_boundary <- logical(0)
  track_breaks$n_mapping_runs <- integer(0)
  track_breaks$n_mapping_runs_left <- integer(0)
  track_breaks$n_mapping_runs_right <- integer(0)
  track_breaks$max_filtered_run_bp <- numeric(0)
  track_breaks$nearest_mapping_boundary_distance_bp <- numeric(0)
  track_breaks$sv_associated <- logical(0)
  track_breaks$sv_at_left_boundary <- logical(0)
  track_breaks$sv_at_right_boundary <- logical(0)
  track_breaks$n_sv_breakpoints <- integer(0)
  track_breaks$n_sv_breakpoints_left <- integer(0)
  track_breaks$n_sv_breakpoints_right <- integer(0)
  track_breaks$nearest_sv_distance_bp <- numeric(0)
  track_breaks$sv_samples <- character(0)
  track_breaks$sv_types <- character(0)
  track_breaks$sv_ids <- character(0)
  track_breaks$classification <- character(0)
  track_breaks$chrom <- character(0)
  track_breaks$isolate <- character(0)
  track_breaks$comparator <- character(0)
  track_breaks$sv_buffer_bp <- numeric(0)
  track_breaks$mapping_gap_bp <- numeric(0)
  track_breaks$mapping_buffer_bp <- numeric(0)
}

dir.create(dirname(break_summary_file), recursive = TRUE, showWarnings = FALSE)
write.table(
  track_breaks,
  break_summary_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

classification_levels <- c("Mapping only", "SV only", "Mapping + SV", "Unexplained")
break_counts <- table(factor(track_breaks$classification, levels = classification_levels))
break_count_summary_file <- if (grepl("\\.tsv$", break_summary_file, ignore.case = TRUE)) {
  sub("\\.tsv$", ".summary.tsv", break_summary_file, ignore.case = TRUE)
} else {
  paste0(break_summary_file, ".summary.tsv")
}
break_count_summary <- data.frame(
  isolate = isolate,
  comparator = comparator,
  chrom = chromosome,
  n_internal_same_direction_breaks = nrow(track_breaks),
  n_mapping_only = unname(break_counts[["Mapping only"]]),
  n_sv_only = unname(break_counts[["SV only"]]),
  n_mapping_and_sv = unname(break_counts[["Mapping + SV"]]),
  n_associated_with_mapping_or_sv = unname(sum(break_counts[c("Mapping only", "SV only", "Mapping + SV")])),
  n_unexplained = unname(break_counts[["Unexplained"]]),
  fraction_associated_with_mapping_or_sv = if (nrow(track_breaks)) {
    unname(sum(break_counts[c("Mapping only", "SV only", "Mapping + SV")])) / nrow(track_breaks)
  } else {
    NA_real_
  },
  mapping_gap_bp = mapping_gap_bp,
  mapping_buffer_bp = mapping_buffer_bp,
  sv_buffer_bp = sv_buffer_bp,
  break_max_gap_bp = break_max_gap_bp,
  n_mapping_left_supported = sum(track_breaks$mapping_at_left_boundary),
  n_mapping_right_supported = sum(track_breaks$mapping_at_right_boundary),
  n_sv_left_supported = sum(track_breaks$sv_at_left_boundary),
  n_sv_right_supported = sum(track_breaks$sv_at_right_boundary),
  sv_min_alt_support = sv_min_alt_support,
  sv_min_split_support = sv_min_split_support,
  sv_require_pass = sv_require_pass,
  sv_require_precise = sv_require_precise,
  n_sv_breakpoints_retained = nrow(sv_breakpoints),
  n_sv_breakpoints_total = nrow(sv_breakpoints_all),
  stringsAsFactors = FALSE
)
write.table(
  break_count_summary,
  break_count_summary_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

sv_plot <- NULL
if (!is.null(sv_breakpoints_file) && show_sv_panel) {
  precision_levels <- c("IMPRECISE", "PRECISE")
  sv_breakpoints$precision_label <- factor(
    ifelse(sv_breakpoints$precise, "PRECISE", "IMPRECISE"),
    levels = precision_levels
  )
  sv_plot <- ggplot() +
    geom_segment(
      data = sv_breakpoints,
      aes(
        x = ci_start,
        xend = ci_end,
        y = display_y,
        yend = display_y,
        color = svtype
      ),
      linewidth = 1.0,
      alpha = 0.65,
      na.rm = TRUE
    ) +
    geom_point(
      data = sv_breakpoints,
      aes(
        x = pos,
        y = display_y,
        color = svtype,
        shape = precision_label,
        size = alt_support
      ),
      alpha = 0.82,
      na.rm = TRUE
    ) +
    scale_size_continuous(range = c(1.0, 3.0), name = "Alt-supporting reads") +
    scale_shape_manual(values = c("IMPRECISE" = 1, "PRECISE" = 16), drop = FALSE, name = "Breakpoint precision") +
    x_scale +
    scale_y_continuous(
      limits = c(0.5, 2.5),
      breaks = c(1, 2),
      labels = c(comparator, isolate)
    ) +
    labs(
      title = sprintf(
        "Manta breakpoints: PRalt + SRalt >= %d; SRalt >= %d%s%s",
        sv_min_alt_support,
        sv_min_split_support,
        if (sv_require_pass) "; FILTER=PASS" else "",
        if (sv_require_precise) "; PRECISE only" else ""
      ),
      x = NULL,
      y = "SV sample"
    ) +
    base_theme +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
}

track_rects <- if (nrow(tracks)) {
  data.frame(start = tracks$start, end = tracks$end)
} else {
  data.frame(start = numeric(0), end = numeric(0))
}

add_track_shading <- function(plot) {
  if (!nrow(track_rects)) return(plot)
  plot + geom_rect(
    data = track_rects,
    aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
    fill = "#4E79A7",
    alpha = 0.055,
    inherit.aes = FALSE
  )
}

abs_metric_column <- if ("median_abs_delta_ab" %in% names(ab_bins)) {
  "median_abs_delta_ab"
} else if ("abs_median_delta_mab" %in% names(ab_bins)) {
  "abs_median_delta_mab"
} else {
  NA_character_
}
finite_abs <- if (!is.na(abs_metric_column)) {
  ab_bins[[abs_metric_column]][is.finite(ab_bins[[abs_metric_column]])]
} else {
  numeric(0)
}
default_delta_ymax <- if (length(finite_abs)) {
  max(0.25, as.numeric(quantile(finite_abs, 0.995, na.rm = TRUE)) * 1.08)
} else {
  0.5
}
delta_ymax <- as.numeric(ifelse(
  is.null(args[["delta-ymax"]]),
  default_delta_ymax,
  args[["delta-ymax"]]
))
if (!is.finite(delta_ymax) || delta_ymax <= 0) {
  stop("--delta-ymax must be positive", call. = FALSE)
}

abs_plot <- NULL
if (!is.na(abs_metric_column)) {
  abs_plot <- ggplot() +
    geom_point(
      data = ab_bins,
      aes_string(
        x = "bin_midpoint",
        y = abs_metric_column,
        size = "n_informative_sites",
        color = "point_support"
      ),
      alpha = 0.70,
      na.rm = TRUE
    ) +
    scale_size_continuous(range = c(0.4, 2.3), guide = "none") +
    scale_color_manual(values = point_palette, drop = FALSE, guide = "none") +
    x_scale +
    coord_cartesian(ylim = c(0, delta_ymax)) +
    labs(x = NULL, y = if (abs_metric_column == "median_abs_delta_ab") "Median |ΔAB|" else "|Median ΔMAB|") +
    base_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  abs_plot <- add_track_shading(abs_plot)
}
coherence_plot <- NULL
if ("fraction_shifted" %in% names(ab_bins)) {
  coherence_plot <- ggplot() +
    geom_point(
      data = ab_bins,
      aes(bin_midpoint, fraction_shifted, size = n_informative_sites, color = point_support),
      alpha = 0.70,
      na.rm = TRUE
    ) +
    scale_size_continuous(range = c(0.4, 2.3), guide = "none") +
    scale_color_manual(values = point_palette, drop = FALSE, guide = "none") +
    x_scale +
    coord_cartesian(ylim = c(0, 1.03)) +
    labs(x = NULL, y = "Shifted fraction") +
    base_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  coherence_plot <- add_track_shading(coherence_plot)
} else if ("directional_consistency" %in% names(ab_bins)) {
  coherence_plot <- ggplot() +
    geom_point(
      data = ab_bins,
      aes(bin_midpoint, directional_consistency, size = n_informative_sites, color = point_support),
      alpha = 0.70,
      na.rm = TRUE
    ) +
    scale_size_continuous(range = c(0.4, 2.3), guide = "none") +
    scale_color_manual(values = point_palette, drop = FALSE, guide = "none") +
    x_scale +
    coord_cartesian(ylim = c(0, 1.03)) +
    labs(x = NULL, y = "Directional
consistency") +
    base_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  coherence_plot <- add_track_shading(coherence_plot)
}

posterior_long <- rbind(
  data.frame(
    bin_midpoint = bins$bin_midpoint,
    posterior = bins$posterior_focal_more_homozygous,
    direction = paste0(isolate, " more homozygous-like")
  ),
  data.frame(
    bin_midpoint = bins$bin_midpoint,
    posterior = bins$posterior_comparator_more_homozygous,
    direction = paste0(comparator, " more homozygous-like")
  )
)
posterior_long$direction <- factor(
  posterior_long$direction,
  levels = c(
    paste0(comparator, " more homozygous-like"),
    paste0(isolate, " more homozygous-like")
  )
)
posterior_palette <- setNames(
  c("#D28E2B", "#1F5A94"),
  levels(posterior_long$direction)
)

posterior_plot <- ggplot(posterior_long, aes(bin_midpoint, posterior, color = direction)) +
  geom_hline(
    yintercept = posterior_threshold,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_line(linewidth = 0.55, na.rm = TRUE) +
  scale_color_manual(values = posterior_palette, drop = FALSE, name = "Directional posterior") +
  x_scale +
  coord_cartesian(ylim = c(0, 1.02)) +
  labs(x = NULL, y = "Posterior
probability") +
  base_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
posterior_plot <- add_track_shading(posterior_plot)

direction_plot <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_point(
    data = ab_bins,
    aes(bin_midpoint, focal_delta_mab, size = n_informative_sites, color = point_support),
    alpha = 0.74,
    na.rm = TRUE
  ) +
  scale_size_continuous(range = c(0.4, 2.3), name = "Informative SNPs") +
  scale_color_manual(values = point_palette, drop = FALSE, name = "AB support") +
  x_scale +
  coord_cartesian(ylim = c(-direction_ymax, direction_ymax)) +
  labs(
    x = paste0(chromosome, " position (Mb)"),
    y = "Median focal
ΔMAB"
  ) +
  base_theme
direction_plot <- add_track_shading(direction_plot)

if (show_diagnostics) {
  diagnostic_plots <- list()
  diagnostic_heights <- numeric(0)
  if (!is.null(abs_plot)) {
    diagnostic_plots <- c(diagnostic_plots, list(abs_plot))
    diagnostic_heights <- c(diagnostic_heights, 0.9)
  }
  if (!is.null(coherence_plot)) {
    diagnostic_plots <- c(diagnostic_plots, list(coherence_plot))
    diagnostic_heights <- c(diagnostic_heights, 0.8)
  }
  
  top_plots <- list(track_plot)
  top_heights <- 0.45
  if (!is.null(sv_plot)) {
    top_plots <- c(top_plots, list(sv_plot))
    top_heights <- c(top_heights, 0.55)
  }
  all_plots <- c(
    top_plots,
    list(coverage_focal_plot, coverage_comparator_plot),
    diagnostic_plots,
    list(posterior_plot, direction_plot)
  )
  all_heights <- c(top_heights, 0.9, 0.9, diagnostic_heights, 0.9, 1.0)
} else {
  all_plots <- list(track_plot)
  all_heights <- 0.45
  if (!is.null(sv_plot)) {
    all_plots <- c(all_plots, list(sv_plot))
    all_heights <- c(all_heights, 0.55)
  }
  all_plots <- c(
    all_plots,
    list(coverage_focal_plot, coverage_comparator_plot, posterior_plot, direction_plot)
  )
  all_heights <- c(all_heights, 0.9, 0.9, 0.9, 1.0)
}

combined <- wrap_plots(
  all_plots,
  ncol = 1,
  heights = all_heights,
  guides = "collect"
) +
  plot_annotation(
    caption = paste0(
      "The x-axis spans the full chromosome. Coverage is shown separately for ",
      "each isolate; dark points were retained for analysis and pale points were ",
      "filtered. Retained SNP bins are coloured by directional posterior support. ",
      "Shaded bands mark posterior-supported LOH-compatible tracks. The posterior ",
      "panel shows directional state probabilities; the dashed line marks 0.90. ",
      "Positive focal delta MAB means the focal isolate is more homozygous-like; ",
      "negative values mean the comparator is more homozygous-like. ",
      "Gap-aware coverage smoothing is disabled ",
      "unless --coverage-smooth-windows is greater than zero. ",
      if (!is.null(sv_breakpoints_file)) {
        paste0(
          "The SV panel shows evidence-filtered Manta breakpoint positions and confidence intervals. ",
          "SV evidence is evaluated within ", sv_buffer_bp, " bp of either final LOH-track endpoint; ",
          "mapping evidence requires a pair-filtered run longer than ", mapping_gap_bp,
          " bp within ", mapping_buffer_bp, " bp of either endpoint. ",
          "Internal same-direction LOH interruptions are classified in ",
          basename(break_summary_file), "."
        )
      } else {
        ""
      }
    )
  ) &
  theme(legend.position = "bottom")

dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
ggsave(
  output,
  combined,
  width = width,
  height = height,
  dpi = dpi,
  units = "in",
  bg = "white"
)
message("Wrote: ", output)
message("Wrote LOH-interruption classifications: ", break_summary_file)
message("Wrote LOH-interruption count summary: ", break_count_summary_file)
message(sprintf("Displayed AB bins with >= %d informative SNPs: %d", min_informative, nrow(ab_bins)))
message(sprintf("Posterior-supported LOH-compatible tracks on %s: %d", chromosome, nrow(tracks)))
message(sprintf("Internal same-direction LOH interruptions evaluated: %d", nrow(track_breaks)))
if (nrow(track_breaks)) {
  message(paste0(
    "Break classifications — mapping only: ", break_counts[["Mapping only"]],
    "; SV only: ", break_counts[["SV only"]],
    "; both: ", break_counts[["Mapping + SV"]],
    "; unexplained: ", break_counts[["Unexplained"]]
  ))
}
message(sprintf(
  paste0(
    "Endpoint criteria — mapping: pair-filtered run > %.0f bp within %.0f bp; ",
    "SV: retained breakpoint within %.0f bp."
  ),
  mapping_gap_bp,
  mapping_buffer_bp,
  sv_buffer_bp
))
if (!is.null(sv_breakpoints_file)) {
  message(sprintf(
    "Manta breakpoints retained for plotting/classification: %d of %d",
    nrow(sv_breakpoints), nrow(sv_breakpoints_all)
  ))
}
