#!/usr/bin/env Rscript

###############################################################################
# Generate Manhattan and QQ plots from REGENIE GWAS outputs
#
# Expected REGENIE result path:
#   gwas_regenie/phenotype_<ID>/all/regenie/gwas_PHENO.regenie
#
# Outputs:
#   PDF files for editing in Adobe Illustrator
#   Summary table of n_tests, min P, max -log10(P), Bonferroni threshold, lambda_GC
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrastr)
})

###############################################################################
# User settings
###############################################################################

gwas_root <- "gwas_regenie"
output_dir <- file.path(gwas_root, "regenie_plots")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Plot dimensions in inches
manhattan_width <- 13
manhattan_height <- 6
qq_width <- 6
qq_height <- 6

# Bonferroni family-wise error rate
alpha <- 0.05

# Point appearance
manhattan_point_size <- 0.22
manhattan_point_alpha <- 0.75
qq_point_size <- 0.65
qq_point_alpha <- 0.80

# Output format for Illustrator
plot_device <- cairo_pdf
raster_dpi <- 1200
###############################################################################
# Optional command-line phenotype filter
#   Rscript plot_regenie_gwas.R
#   Rscript plot_regenie_gwas.R 4 14 28
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
selected_phenotypes <- args

if (length(selected_phenotypes) > 0) {
  message("Selected phenotypes: ", paste(selected_phenotypes, collapse = ", "))
} else {
  message("Selected phenotypes: all")
}

###############################################################################
# Helper: sort chromosome/scaffold names naturally
###############################################################################

natural_chromosome_order <- function(chromosomes) {

  chromosomes <- unique(as.character(chromosomes))

  numeric_value <- suppressWarnings(
    as.numeric(
      sub(
        "^(chr|chromosome|scaffold)[_-]?",
        "",
        chromosomes,
        ignore.case = TRUE
      )
    )
  )

  numeric_chromosomes <- chromosomes[!is.na(numeric_value)]
  other_chromosomes <- chromosomes[is.na(numeric_value)]

  numeric_chromosomes <- numeric_chromosomes[
    order(numeric_value[!is.na(numeric_value)])
  ]

  c(numeric_chromosomes, sort(other_chromosomes))
}

###############################################################################
# Helper: read and clean one REGENIE GWAS result
###############################################################################

read_gwas <- function(gwas_file) {

  message("Reading: ", gwas_file)

  gwas <- fread(
    gwas_file,
    data.table = TRUE,
    showProgress = FALSE,
    check.names = FALSE
  )

  required_columns <- c("CHROM", "GENPOS", "ID", "TEST", "LOG10P")

  missing_columns <- setdiff(required_columns, names(gwas))

  if (length(missing_columns) > 0) {
    stop(
      "Missing required columns in ",
      gwas_file,
      ": ",
      paste(missing_columns, collapse = ", ")
    )
  }

  gwas <- gwas[TEST == "ADD"]

  gwas[, CHROM := as.character(CHROM)]
  gwas[, POS := suppressWarnings(as.numeric(GENPOS))]
  gwas[, LOG10P := suppressWarnings(as.numeric(LOG10P))]
  gwas[, P := 10^(-LOG10P)]

  gwas <- gwas[
    !is.na(CHROM) &
      CHROM != "" &
      is.finite(POS) &
      !is.na(LOG10P) &
      is.finite(LOG10P) &
      !is.na(P) &
      is.finite(P) &
      P > 0 &
      P <= 1
  ]

  if (nrow(gwas) == 0) {
    stop("No valid additive REGENIE results found in ", gwas_file)
  }

  gwas
}

###############################################################################
# Helper: prepare cumulative genomic coordinates
###############################################################################

prepare_manhattan_data <- function(gwas) {

  chromosome_order <- natural_chromosome_order(gwas$CHROM)

  gwas[, CHROM := factor(
    CHROM,
    levels = chromosome_order,
    ordered = TRUE
  )]

  setorder(gwas, CHROM, POS)

  chromosome_sizes <- gwas[
    ,
    .(
      chromosome_length = max(POS, na.rm = TRUE)
    ),
    by = CHROM
  ]

  chromosome_sizes[, offset := shift(
    cumsum(chromosome_length),
    fill = 0
  )]

  gwas <- merge(
    gwas,
    chromosome_sizes[, .(CHROM, offset)],
    by = "CHROM",
    all.x = TRUE,
    sort = FALSE
  )

  gwas[, cumulative_position := POS + offset]
  gwas[, minus_log10_p := LOG10P]
  gwas[, chromosome_index := as.integer(CHROM)]
  gwas[, chromosome_group := chromosome_index %% 2]

  axis_positions <- gwas[
    ,
    .(
      axis_position = (
        min(cumulative_position, na.rm = TRUE) +
          max(cumulative_position, na.rm = TRUE)
      ) / 2
    ),
    by = CHROM
  ]

  list(
    gwas = gwas,
    axis_positions = axis_positions,
    chromosome_order = chromosome_order
  )
}

###############################################################################
# Helper: genomic inflation factor
###############################################################################

calculate_lambda_gc <- function(p_values) {

  p_values <- p_values[
    is.finite(p_values) &
      !is.na(p_values) &
      p_values > 0 &
      p_values <= 1
  ]

  if (length(p_values) == 0) {
    return(NA_real_)
  }

  chi_square_values <- qchisq(
    p = 1 - p_values,
    df = 1
  )

  median(chi_square_values, na.rm = TRUE) / qchisq(0.5, df = 1)
}

###############################################################################
# Manhattan plot
###############################################################################

make_manhattan_plot <- function(
    gwas,
    phenotype_id,
    output_file
) {

  prepared <- prepare_manhattan_data(gwas)

  plot_data <- prepared$gwas
  axis_positions <- prepared$axis_positions

  n_tests <- nrow(plot_data)
  bonferroni_p <- alpha / n_tests
  bonferroni_y <- -log10(bonferroni_p)

  subtitle_text <- paste0(
    "REGENIE; ",
    format(n_tests, big.mark = ","),
    " valid additive tests; Bonferroni P = ",
    format(
      bonferroni_p,
      scientific = TRUE,
      digits = 3
    )
  )

  p <- ggplot(
    plot_data,
    aes(
      x = cumulative_position,
      y = minus_log10_p,
      color = factor(chromosome_group)
    )
  ) +
    geom_point_rast(
      size = manhattan_point_size,
      alpha = manhattan_point_alpha,
      raster.dpi = raster_dpi,
      na.rm = TRUE
    ) +
    geom_hline(
      yintercept = bonferroni_y,
      linetype = "dashed",
      linewidth = 0.45
    ) +
    scale_color_manual(
      values = c("0" = "#93c952", "1" = "#f2a330"),
      guide = "none"
    ) +
    scale_x_continuous(
      breaks = axis_positions$axis_position,
      labels = as.character(axis_positions$CHROM),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.05))
    ) +
    coord_cartesian( ylim = c(0, 12), clip = "on" ) + 
    labs(
      title = paste0("Phenotype ", phenotype_id),
      subtitle = subtitle_text,
      x = "Scaffold",
      y = expression(-log[10](italic(P)))
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.minor.y = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(
        size = 9,
        angle = 0,
        hjust = 0.5
      )
    )

  ggsave(
    filename = output_file,
    plot = p,
    device = plot_device,
    width = manhattan_width,
    height = manhattan_height,
    units = "in"
  )
}

###############################################################################
# QQ plot
###############################################################################

make_qq_plot <- function(
    gwas,
    phenotype_id,
    output_file
) {

  p_values <- gwas$P

  p_values <- p_values[
    is.finite(p_values) &
      !is.na(p_values) &
      p_values > 0 &
      p_values <= 1
  ]

  p_values <- sort(p_values)

  n_tests <- length(p_values)

  qq_data <- data.table(
    expected = -log10(ppoints(n_tests)),
    observed = -log10(p_values)
  )

  lambda_gc <- calculate_lambda_gc(p_values)

  axis_limit <- max(
    qq_data$expected,
    qq_data$observed,
    na.rm = TRUE
  )

  subtitle_text <- paste0(
    "REGENIE; ",
    format(n_tests, big.mark = ","),
    " valid additive tests; lambda_GC = ",
    format(lambda_gc, digits = 3, nsmall = 3)
  )

  p <- ggplot(
    qq_data,
    aes(
      x = expected,
      y = observed
    )
  ) +
    geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed",
      linewidth = 0.45
    ) +
    geom_point_rast(
      size = qq_point_size,
      alpha = qq_point_alpha,
      raster.dpi = raster_dpi,
      na.rm = TRUE
    ) +
    coord_equal(
      xlim = c(0, axis_limit),
      ylim = c(0, axis_limit)
    ) +
    labs(
      title = paste0("Phenotype ", phenotype_id),
      subtitle = subtitle_text,
      x = expression(Expected~~-log[10](italic(P))),
      y = expression(Observed~~-log[10](italic(P)))
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    filename = output_file,
    plot = p,
    device = plot_device,
    width = qq_width,
    height = qq_height,
    units = "in"
  )
}

###############################################################################
# Find REGENIE result files
###############################################################################

gwas_files <- list.files(
  path = gwas_root,
  pattern = "^gwas_.*\\.regenie$",
  recursive = TRUE,
  full.names = TRUE
)

###############################################################################
# Keep only all-isolate REGENIE files
###############################################################################

keep_gwas_file <- function(gwas_file) {

  normalized_file <- normalizePath(
    gwas_file,
    winslash = "/",
    mustWork = TRUE
  )

  phenotype_match <- regmatches(
    normalized_file,
    regexpr("phenotype_[^/]+", normalized_file)
  )

  if (
    length(phenotype_match) == 0 ||
      is.na(phenotype_match) ||
      phenotype_match == ""
  ) {
    return(FALSE)
  }

  phenotype_id <- sub("^phenotype_", "", phenotype_match)

  # Expected path:
  # phenotype_X / all / regenie / gwas_PHENO.regenie
  analysis <- basename(dirname(dirname(gwas_file)))

  phenotype_ok <- (
    length(selected_phenotypes) == 0 ||
      phenotype_id %in% selected_phenotypes
  )

  analysis_ok <- analysis == "all"

  phenotype_ok && analysis_ok
}

gwas_files <- gwas_files[
  vapply(gwas_files, keep_gwas_file, logical(1))
]

if (length(gwas_files) == 0) {
  stop(
    "No all-isolate REGENIE GWAS result files were found under: ",
    normalizePath(gwas_root, mustWork = FALSE)
  )
}

message("Found ", length(gwas_files), " REGENIE GWAS result files.")

###############################################################################
# Process every GWAS output
###############################################################################

summary_records <- list()

for (gwas_file in gwas_files) {

  normalized_file <- normalizePath(
    gwas_file,
    winslash = "/",
    mustWork = TRUE
  )

  phenotype_match <- regmatches(
    normalized_file,
    regexpr("phenotype_[^/]+", normalized_file)
  )

  if (
    length(phenotype_match) == 0 ||
      is.na(phenotype_match) ||
      phenotype_match == ""
  ) {
    warning("Could not identify phenotype ID from path: ", gwas_file)
    next
  }

  phenotype_id <- sub("^phenotype_", "", phenotype_match)

  output_prefix <- paste0(
    "phenotype_",
    phenotype_id,
    "_regenie"
  )

  manhattan_file <- file.path(
    output_dir,
    paste0(output_prefix, ".manhattan.pdf")
  )

  qq_file <- file.path(
    output_dir,
    paste0(output_prefix, ".qq.pdf")
  )

  result <- tryCatch(
    {
      gwas <- read_gwas(gwas_file)

      make_manhattan_plot(
        gwas = gwas,
        phenotype_id = phenotype_id,
        output_file = manhattan_file
      )

      make_qq_plot(
        gwas = gwas,
        phenotype_id = phenotype_id,
        output_file = qq_file
      )

      lambda_gc <- calculate_lambda_gc(gwas$P)
      n_tests <- nrow(gwas)
      minimum_p <- min(gwas$P, na.rm = TRUE)
      maximum_log10p <- max(gwas$LOG10P, na.rm = TRUE)
      bonferroni_p <- alpha / n_tests

      message("Created:")
      message("  ", manhattan_file)
      message("  ", qq_file)

      data.table(
        phenotype = phenotype_id,
        method = "REGENIE",
        status = "completed",
        n_tests = n_tests,
        minimum_p = minimum_p,
        maximum_log10p = maximum_log10p,
        bonferroni_p = bonferroni_p,
        lambda_gc = lambda_gc,
        gwas_file = gwas_file,
        manhattan_pdf = manhattan_file,
        qq_pdf = qq_file
      )
    },
    error = function(e) {

      warning(
        "Failed to process ",
        gwas_file,
        ": ",
        conditionMessage(e)
      )

      data.table(
        phenotype = phenotype_id,
        method = "REGENIE",
        status = "failed",
        n_tests = NA_integer_,
        minimum_p = NA_real_,
        maximum_log10p = NA_real_,
        bonferroni_p = NA_real_,
        lambda_gc = NA_real_,
        gwas_file = gwas_file,
        manhattan_pdf = manhattan_file,
        qq_pdf = qq_file
      )
    }
  )

  summary_records[[length(summary_records) + 1]] <- result
}

###############################################################################
# Save summary table
###############################################################################

summary_table <- rbindlist(
  summary_records,
  fill = TRUE
)

summary_table[, phenotype_numeric := suppressWarnings(as.numeric(phenotype))]
summary_table[, phenotype_is_na := is.na(phenotype_numeric)]

setorder(
  summary_table,
  phenotype_is_na,
  phenotype_numeric,
  phenotype
)

summary_table[, c("phenotype_numeric", "phenotype_is_na") := NULL]

summary_file <- file.path(
  output_dir,
  "regenie_gwas_plot_summary.tsv"
)

fwrite(
  summary_table,
  summary_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

message("")
message("Finished.")
message("Plots and summary table are in: ", output_dir)
message("Summary: ", summary_file)
