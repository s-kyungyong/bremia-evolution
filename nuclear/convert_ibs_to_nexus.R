#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# Convert PLINK IBS distance matrix to Nexus format for NeighborNet analysis
#
# Description:
#   This script reads a PLINK pairwise distance matrix generated with --distance,
#   combines it with isolate metadata, and writes a Nexus file containing:
#
#     1. TAXA block
#     2. DISTANCES block
#     3. TRAITS block
#
#   The output Nexus file can be opened in SplitsTree for NeighborNet visualization
#   with associated isolate traits.
#
# Inputs:
#   1. PLINK distance matrix: *.mdist
#   2. PLINK distance ID file: *.mdist.id
#   3. Metadata table with isolate identifiers and trait columns
#
# Required metadata column:
#   Identifier
#
# Optional metadata columns used as traits if present:
#   Continent, State, Year, Group, MatingType
#
# Output:
#   inclusive_neighbornet_with_traits.nex
#
# Author:
#   This script was cleaned up with chatgpt 
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

# ------------------------------------------------------------------------------
# User-defined input/output paths
# ------------------------------------------------------------------------------

dist_file <- "nuclear.ibs.mdist"
id_file <- "nuclear.ibs.mdist.id"
metadata_file <- "../data/genotype_metadata.txt"

output_file <- "nuclear_neighbornet_with_traits.nex"

# Metadata columns to include as traits if present
requested_trait_cols <- c(
  "Continent",
  "State",
  "Year listed",
  "Lineage",
  "Mating type"
)

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

check_file_exists <- function(file_path) {
  if (!file.exists(file_path)) {
    stop("Input file not found: ", file_path, call. = FALSE)
  }
}

check_required_columns <- function(df, required_cols, df_name) {
  missing_cols <- setdiff(required_cols, colnames(df))
  
  if (length(missing_cols) > 0) {
    stop(
      df_name, " is missing required column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
}

replace_missing_character <- function(x, replacement = "Unknown") {
  x <- as.character(x)
  x[is.na(x) | x == ""] <- replacement
  x
}

# Safely quote Nexus labels and trait values
quote_nexus <- function(x) {
  x <- replace_missing_character(x)
  x <- gsub("'", "_", x)
  paste0("'", x, "'")
}

# ------------------------------------------------------------------------------
# Check input files
# ------------------------------------------------------------------------------

check_file_exists(dist_file)
check_file_exists(id_file)
check_file_exists(metadata_file)

# ------------------------------------------------------------------------------
# Read PLINK distance matrix and sample IDs
# ------------------------------------------------------------------------------

dist_mat <- as.matrix(read.table(dist_file, header = FALSE, stringsAsFactors = FALSE))
ids <- read.table(id_file, header = FALSE, stringsAsFactors = FALSE)

if (ncol(ids) < 2) {
  stop(
    "PLINK .mdist.id file must contain at least two columns: FID and IID.",
    call. = FALSE
  )
}

# In PLINK .mdist.id files, sample ID is usually column 2.
sample_ids <- as.character(ids$V2)

if (length(sample_ids) == 0) {
  stop("No sample IDs found in ID file.", call. = FALSE)
}

if (anyDuplicated(sample_ids) > 0) {
  duplicated_ids <- unique(sample_ids[duplicated(sample_ids)])
  stop(
    "Duplicated sample IDs found in ID file: ",
    paste(duplicated_ids, collapse = ", "),
    call. = FALSE
  )
}

if (nrow(dist_mat) != length(sample_ids) || ncol(dist_mat) != length(sample_ids)) {
  stop(
    "Distance matrix dimensions do not match the number of sample IDs.\n",
    "Distance matrix: ", nrow(dist_mat), " x ", ncol(dist_mat), "\n",
    "Number of sample IDs: ", length(sample_ids),
    call. = FALSE
  )
}

rownames(dist_mat) <- sample_ids
colnames(dist_mat) <- sample_ids

# Optional sanity checks for distance matrix
if (any(is.na(dist_mat))) {
  stop("Distance matrix contains NA values.", call. = FALSE)
}

if (!isTRUE(all.equal(dist_mat, t(dist_mat), tolerance = 1e-8))) {
  warning(
    "Distance matrix is not perfectly symmetric. Check the input .mdist file.",
    call. = FALSE
  )
}

if (any(abs(diag(dist_mat)) > 1e-8)) {
  warning(
    "Distance matrix diagonal contains non-zero values.",
    call. = FALSE
  )
}

# ------------------------------------------------------------------------------
# Read and validate metadata
# ------------------------------------------------------------------------------

metadata <- read_tsv(metadata_file, show_col_types = FALSE)

check_required_columns(
  metadata,
  required_cols = "Identifier",
  df_name = "Metadata"
)

metadata <- metadata %>%
  mutate(Identifier = as.character(Identifier))

if (anyDuplicated(metadata$Identifier) > 0) {
  duplicated_metadata_ids <- unique(metadata$Identifier[duplicated(metadata$Identifier)])
  stop(
    "Duplicated Identifier values found in metadata: ",
    paste(duplicated_metadata_ids, collapse = ", "),
    call. = FALSE
  )
}

missing_in_metadata <- setdiff(sample_ids, metadata$Identifier)

if (length(missing_in_metadata) > 0) {
  stop(
    "The following samples are present in the distance matrix but missing from metadata:\n",
    paste(missing_in_metadata, collapse = ", "),
    call. = FALSE
  )
}

# Keep metadata in exactly the same order as the distance matrix
metadata_ordered <- metadata %>%
  filter(Identifier %in% sample_ids) %>%
  mutate(Identifier = factor(Identifier, levels = sample_ids)) %>%
  arrange(Identifier) %>%
  mutate(Identifier = as.character(Identifier))

if (!identical(metadata_ordered$Identifier, sample_ids)) {
  stop(
    "Metadata order does not match distance matrix order after sorting.",
    call. = FALSE
  )
}

# Determine which requested traits are available
trait_cols <- intersect(requested_trait_cols, colnames(metadata_ordered))

if (length(trait_cols) == 0) {
  warning(
    "None of the requested trait columns were found in metadata. ",
    "The Nexus file will be written without a TRAITS block.",
    call. = FALSE
  )
}

# Replace missing trait values with Unknown
if (length(trait_cols) > 0) {
  metadata_ordered <- metadata_ordered %>%
    mutate(
      across(
        all_of(trait_cols),
        ~ replace_missing_character(.x)
      )
    )
}

# ------------------------------------------------------------------------------
# Write Nexus file
# ------------------------------------------------------------------------------

con <- file(output_file, open = "wt")

on.exit(close(con), add = TRUE)

cat("#NEXUS\n\n", file = con)

# ------------------------------------------------------------------------------
# TAXA block
# ------------------------------------------------------------------------------

cat("BEGIN TAXA;\n", file = con)
cat("  DIMENSIONS NTAX=", length(sample_ids), ";\n", sep = "", file = con)
cat("  TAXLABELS\n", file = con)

for (sample_id in sample_ids) {
  cat("    ", quote_nexus(sample_id), "\n", sep = "", file = con)
}

cat("  ;\n", file = con)
cat("END;\n\n", file = con)

# ------------------------------------------------------------------------------
# DISTANCES block
# ------------------------------------------------------------------------------

cat("BEGIN DISTANCES;\n", file = con)
cat("  DIMENSIONS NTAX=", length(sample_ids), ";\n", sep = "", file = con)
cat("  FORMAT TRIANGLE=BOTH DIAGONAL LABELS;\n", file = con)
cat("  MATRIX\n", file = con)

for (i in seq_along(sample_ids)) {
  cat(
    "    ",
    quote_nexus(sample_ids[i]),
    " ",
    paste(format(dist_mat[i, ], scientific = FALSE, trim = TRUE), collapse = " "),
    "\n",
    sep = "",
    file = con
  )
}

cat("  ;\n", file = con)
cat("END;\n\n", file = con)

# ------------------------------------------------------------------------------
# TRAITS block
# ------------------------------------------------------------------------------

if (length(trait_cols) > 0) {
  cat("BEGIN TRAITS;\n", file = con)
  cat("  DIMENSIONS NTRAITS=", length(trait_cols), ";\n", sep = "", file = con)
  cat("  FORMAT LABELS=yes MISSING=? SEPARATOR=Comma;\n", file = con)
  cat(
    "  TRAITLABELS ",
    paste(quote_nexus(trait_cols), collapse = " "),
    ";\n",
    sep = "",
    file = con
  )
  cat("  MATRIX\n", file = con)
  
  for (i in seq_len(nrow(metadata_ordered))) {
    trait_values <- metadata_ordered[i, trait_cols, drop = FALSE] %>%
      unlist(use.names = FALSE) %>%
      replace_missing_character()
    
    cat(
      "    ",
      quote_nexus(metadata_ordered$Identifier[i]),
      " ",
      paste(quote_nexus(trait_values), collapse = ","),
      "\n",
      sep = "",
      file = con
    )
  }
  
  cat("  ;\n", file = con)
  cat("END;\n", file = con)
}

message("Done.")
message("Nexus file written to: ", output_file)
message("Number of taxa: ", length(sample_ids))

if (length(trait_cols) > 0) {
  message("Trait columns included: ", paste(trait_cols, collapse = ", "))
} else {
  message("No trait columns were included.")
}
