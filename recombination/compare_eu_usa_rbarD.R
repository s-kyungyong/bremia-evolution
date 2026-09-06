library(poppr)
library(adegenet)

###############################################################################
# Settings
###############################################################################

plink_file <- "nuclear.raw.biallelic.filtered.ldpruned.additive.raw"

usa_poplist <- "USA.poplist.txt"
eu_poplist  <- "EU.poplist.txt"

n_snps <- 5000
n_reps <- 1000
seed   <- 12345


###############################################################################
# Load genotype data
###############################################################################

gl <- read.PLINK(plink_file)

cat("\nFull genotype dataset\n")
cat("Individuals:", nInd(gl), "\n")
cat("SNPs:", nLoc(gl), "\n")


###############################################################################
# Read population metadata
#
# Expected format:
#
# column 1 = isolate ID
# column 2 = any existing population/metadata field
# column 3 = karyotic state
#
# No header is assumed.
###############################################################################

read_poplist <- function(file, region) {

  x <- read.table(
    file,
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    fill = TRUE
  )

  if (ncol(x) < 3) {
    stop(
      file,
      " must contain at least three columns:\n",
      "ID | metadata | karyotic_state"
    )
  }

  data.frame(
    ID = as.character(x[[1]]),
    region = region,
    karyotic_state = trimws(as.character(x[[3]])),
    stringsAsFactors = FALSE
  )
}


usa_meta <- read_poplist(
  usa_poplist,
  "USA"
)

eu_meta <- read_poplist(
  eu_poplist,
  "EU"
)

meta <- rbind(
  usa_meta,
  eu_meta
)


###############################################################################
# Check IDs against genotype data
###############################################################################

missing_ids <- setdiff(
  meta$ID,
  indNames(gl)
)

if (length(missing_ids) > 0) {

  cat(
    "\nWARNING:",
    length(missing_ids),
    "metadata IDs were not found in the genotype dataset:\n"
  )

  print(missing_ids)
}


###############################################################################
# Normalize karyotic-state labels
#
# This allows things like:
# Homokaryon
# homokaryon
# HOMOKARYON
#
# to be treated identically.
###############################################################################

meta$karyotic_state_norm <- tolower(
  trimws(meta$karyotic_state)
)

cat("\nKaryotic states in metadata:\n")

print(
  table(
    meta$region,
    meta$karyotic_state_norm,
    useNA = "ifany"
  )
)


###############################################################################
# Extract genlight populations
###############################################################################

usa_ids <- usa_meta$ID[
  usa_meta$ID %in% indNames(gl)
]

eu_ids <- eu_meta$ID[
  eu_meta$ID %in% indNames(gl)
]


usa_all <- gl[
  indNames(gl) %in% usa_ids,
]

eu_all <- gl[
  indNames(gl) %in% eu_ids,
]


###############################################################################
# Homokaryon IDs
###############################################################################

usa_homo_ids <- meta$ID[
  meta$region == "USA" &
  meta$karyotic_state_norm == "homokaryon"
]

eu_homo_ids <- meta$ID[
  meta$region == "EU" &
  meta$karyotic_state_norm == "homokaryon"
]


usa_homo <- gl[
  indNames(gl) %in% usa_homo_ids,
]

eu_homo <- gl[
  indNames(gl) %in% eu_homo_ids,
]


###############################################################################
# Report sample sizes
###############################################################################

cat("\n========================================\n")
cat("Available samples\n")
cat("========================================\n")

cat(
  "All isolates:\n",
  "  EU :", nInd(eu_all), "\n",
  "  USA:", nInd(usa_all), "\n\n"
)

cat(
  "Homokaryons only:\n",
  "  EU :", nInd(eu_homo), "\n",
  "  USA:", nInd(usa_homo), "\n"
)


###############################################################################
# Balanced rbarD resampling
###############################################################################

compare_rbarD_balanced <- function(
    eu,
    usa,
    n_ind,
    n_snps = 5000,
    n_reps = 1000,
    seed = 12345,
    comparison = "comparison"
) {

  if (n_ind > nInd(eu)) {
    stop("n_ind exceeds EU sample size.")
  }

  if (n_ind > nInd(usa)) {
    stop("n_ind exceeds USA sample size.")
  }

  if (n_snps > nLoc(eu) || n_snps > nLoc(usa)) {
    stop("n_snps exceeds available loci.")
  }

  set.seed(seed)

  results <- vector(
    "list",
    n_reps
  )

  cat("\n========================================\n")
  cat("Running:", comparison, "\n")
  cat("EU available:", nInd(eu), "\n")
  cat("USA available:", nInd(usa), "\n")
  cat("Balanced n:", n_ind, "per region\n")
  cat("SNPs per replicate:", n_snps, "\n")
  cat("Replicates:", n_reps, "\n")
  cat("========================================\n\n")


  for (i in seq_len(n_reps)) {

    if (
      i == 1 ||
      i %% 50 == 0 ||
      i == n_reps
    ) {

      cat(
        comparison,
        ": replicate",
        i,
        "/",
        n_reps,
        "\n"
      )
    }


    ###########################################################################
    # Balanced isolate sampling
    ###########################################################################

    eu_ind <- sample(
      seq_len(nInd(eu)),
      size = n_ind,
      replace = FALSE
    )

    usa_ind <- sample(
      seq_len(nInd(usa)),
      size = n_ind,
      replace = FALSE
    )


    ###########################################################################
    # Same SNP panel for EU and USA in this replicate
    ###########################################################################

    loci <- sample(
      seq_len(nLoc(eu)),
      size = n_snps,
      replace = FALSE
    )


    eu_sub <- eu[
      eu_ind,
      loci
    ]

    usa_sub <- usa[
      usa_ind,
      loci
    ]


    ###########################################################################
    # rbarD
    ###########################################################################

    eu_rD <- bitwise.ia(
      eu_sub,
      threads = 1
    )

    usa_rD <- bitwise.ia(
      usa_sub,
      threads = 1
    )


    ###########################################################################
    # Positive value means stronger LD in USA
    ###########################################################################

    delta <- usa_rD - eu_rD


    results[[i]] <- data.frame(
      comparison = comparison,
      replicate = i,
      n_ind_per_region = n_ind,
      n_snps = n_snps,
      EU_rbarD = eu_rD,
      USA_rbarD = usa_rD,
      delta_USA_minus_EU = delta
    )
  }


  do.call(
    rbind,
    results
  )
}


###############################################################################
# Summary function
###############################################################################

summarize_comparison <- function(x) {

  data.frame(

    comparison = unique(x$comparison),

    n_ind_per_region = unique(
      x$n_ind_per_region
    ),

    n_replicates = nrow(x),


    ###########################################################################
    # EU
    ###########################################################################

    EU_median = median(
      x$EU_rbarD,
      na.rm = TRUE
    ),

    EU_q025 = unname(
      quantile(
        x$EU_rbarD,
        0.025,
        na.rm = TRUE
      )
    ),

    EU_q975 = unname(
      quantile(
        x$EU_rbarD,
        0.975,
        na.rm = TRUE
      )
    ),


    ###########################################################################
    # USA
    ###########################################################################

    USA_median = median(
      x$USA_rbarD,
      na.rm = TRUE
    ),

    USA_q025 = unname(
      quantile(
        x$USA_rbarD,
        0.025,
        na.rm = TRUE
      )
    ),

    USA_q975 = unname(
      quantile(
        x$USA_rbarD,
        0.975,
        na.rm = TRUE
      )
    ),


    ###########################################################################
    # Difference
    ###########################################################################

    delta_median = median(
      x$delta_USA_minus_EU,
      na.rm = TRUE
    ),

    delta_q025 = unname(
      quantile(
        x$delta_USA_minus_EU,
        0.025,
        na.rm = TRUE
      )
    ),

    delta_q975 = unname(
      quantile(
        x$delta_USA_minus_EU,
        0.975,
        na.rm = TRUE
      )
    ),

    proportion_USA_gt_EU = mean(
      x$delta_USA_minus_EU > 0,
      na.rm = TRUE
    )
  )
}


###############################################################################
# Choose balanced sample sizes
#
# Leave five individuals unused from the smaller population so both groups
# are genuinely resampled.
###############################################################################

choose_balanced_n <- function(
    eu,
    usa,
    leave_out = 5
) {

  smallest <- min(
    nInd(eu),
    nInd(usa)
  )

  n <- smallest - leave_out

  if (n < 5) {
    stop(
      "Too few individuals remain for balanced resampling."
    )
  }

  n
}


###############################################################################
# Comparison 1:
# All isolates
###############################################################################

n_all <- choose_balanced_n(
  eu_all,
  usa_all,
  leave_out = 5
)

all_results <- compare_rbarD_balanced(
  eu = eu_all,
  usa = usa_all,
  n_ind = n_all,
  n_snps = n_snps,
  n_reps = n_reps,
  seed = seed,
  comparison = "All isolates"
)


###############################################################################
# Comparison 2:
# Homokaryons only
###############################################################################

n_homo <- choose_balanced_n(
  eu_homo,
  usa_homo,
  leave_out = 5
)

homo_results <- compare_rbarD_balanced(
  eu = eu_homo,
  usa = usa_homo,
  n_ind = n_homo,
  n_snps = n_snps,
  n_reps = n_reps,
  seed = seed + 1,
  comparison = "Homokaryons only"
)


###############################################################################
# Combine results
###############################################################################

all_comparisons <- rbind(
  all_results,
  homo_results
)


###############################################################################
# Summaries
###############################################################################

all_summary <- summarize_comparison(
  all_results
)

homo_summary <- summarize_comparison(
  homo_results
)

summary_table <- rbind(
  all_summary,
  homo_summary
)


cat("\n========================================\n")
cat("FINAL SUMMARY\n")
cat("========================================\n")

print(
  summary_table,
  row.names = FALSE
)


###############################################################################
# Write outputs
###############################################################################

write.table(
  all_comparisons,
  file = "EU_USA_rbarD_all_and_homokaryon_resampling.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  summary_table,
  file = "EU_USA_rbarD_all_and_homokaryon_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
