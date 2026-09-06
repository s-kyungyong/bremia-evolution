library(poppr)
library(adegenet)
library(parallel)

###############################################################################
# Settings
###############################################################################

plink_file <- "nuclear.raw.biallelic.filtered.ldpruned.additive.raw"

usa_poplist <- "USA.poplist.txt"
eu_poplist  <- "EU.poplist.txt"

n_snps  <- 5000
n_perm  <- 9999
n_cores <- 8
seed    <- 12345


###############################################################################
# Load PLINK
###############################################################################

gl <- read.PLINK(plink_file)

cat("\nFull dataset:\n")
cat("Individuals:", nInd(gl), "\n")
cat("SNPs:", nLoc(gl), "\n")


###############################################################################
# Read population metadata
#
# Expected format:
#
# column 1 = isolate ID
# column 2 = existing metadata / population field
# column 3 = karyotic state
#
# Example:
# C20M2242    USA    heterokaryon
# A19M2230    USA    homokaryon
#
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
      " must contain at least 3 columns:\n",
      "ID | metadata | karyotic_state"
    )
  }

  data.frame(
    ID = as.character(x[[1]]),
    region = region,
    karyotic_state = tolower(trimws(as.character(x[[3]]))),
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


###############################################################################
# Check metadata
###############################################################################

meta <- rbind(
  usa_meta,
  eu_meta
)

missing_ids <- setdiff(
  meta$ID,
  indNames(gl)
)

if (length(missing_ids) > 0) {

  cat(
    "\nWARNING:",
    length(missing_ids),
    "IDs were not found in the PLINK dataset:\n"
  )

  print(missing_ids)
}


cat("\nKaryotic-state counts:\n")

print(
  table(
    meta$region,
    meta$karyotic_state,
    useNA = "ifany"
  )
)


###############################################################################
# Build isolate subsets
###############################################################################

usa_all_ids <- usa_meta$ID[
  usa_meta$ID %in% indNames(gl)
]

eu_all_ids <- eu_meta$ID[
  eu_meta$ID %in% indNames(gl)
]

usa_homo_ids <- usa_meta$ID[
  usa_meta$karyotic_state == "homokaryon" &
  usa_meta$ID %in% indNames(gl)
]

eu_homo_ids <- eu_meta$ID[
  eu_meta$karyotic_state == "homokaryon" &
  eu_meta$ID %in% indNames(gl)
]


usa_all <- gl[
  indNames(gl) %in% usa_all_ids,
]

eu_all <- gl[
  indNames(gl) %in% eu_all_ids,
]

usa_homo <- gl[
  indNames(gl) %in% usa_homo_ids,
]

eu_homo <- gl[
  indNames(gl) %in% eu_homo_ids,
]


###############################################################################
# Report subsets
###############################################################################

cat("\n========================================\n")
cat("SUBSET SIZES\n")
cat("========================================\n")

cat("USA all:", nInd(usa_all), "\n")
cat("EU all:", nInd(eu_all), "\n")

cat(
  "USA homokaryons:",
  nInd(usa_homo),
  "\n"
)

cat(
  "EU homokaryons:",
  nInd(eu_homo),
  "\n"
)


###############################################################################
# Permutation test of rbarD
###############################################################################

permute_rbarD <- function(
    x,
    label,
    n_snps = 5000,
    n_perm = 9999,
    seed = 12345,
    n_cores = 8
) {

  if (nInd(x) < 3) {
    stop(
      label,
      ": fewer than 3 individuals."
    )
  }

  if (n_snps > nLoc(x)) {
    stop(
      label,
      ": requested more SNPs than available."
    )
  }


  set.seed(seed)


  cat("\n========================================\n")
  cat("Running:", label, "\n")
  cat("========================================\n")

  cat(
    "Individuals:",
    nInd(x),
    "\n"
  )

  cat(
    "Available SNPs:",
    nLoc(x),
    "\n"
  )

  cat(
    "Sampling",
    n_snps,
    "SNPs...\n"
  )


  ###########################################################################
  # Random SNP subset
  ###########################################################################

  loci <- sample(
    seq_len(nLoc(x)),
    size = n_snps,
    replace = FALSE
  )

  x_sub <- x[, loci]


  cat("Subset complete.\n")

  cat(
    "Individuals:",
    nInd(x_sub),
    "\n"
  )

  cat(
    "SNPs:",
    nLoc(x_sub),
    "\n"
  )


  ###########################################################################
  # Observed rbarD
  ###########################################################################

  cat(
    "Calculating observed rbarD...\n"
  )

  observed <- bitwise.ia(
    x_sub,
    threads = 0
  )

  cat(
    "Observed rbarD =",
    observed,
    "\n"
  )


  ###########################################################################
  # Convert the 5000-SNP subset to a genotype matrix
  ###########################################################################

  cat(
    "Converting subset to matrix...\n"
  )

  geno <- as.matrix(
    x_sub
  )

  storage.mode(geno) <- "integer"


  cat(
    "Matrix dimensions:",
    nrow(geno),
    "x",
    ncol(geno),
    "\n"
  )


  ###########################################################################
  # One randomized dataset
  ###########################################################################

  one_perm <- function(i) {

    # Shuffle individuals independently within every SNP.
    #
    # Preserves:
    #   - per-locus genotype frequencies
    #   - per-locus missingness
    #
    # Destroys:
    #   - multilocus associations

    perm_geno <- apply(
      geno,
      2,
      sample,
      replace = FALSE
    )

    storage.mode(
      perm_geno
    ) <- "integer"


    perm_gl <- new(
      "genlight",
      perm_geno,
      ploidy = 2L
    )


    bitwise.ia(
      perm_gl,
      threads = 1L
    )
  }


  ###########################################################################
  # Permutations
  ###########################################################################

  cat(
    "Starting",
    n_perm,
    "permutations on",
    n_cores,
    "cores...\n"
  )


  if (n_cores > 1) {

    null <- unlist(
      mclapply(
        seq_len(n_perm),
        one_perm,
        mc.cores = n_cores,
        mc.set.seed = TRUE
      )
    )

  } else {

    null <- vapply(
      seq_len(n_perm),
      one_perm,
      numeric(1)
    )
  }


  ###########################################################################
  # Monte Carlo permutation P value
  ###########################################################################

  p <- (
    sum(
      null >= observed
    ) + 1
  ) / (
    length(null) + 1
  )


  ###########################################################################
  # Return results
  ###########################################################################

  result <- list(

    label = label,

    observed_rbarD = observed,

    null_mean = mean(
      null
    ),

    null_sd = sd(
      null
    ),

    null_q025 = unname(
      quantile(
        null,
        0.025
      )
    ),

    null_q975 = unname(
      quantile(
        null,
        0.975
      )
    ),

    p_value = p,

    n_ind = nInd(
      x_sub
    ),

    n_snps = nLoc(
      x_sub
    ),

    n_perm = n_perm,

    null = null,

    loci = loci
  )


  cat("\n")
  cat("============================\n")
  cat(label, "\n")
  cat("Observed rbarD:", result$observed_rbarD, "\n")
  cat("Null mean:", result$null_mean, "\n")
  cat(
    "Null 95%:",
    result$null_q025,
    "-",
    result$null_q975,
    "\n"
  )
  cat("Permutation P:", result$p_value, "\n")
  cat("============================\n")


  return(
    result
  )
}


###############################################################################
# Define analyses
###############################################################################

analyses <- list(

  USA_all = list(
    object = usa_all,
    label = "USA - all isolates"
  ),

  EU_all = list(
    object = eu_all,
    label = "EU - all isolates"
  ),

  USA_homokaryon = list(
    object = usa_homo,
    label = "USA - homokaryons only"
  ),

  EU_homokaryon = list(
    object = eu_homo,
    label = "EU - homokaryons only"
  )
)


###############################################################################
# Run all analyses
###############################################################################

results <- vector(
  "list",
  length(analyses)
)

names(results) <- names(
  analyses
)


for (i in seq_along(analyses)) {

  analysis_name <- names(
    analyses
  )[i]

  x <- analyses[[i]]$object
  label <- analyses[[i]]$label


  cat(
    "\n\n############################################################\n"
  )

  cat(
    "# ",
    label,
    "\n",
    sep = ""
  )

  cat(
    "############################################################\n"
  )


  runtime <- system.time({

    results[[analysis_name]] <-
      permute_rbarD(
        x = x,
        label = label,
        n_snps = n_snps,
        n_perm = n_perm,
        seed = seed + i - 1,
        n_cores = n_cores
      )

  })


  results[[analysis_name]]$elapsed_seconds <-
    unname(
      runtime["elapsed"]
    )


  cat(
    "Elapsed time:",
    runtime["elapsed"],
    "seconds\n"
  )
}


###############################################################################
# Build summary table
###############################################################################

summary_table <- do.call(

  rbind,

  lapply(
    names(results),
    function(name) {

      x <- results[[name]]

      data.frame(

        analysis = name,

        label = x$label,

        n_ind = x$n_ind,

        n_snps = x$n_snps,

        observed_rbarD =
          x$observed_rbarD,

        null_mean =
          x$null_mean,

        null_sd =
          x$null_sd,

        null_q025 =
          x$null_q025,

        null_q975 =
          x$null_q975,

        p_value =
          x$p_value,

        n_perm =
          x$n_perm,

        elapsed_seconds =
          x$elapsed_seconds,

        stringsAsFactors = FALSE
      )
    }
  )
)


###############################################################################
# Print summary
###############################################################################

cat("\n\n========================================\n")
cat("FINAL SUMMARY\n")
cat("========================================\n")

print(
  summary_table,
  row.names = FALSE
)


###############################################################################
# Save summary
###############################################################################

write.table(
  summary_table,
  file = "rbarD_EU_USA_all_homokaryon_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


###############################################################################
# Save null distributions
###############################################################################

null_table <- do.call(

  rbind,

  lapply(
    names(results),
    function(name) {

      data.frame(
        analysis = name,
        permutation = seq_along(
          results[[name]]$null
        ),
        null_rbarD =
          results[[name]]$null
      )
    }
  )
)


write.table(
  null_table,
  file = "rbarD_EU_USA_all_homokaryon_null.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
