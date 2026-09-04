#!/usr/bin/env Rscript

# ==============================================================================
# EU vs USA nuclear genetic diversity
#
# Full quality-filtered biallelic SNP set -- NO LD pruning, NO SNP thinning
#
# Statistics:
#   1. Observed heterozygosity (Ho)
#   2. Expected heterozygosity / gene diversity (Hs)
#   3. Rarefied allelic richness (Ar)
#   4. Rarefied private allelic richness (PAR)
#
# Important:
#   - Population assignments are derived from genotype metadata
#   - Only the defined Europe and USA comparison groups are analyzed
#   - Ho/Hs use ALL individuals (Europe = 50; USA = 85)
#   - Ar and private allelic richness are explicitly rarefied to the same
#     number of gene copies, correcting for unequal sample size
#   - Genotypes are processed in chunks using SeqArray/GDS.
#   - The complete filtered SNP set is retained.
#
# Requires:
#   BiocManager::install("SeqArray")
#   install.packages(c("tidyverse"))
# ==============================================================================


suppressPackageStartupMessages({
  library(SeqArray)
  library(tidyverse)
})


# ==============================================================================
# USER SETTINGS
# ==============================================================================

vcf_path <- "nuclear.raw.biallelic.filtered.vcf.gz"

metadata_path <- "../data/genotype_metadata.txt"

out_dir <- "eu_usa_diversity_out"

# GDS is a compressed, disk-backed representation of the VCF.
# It only needs to be generated once.
gds_path <- file.path(
  out_dir,
  "nuclear.raw.biallelic.filtered.gds"
)

# Number of variants loaded into memory at a time.
# 50,000 is conservative; with 120 GB RAM you could increase this substantially.
chunk_size <- 5000000L

# --------------------------------------------------------------------------
# Rarefaction depth
#
# Europe has 50 diploid individuals = at most 100 allele copies.
#
# We should NOT rarefy exactly to 100 because a single missing European
# genotype would cause that locus to be excluded.
#
# 80 gene copies = 40 diploid individuals and therefore allows up to
# 20% missing genotypes per population at a locus.
#
# If your VCF has extremely low missingness, you can increase this to 90.
# --------------------------------------------------------------------------

rarefaction_n <- 80L


dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# ==============================================================================
# 1. READ SAMPLE METADATA AND DEFINE POPULATIONS
# ==============================================================================

metadata <- read_delim(
  metadata_path,
  delim = "\t",
  col_types = cols(.default = col_character()),
  name_repair = "unique",
  trim_ws = TRUE
)

required_metadata_columns <- c(
  "Identifier", "Continent", "Country", "Included in analyses"
)

missing_metadata_columns <- setdiff(required_metadata_columns, names(metadata))

if (length(missing_metadata_columns) > 0L) {
  stop(
    "Missing required metadata column(s): ",
    paste(missing_metadata_columns, collapse = ", ")
  )
}

# These isolates were classified as Outgroup_French in the population list
# used for the manuscript analysis. They remain in broader nuclear analyses
# but are excluded from the Europe-USA diversity comparison.
european_outgroup_ids <- c("11210", "199", "11213", "192", "11359")

poplist <- metadata %>%
  transmute(
    iid = as.character(Identifier),
    continent = Continent,
    country = Country,
    included = tolower(`Included in analyses`) == "true"
  ) %>%
  filter(included) %>%
  mutate(
    pop = case_when(
      continent == "Europe" & !iid %in% european_outgroup_ids ~ "Europe",
      country == "United States" ~ "USA",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(pop)) %>%
  select(iid, pop)

if (anyDuplicated(poplist$iid)) {
  stop("Duplicate sample identifiers found in ", metadata_path)
}

cat("\nPopulation counts derived from genotype metadata:\n")
print(poplist %>% count(pop) %>% arrange(desc(n)))

observed_counts <- table(factor(poplist$pop, levels = c("Europe", "USA")))
expected_counts <- c(Europe = 50L, USA = 85L)

if (!identical(as.integer(observed_counts), as.integer(expected_counts))) {
  warning(
    "Population sizes differ from the manuscript analysis (Europe = 50, USA = 85): ",
    paste(names(observed_counts), observed_counts, collapse = ", ")
  )
}


# ==============================================================================
# 2. CONVERT VCF -> GDS
# ==============================================================================

if (!file.exists(gds_path)) {
  
  cat(
    "\nConverting VCF to GDS.\n",
    "This only needs to be done once.\n\n",
    sep = ""
  )
  
  seqVCF2GDS(
    vcf.fn = vcf_path,
    out.fn = gds_path,
    storage.option = "LZ4_RA",
    parallel = 32L,
    info.import = character(0),
    verbose = TRUE
  )
  
} else {
  
  cat(
    "\nExisting GDS found:\n",
    gds_path,
    "\n"
  )
}


# ==============================================================================
# 3. OPEN GDS
# ==============================================================================

gds <- seqOpen(gds_path)

# Make sure file closes even if the script errors later
on.exit(
  seqClose(gds),
  add = TRUE
)


vcf_samples <- seqGetData(
  gds,
  "sample.id"
)


cat(
  "\nSamples in GDS:",
  length(vcf_samples),
  "\n"
)


# Match population assignments

sample_table <- tibble(
  iid = as.character(vcf_samples)
) %>%
  left_join(
    poplist %>% select(iid, pop),
    by = "iid"
  )


unassigned <- sample_table %>%
  filter(is.na(pop))


if (nrow(unassigned) > 0) {
  
  warning(
    nrow(unassigned),
    " samples in the VCF have no population assignment."
  )
  
  print(unassigned)
}


# Keep Europe and USA only

sample_table <- sample_table %>%
  filter(
    pop %in% c("Europe", "USA")
  )


cat("\nFinal sample sizes:\n")

print(
  sample_table %>%
    count(pop)
)


eu_ids <- sample_table %>%
  filter(pop == "Europe") %>%
  pull(iid)

usa_ids <- sample_table %>%
  filter(pop == "USA") %>%
  pull(iid)


cat(
  "\nEurope:", length(eu_ids),
  "\nUSA:", length(usa_ids),
  "\n"
)


# ==============================================================================
# 4. IDENTIFY VARIANTS
# ==============================================================================

# Start with all variants
seqResetFilter(
  gds,
  verbose = FALSE
)


all_variant_ids <- seqGetData(
  gds,
  "variant.id"
)


n_variants <- length(all_variant_ids)


cat(
  "\nTotal SNPs to process:",
  format(n_variants, big.mark = ","),
  "\n"
)


# ==============================================================================
# 5. HELPER FUNCTIONS
# ==============================================================================


# ------------------------------------------------------------------------------
# Convert SeqArray genotype array to a dosage matrix
#
# Output:
#     rows    = variants
#     columns = samples
#
# Values:
#     0 = REF/REF
#     1 = REF/ALT
#     2 = ALT/ALT
#     NA = missing
# ------------------------------------------------------------------------------

genotype_to_dosage <- function(gt, n_samples, n_variants) {
  
  d <- dim(gt)
  
  if (length(d) != 3L) {
    stop(
      "Unexpected genotype array dimensions: ",
      paste(d, collapse = " x ")
    )
  }
  
  
  # SeqArray normally returns:
  #
  #     allele/ploidy x sample x variant
  #
  # but determine dimensions explicitly for safety.
  
  sample_dim <- which(d == n_samples)
  
  variant_dim <- which(d == n_variants)
  
  
  if (
    length(sample_dim) != 1L ||
    length(variant_dim) != 1L
  ) {
    
    stop(
      "Could not determine sample/variant dimensions of genotype array.\n",
      "Dimensions: ",
      paste(d, collapse = " x ")
    )
  }
  
  
  ploidy_dim <- setdiff(
    seq_along(d),
    c(sample_dim, variant_dim)
  )
  
  
  if (length(ploidy_dim) != 1L) {
    stop("Could not identify ploidy dimension.")
  }
  
  
  # Reorder to:
  #
  # variant x sample x ploidy
  
  gt <- aperm(
    gt,
    c(
      variant_dim,
      sample_dim,
      ploidy_dim
    )
  )
  
  
  if (dim(gt)[3] != 2L) {
    
    stop(
      "Expected diploid genotypes but detected ploidy = ",
      dim(gt)[3]
    )
  }
  
  
  a1 <- gt[, , 1, drop = TRUE]
  a2 <- gt[, , 2, drop = TRUE]
  
  
  dosage <- a1 + a2
  
  
  # If either allele is missing, genotype is missing
  
  dosage[
    is.na(a1) |
      is.na(a2)
  ] <- NA_real_
  
  
  dosage
}



# ------------------------------------------------------------------------------
# Per-population diversity statistics
#
# dosage:
#     variants x individuals
#
# Returns allele counts plus Ho and unbiased expected heterozygosity.
# ------------------------------------------------------------------------------

population_stats <- function(dosage) {
  
  # Number of called diploid individuals at each SNP
  n_called <- rowSums(
    !is.na(dosage)
  )
  
  
  # ALT allele copies
  alt_count <- rowSums(
    dosage,
    na.rm = TRUE
  )
  
  
  # Total called allele copies
  allele_n <- 2 * n_called
  
  
  # REF allele copies
  ref_count <- allele_n - alt_count
  
  
  # Observed heterozygosity
  het_count <- rowSums(
    dosage == 1,
    na.rm = TRUE
  )
  
  
  Ho <- ifelse(
    n_called > 0,
    het_count / n_called,
    NA_real_
  )
  
  
  # ALT allele frequency
  p <- ifelse(
    allele_n > 0,
    alt_count / allele_n,
    NA_real_
  )
  
  
  # Expected heterozygosity
  #
  # 1 - sum(p_i^2)
  #
  Hs <- 2 * p * (1 - p)
  
  
  # Small-sample correction:
  #
  # N/(N-1) * H
  #
  # where N = number of sampled allele copies.
  
  Hs_unbiased <- ifelse(
    allele_n > 1,
    Hs * allele_n / (allele_n - 1),
    NA_real_
  )
  
  
  tibble(
    n_called = n_called,
    allele_n = allele_n,
    ref_count = ref_count,
    alt_count = alt_count,
    Ho = Ho,
    Hs = Hs_unbiased
  )
}



# ------------------------------------------------------------------------------
# Probability that an allele with count "count" is represented at least once
# after rarefying from N observed gene copies to n gene copies.
#
# P(present) =
#
#     1 - choose(N-count, n) / choose(N, n)
#
# We use lchoose() to avoid integer overflow.
# ------------------------------------------------------------------------------

prob_allele_present <- function(count, N, n) {
  
  out <- rep(
    NA_real_,
    length(count)
  )
  
  
  valid <- (
    !is.na(count) &
      !is.na(N) &
      N >= n
  )
  
  
  # Allele absent from original population
  absent <- valid & count == 0
  
  out[absent] <- 0
  
  
  # If fewer than n non-carrier copies exist,
  # the allele MUST appear in the rarefied sample.
  
  certain <- (
    valid &
      count > 0 &
      (N - count) < n
  )
  
  out[certain] <- 1
  
  
  normal <- (
    valid &
      count > 0 &
      (N - count) >= n
  )
  
  
  out[normal] <- 1 - exp(
    lchoose(
      N[normal] - count[normal],
      n
    ) -
      lchoose(
        N[normal],
        n
      )
  )
  
  
  out
}


# ==============================================================================
# 6. PREPARE CHUNK ITERATION
# ==============================================================================

chunks <- split(
  seq_along(all_variant_ids),
  ceiling(
    seq_along(all_variant_ids) /
      chunk_size
  )
)


cat(
  "\nProcessing",
  length(chunks),
  "chunks of approximately",
  format(chunk_size, big.mark = ","),
  "SNPs.\n"
)


# ==============================================================================
# 7. ACCUMULATORS
# ==============================================================================

# Ho / Hs
sum_Ho_EU <- 0
sum_Ho_USA <- 0

sum_Hs_EU <- 0
sum_Hs_USA <- 0

n_Ho_EU <- 0
n_Ho_USA <- 0

n_Hs_EU <- 0
n_Hs_USA <- 0


# Rarefied allelic richness
sum_AR_EU <- 0
sum_AR_USA <- 0

n_AR_EU <- 0
n_AR_USA <- 0


# Rarefied private allelic richness
sum_private_EU <- 0
sum_private_USA <- 0


# Raw private allele counts, retained only as descriptive output
raw_private_EU <- 0
raw_private_USA <- 0


# Number of loci eligible for rarefaction
n_rarefied_loci <- 0


# Missingness diagnostics
sum_called_EU <- 0
sum_called_USA <- 0

n_locus_total <- 0


# ==============================================================================
# 8. PROCESS SNPs IN CHUNKS
# ==============================================================================

keep_ids <- c(
  eu_ids,
  usa_ids
)


for (chunk_i in seq_along(chunks)) {
  
  idx <- chunks[[chunk_i]]
  
  variant_ids <- all_variant_ids[idx]
  
  
  cat(
    sprintf(
      "\rChunk %d/%d  SNPs %s-%s",
      chunk_i,
      length(chunks),
      format(min(idx), big.mark = ","),
      format(max(idx), big.mark = ",")
    )
  )
  
  
  # --------------------------------------------------------------------------
  # Filter GDS to current SNP chunk + EU/USA samples
  # --------------------------------------------------------------------------
  
  seqResetFilter(
    gds,
    verbose = FALSE
  )
  
  
  seqSetFilter(
    gds,
    sample.id = keep_ids,
    variant.id = variant_ids,
    verbose = FALSE
  )
  
  
  gt <- seqGetData(
    gds,
    "genotype"
  )
  
  
  dosage <- genotype_to_dosage(
    gt,
    n_samples = length(keep_ids),
    n_variants = length(variant_ids)
  )
  
  
  rm(gt)
  
  
  # --------------------------------------------------------------------------
  # Separate populations
  # --------------------------------------------------------------------------
  
  eu_cols <- seq_along(eu_ids)
  
  usa_cols <- (
    length(eu_ids) + 1
  ):length(keep_ids)
  
  
  dosage_EU <- dosage[
    ,
    eu_cols,
    drop = FALSE
  ]
  
  dosage_USA <- dosage[
    ,
    usa_cols,
    drop = FALSE
  ]
  
  
  # --------------------------------------------------------------------------
  # Population statistics
  # --------------------------------------------------------------------------
  
  st_EU <- population_stats(
    dosage_EU
  )
  
  st_USA <- population_stats(
    dosage_USA
  )
  
  
  # --------------------------------------------------------------------------
  # Missingness diagnostics
  # --------------------------------------------------------------------------
  
  sum_called_EU <- sum_called_EU +
    sum(st_EU$n_called)
  
  sum_called_USA <- sum_called_USA +
    sum(st_USA$n_called)
  
  n_locus_total <- n_locus_total +
    nrow(st_EU)
  
  
  # --------------------------------------------------------------------------
  # Ho
  # --------------------------------------------------------------------------
  
  good <- is.finite(st_EU$Ho)
  
  sum_Ho_EU <- sum_Ho_EU +
    sum(st_EU$Ho[good])
  
  n_Ho_EU <- n_Ho_EU +
    sum(good)
  
  
  good <- is.finite(st_USA$Ho)
  
  sum_Ho_USA <- sum_Ho_USA +
    sum(st_USA$Ho[good])
  
  n_Ho_USA <- n_Ho_USA +
    sum(good)
  
  
  # --------------------------------------------------------------------------
  # Hs
  # --------------------------------------------------------------------------
  
  good <- is.finite(st_EU$Hs)
  
  sum_Hs_EU <- sum_Hs_EU +
    sum(st_EU$Hs[good])
  
  n_Hs_EU <- n_Hs_EU +
    sum(good)
  
  
  good <- is.finite(st_USA$Hs)
  
  sum_Hs_USA <- sum_Hs_USA +
    sum(st_USA$Hs[good])
  
  n_Hs_USA <- n_Hs_USA +
    sum(good)
  
  
  # ==========================================================================
  # RAREFACTION
  # ==========================================================================
  
  # Only loci with enough observed gene copies in BOTH populations
  # can be compared at the standardized depth.
  
  eligible <- (
    st_EU$allele_n >= rarefaction_n &
      st_USA$allele_n >= rarefaction_n
  )
  
  
  n_rarefied_loci <- n_rarefied_loci +
    sum(eligible)
  
  
  if (any(eligible)) {
    
    EU <- st_EU[eligible, ]
    US <- st_USA[eligible, ]
    
    
    # ----------------------------------------------------------------------
    # Probability each allele is observed after rarefaction
    # ----------------------------------------------------------------------
    
    EU_ref_present <- prob_allele_present(
      EU$ref_count,
      EU$allele_n,
      rarefaction_n
    )
    
    EU_alt_present <- prob_allele_present(
      EU$alt_count,
      EU$allele_n,
      rarefaction_n
    )
    
    
    US_ref_present <- prob_allele_present(
      US$ref_count,
      US$allele_n,
      rarefaction_n
    )
    
    US_alt_present <- prob_allele_present(
      US$alt_count,
      US$allele_n,
      rarefaction_n
    )
    
    
    # ----------------------------------------------------------------------
    # Rarefied allelic richness
    #
    # Expected number of alleles represented after rarefaction.
    # For a biallelic SNP:
    #
    #     Ar = P(REF present) + P(ALT present)
    # ----------------------------------------------------------------------
    
    AR_EU <- (
      EU_ref_present +
        EU_alt_present
    )
    
    AR_USA <- (
      US_ref_present +
        US_alt_present
    )
    
    
    sum_AR_EU <- sum_AR_EU +
      sum(AR_EU)
    
    sum_AR_USA <- sum_AR_USA +
      sum(AR_USA)
    
    
    n_AR_EU <- n_AR_EU +
      length(AR_EU)
    
    n_AR_USA <- n_AR_USA +
      length(AR_USA)
    
    
    # ----------------------------------------------------------------------
    # Rarefied PRIVATE allelic richness
    #
    # Expected private allele richness after independently drawing
    # rarefaction_n allele copies from EACH population.
    #
    # For an allele to be private to Europe:
    #
    #     P(present EU) * P(absent USA)
    #
    # This directly removes the 85-vs-50 sampling advantage.
    # ----------------------------------------------------------------------
    
    private_EU <- (
      EU_ref_present * (1 - US_ref_present) +
        EU_alt_present * (1 - US_alt_present)
    )
    
    
    private_USA <- (
      US_ref_present * (1 - EU_ref_present) +
        US_alt_present * (1 - EU_alt_present)
    )
    
    
    sum_private_EU <- sum_private_EU +
      sum(private_EU)
    
    sum_private_USA <- sum_private_USA +
      sum(private_USA)
    
    
    # ----------------------------------------------------------------------
    # Raw private alleles
    #
    # Diagnostic only -- DO NOT use for EU vs USA inference because
    # population sample sizes differ.
    # ----------------------------------------------------------------------
    
    raw_private_EU <- raw_private_EU +
      sum(
        (EU$ref_count > 0 & US$ref_count == 0) +
          (EU$alt_count > 0 & US$alt_count == 0)
      )
    
    
    raw_private_USA <- raw_private_USA +
      sum(
        (US$ref_count > 0 & EU$ref_count == 0) +
          (US$alt_count > 0 & EU$alt_count == 0)
      )
  }
  
  
  rm(
    dosage,
    dosage_EU,
    dosage_USA,
    st_EU,
    st_USA
  )
  
  
  gc(
    verbose = FALSE
  )
}


cat("\n")


# ==============================================================================
# 9. FINAL STATISTICS
# ==============================================================================

mean_Ho_EU <- sum_Ho_EU / n_Ho_EU
mean_Ho_USA <- sum_Ho_USA / n_Ho_USA

mean_Hs_EU <- sum_Hs_EU / n_Hs_EU
mean_Hs_USA <- sum_Hs_USA / n_Hs_USA

mean_AR_EU <- sum_AR_EU / n_AR_EU
mean_AR_USA <- sum_AR_USA / n_AR_USA


mean_called_EU <- (
  sum_called_EU /
    n_locus_total
)

mean_called_USA <- (
  sum_called_USA /
    n_locus_total
)


# ==============================================================================
# 10. OUTPUT TABLES
# ==============================================================================

heterozygosity <- tibble(
  population = c(
    "Europe",
    "USA"
  ),
  n_individuals = c(
    length(eu_ids),
    length(usa_ids)
  ),
  Ho = c(
    mean_Ho_EU,
    mean_Ho_USA
  ),
  Hs = c(
    mean_Hs_EU,
    mean_Hs_USA
  )
)


allelic_richness <- tibble(
  population = c(
    "Europe",
    "USA"
  ),
  rarefaction_gene_copies = rarefaction_n,
  rarefied_allelic_richness = c(
    mean_AR_EU,
    mean_AR_USA
  ),
  loci_used = n_rarefied_loci
)


private_richness <- tibble(
  population = c(
    "Europe",
    "USA"
  ),
  rarefaction_gene_copies = rarefaction_n,
  rarefied_private_allelic_richness = c(
    sum_private_EU,
    sum_private_USA
  ),
  raw_private_alleles = c(
    raw_private_EU,
    raw_private_USA
  ),
  loci_used = n_rarefied_loci
)


missingness <- tibble(
  population = c(
    "Europe",
    "USA"
  ),
  n_individuals = c(
    length(eu_ids),
    length(usa_ids)
  ),
  mean_called_individuals_per_SNP = c(
    mean_called_EU,
    mean_called_USA
  ),
  mean_call_rate = c(
    mean_called_EU / length(eu_ids),
    mean_called_USA / length(usa_ids)
  )
)


# ==============================================================================
# 11. WRITE FILES
# ==============================================================================

write_csv(
  heterozygosity,
  file.path(
    out_dir,
    "heterozygosity.csv"
  )
)


write_csv(
  allelic_richness,
  file.path(
    out_dir,
    "rarefied_allelic_richness.csv"
  )
)


write_csv(
  private_richness,
  file.path(
    out_dir,
    "rarefied_private_allelic_richness.csv"
  )
)


write_csv(
  missingness,
  file.path(
    out_dir,
    "missingness_summary.csv"
  )
)


# ==============================================================================
# 12. REPORT
# ==============================================================================

cat("\n============================================================\n")
cat("EU vs USA nuclear diversity analysis\n")
cat("============================================================\n")

cat(
  "\nSNPs analyzed:",
  format(n_variants, big.mark = ","),
  "\n"
)

cat(
  "Europe individuals:",
  length(eu_ids),
  "\n"
)

cat(
  "USA individuals:",
  length(usa_ids),
  "\n"
)

cat(
  "Rarefaction depth:",
  rarefaction_n,
  "gene copies\n"
)

cat(
  "SNPs eligible for rarefaction:",
  format(n_rarefied_loci, big.mark = ","),
  "\n\n"
)


cat("Observed / expected heterozygosity:\n")
print(heterozygosity)


cat("\nRarefied allelic richness:\n")
print(allelic_richness)


cat("\nRarefied private allelic richness:\n")
print(private_richness)


cat("\nMissingness:\n")
print(missingness)


cat(
  "\nResults written to:",
  out_dir,
  "\n"
)
