#!/usr/bin/env Rscript

# Outgroup-f3 and pairwise qpWave analyses of global B. lactucae migration.
# Run from nuclear/ or provide an ADMIXTOOLS genotype prefix as argument 1.

suppressPackageStartupMessages({
  library(admixtools)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)

genotype_prefix <- if (length(args) >= 1L) {
  args[[1]]
} else {
  "nuclear.raw.biallelic.filtered"
}

output_dir <- if (length(args) >= 2L) {
  args[[2]]
} else {
  "nuclear_migration_fstatistics"
}

required_files <- paste0(genotype_prefix, c(".geno", ".snp", ".ind"))
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    "Missing ADMIXTOOLS input file(s): ",
    paste(missing_files, collapse = ", ")
  )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# The population labels below must match the third column of the .ind file.
# Outgroup_IL4 contains IL4; Outgroup_French contains the five divergent
# French isolates separated from the main European comparison population.
outgroup <- c("Outgroup_IL4", "Outgroup_French")
sources <- c("Europe", "USA")

europe_associated <- c(
  "Australia_1970",
  "Chile_2002",
  "Canada_2004",
  "Brazil_early",
  "Brazil_late"
)

usa_associated <- c(
  "Japan_2005",
  "Mexico_2004",
  "NewZealand_2001"
)

# Outgroup-f3(O; introduced population, Europe or USA).
f3_europe_associated <- qp3pop(
  genotype_prefix,
  pop1 = outgroup,
  pop2 = europe_associated,
  pop3 = sources
)

f3_usa_associated <- qp3pop(
  genotype_prefix,
  pop1 = outgroup,
  pop2 = usa_associated,
  pop3 = sources
)

# Pairwise qpWave tests of whether populations form a clade relative to the
# two outgroup populations. The rank-0 P value tests pairwise cladality.
cladality_europe_associated <- qpwave_pairs(
  genotype_prefix,
  left = c(europe_associated, "Europe"),
  right = outgroup
)

cladality_usa_associated <- qpwave_pairs(
  genotype_prefix,
  left = c(usa_associated, "USA"),
  right = outgroup
)

write_csv(
  f3_europe_associated,
  file.path(output_dir, "outgroup_f3_europe_associated.csv")
)
write_csv(
  cladality_europe_associated,
  file.path(output_dir, "pairwise_cladality_europe_associated.csv")
)
write_csv(
  f3_usa_associated,
  file.path(output_dir, "outgroup_f3_usa_associated.csv")
)
write_csv(
  cladality_usa_associated,
  file.path(output_dir, "pairwise_cladality_usa_associated.csv")
)

cat("\nEurope-associated outgroup-f3 results:\n")
print(f3_europe_associated)
cat("\nEurope-associated pairwise cladality results:\n")
print(cladality_europe_associated)
cat("\nUSA-associated outgroup-f3 results:\n")
print(f3_usa_associated)
cat("\nUSA-associated pairwise cladality results:\n")
print(cladality_usa_associated)
cat("\nResults written to: ", output_dir, "\n", sep = "")
