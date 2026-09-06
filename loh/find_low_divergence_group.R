################################################################################
# find_low_divergence_group.R
#
# Identify low-divergence groups among sequenced isolates
################################################################################

library(poppr)
library(adegenet)
library(vcfR)
library(ggplot2)


# -----------------------------
# Configuration
# -----------------------------

mdist_id <- "isolate_ibs.mdist.id"
ibs <- "isolate_ibs.mdist"
dummy <- "poppr_dummy.vcf.gz"

candidate_cutoffs <- seq(0.010, 0.080, by = 0.001)
reference_distances <- c(0.030, 0.035, 0.040, 0.041, 0.042, 0.044, 0.050)
final_cutoff <- 0.044

sf5_ids <- c("10996", "10997", "10998")

validation_groups <- list(
  BZ = c(
    "11518", "11516", "11156", "46", "84", "6", "11515",
    "11520", "11286", "11580", "11572", "11522", "11577"
  ),
  KG1 = c(
    "125", "10861", "10856", "12038", "12035", "12039", "12042", "12178"
  ),
  KG2 = c(
    "11526", "11084", "11510", "12036", "11534", "12167", "12166", "12168"
  ),
  KG3 = c("115", "120", "10854", "10855", "12165")
)


# -----------------------------
# Helper functions
# -----------------------------

summarize_within_group <- function(isolate_ids, distance_matrix) {
  distances <- distance_matrix[
    isolate_ids,
    isolate_ids
  ][upper.tri(distance_matrix[isolate_ids, isolate_ids])]
  
  distances <- distances[is.finite(distances) & distances > 0]
  
  data.frame(
    min_distance = min(distances),
    median_distance = median(distances),
    mean_distance = mean(distances),
    max_distance = max(distances)
  )
}


summarize_group_separation <- function(isolate_ids, distance_matrix) {
  outside_ids <- setdiff(rownames(distance_matrix), isolate_ids)
  
  within_distances <- distance_matrix[
    isolate_ids,
    isolate_ids
  ][upper.tri(distance_matrix[isolate_ids, isolate_ids])]
  
  between_distances <- distance_matrix[
    isolate_ids,
    outside_ids
  ]
  
  within_distances <- within_distances[
    is.finite(within_distances) & within_distances > 0
  ]
  between_distances <- between_distances[is.finite(between_distances)]
  
  max_within <- max(within_distances)
  min_between <- min(between_distances)
  
  data.frame(
    max_within = max_within,
    min_between = min_between,
    gap = min_between - max_within,
    ratio = min_between / max_within
  )
}


minimum_recovery_threshold <- function(isolate_ids, assignments, cutoffs) {
  recovered <- sapply(
    assignments,
    function(group_assignment) {
      length(unique(group_assignment[isolate_ids])) == 1
    }
  )
  
  if (!any(recovered)) {
    return(NA_real_)
  }
  
  min(cutoffs[recovered])
}


# -----------------------------
# Read PLINK distance matrix
# -----------------------------

sample_ids <- read.table(
  mdist_id,
  header = FALSE,
  stringsAsFactors = FALSE
)[, 2]

ibs_matrix <- as.matrix(
  read.table(
    ibs,
    header = FALSE,
    check.names = FALSE
  )
)

rownames(ibs_matrix) <- sample_ids
colnames(ibs_matrix) <- sample_ids
diag(ibs_matrix) <- 0

stopifnot(
  nrow(ibs_matrix) == length(sample_ids),
  ncol(ibs_matrix) == length(sample_ids),
  max(abs(ibs_matrix - t(ibs_matrix))) < 1e-10
)


# -----------------------------
# Create poppr object
# -----------------------------

vcf <- read.vcfR(dummy, verbose = FALSE)
gl <- vcfR2genlight(vcf)

ploidy(gl) <- rep(2L, nInd(gl))
x <- as.snpclone(gl)


# -----------------------------
# Match sample order
# -----------------------------

print(setdiff(indNames(x), rownames(ibs_matrix)))
print(setdiff(rownames(ibs_matrix), indNames(x)))

stopifnot(setequal(indNames(x), rownames(ibs_matrix)))

ibs_matrix <- ibs_matrix[
  indNames(x),
  indNames(x)
]

cat(
  "Individuals:", nInd(x),
  "\nOriginal MLGs:", length(unique(mlg.id(x))),
  "\n"
)


# -----------------------------
# Define PLINK distance function
# -----------------------------

plink_ibs_distance <- function(pop, ...) {
  isolate_ids <- indNames(pop)
  
  stopifnot(all(isolate_ids %in% rownames(ibs_matrix)))
  
  as.dist(
    ibs_matrix[
      isolate_ids,
      isolate_ids
    ]
  )
}

stopifnot(inherits(plink_ibs_distance(x), "dist"))


# -----------------------------
# Examine pairwise distances
# -----------------------------

pairwise_distances <- ibs_matrix[upper.tri(ibs_matrix)]
pairwise_distances <- pairwise_distances[
  is.finite(pairwise_distances) & pairwise_distances > 0
]

distance_quantiles <- quantile(
  pairwise_distances,
  probs = c(
    0, 0.0001, 0.0005, 0.001, 0.0025,
    0.005, 0.01, 0.025, 0.05, 0.50, 1
  )
)

print(distance_quantiles)

hist(
  pairwise_distances[
    pairwise_distances <= quantile(pairwise_distances, 0.025)
  ],
  breaks = 200,
  main = "Lowest 2.5% of pairwise genome-wide distances",
  xlab = "1 - IBS"
)

reference_percentiles <- data.frame(
  distance = reference_distances,
  cumulative_fraction = ecdf(pairwise_distances)(reference_distances)
)

print(reference_percentiles)


# -----------------------------
# Examine SF5 controls
# -----------------------------

stopifnot(all(sf5_ids %in% rownames(ibs_matrix)))

sf5_matrix <- ibs_matrix[
  sf5_ids,
  sf5_ids
]

sf5_distances <- sf5_matrix[upper.tri(sf5_matrix)]

sf5_summary <- data.frame(
  minimum = min(sf5_distances),
  maximum = max(sf5_distances),
  median = median(sf5_distances)
)

print(sf5_matrix)
print(sf5_summary)


# -----------------------------
# Scan candidate cutoffs
# -----------------------------

cutoff_assignments <- lapply(
  candidate_cutoffs,
  function(cutoff) {
    assignments <- mlg.filter(
      x,
      threshold = cutoff,
      distance = "plink_ibs_distance",
      algorithm = "farthest_neighbor",
      missing = "ignore",
      stats = "MLGs"
    )
    
    names(assignments) <- indNames(x)
    assignments
  }
)

names(cutoff_assignments) <- sprintf("%.3f", candidate_cutoffs)

cutoff_summary <- do.call(
  rbind,
  lapply(
    seq_along(candidate_cutoffs),
    function(i) {
      group_sizes <- table(cutoff_assignments[[i]])
      
      data.frame(
        cutoff = candidate_cutoffs[i],
        n_groups = length(group_sizes),
        n_singletons = sum(group_sizes == 1),
        n_multisample_groups = sum(group_sizes > 1),
        largest_group = max(group_sizes)
      )
    }
  )
)

rownames(cutoff_summary) <- NULL
print(cutoff_summary)

ggplot(
  cutoff_summary,
  aes(x = cutoff, y = n_multisample_groups)
) +
  geom_point() +
  theme_minimal() +
  labs(
    x = "Distance cutoff (1 - IBS)",
    y = "Number of multi-isolate groups"
  )

cutoff_membership <- do.call(
  rbind,
  lapply(
    seq_along(candidate_cutoffs),
    function(i) {
      data.frame(
        isolate = indNames(x),
        cutoff = candidate_cutoffs[i],
        inferred_group = cutoff_assignments[[i]]
      )
    }
  )
)

rownames(cutoff_membership) <- NULL


# -----------------------------
# Validate known groups
# -----------------------------

stopifnot(
  all(
    unlist(validation_groups) %in%
      rownames(ibs_matrix)
  )
)

within_group_summary <- do.call(
  rbind,
  lapply(
    names(validation_groups),
    function(group_name) {
      cbind(
        group = group_name,
        n_isolates = length(validation_groups[[group_name]]),
        summarize_within_group(
          validation_groups[[group_name]],
          ibs_matrix
        )
      )
    }
  )
)

rownames(within_group_summary) <- NULL
print(within_group_summary)

separation_summary <- do.call(
  rbind,
  lapply(
    names(validation_groups),
    function(group_name) {
      cbind(
        group = group_name,
        summarize_group_separation(
          validation_groups[[group_name]],
          ibs_matrix
        )
      )
    }
  )
)

rownames(separation_summary) <- NULL
print(separation_summary)

validation_recovery <- data.frame(
  group = names(validation_groups),
  recovery_threshold = sapply(
    validation_groups,
    minimum_recovery_threshold,
    assignments = cutoff_assignments,
    cutoffs = candidate_cutoffs
  )
)

print(validation_recovery)


# -----------------------------
# Assign final low-divergence groups
# -----------------------------

final_assignments <- mlg.filter(
  x,
  threshold = final_cutoff,
  distance = "plink_ibs_distance",
  algorithm = "farthest_neighbor",
  missing = "ignore",
  stats = "MLGs"
)

names(final_assignments) <- indNames(x)

final_group_sizes <- table(final_assignments)


# Rank multi-isolate groups from largest to smallest
ldg_ranking <- data.frame(
  original_group = as.integer(names(final_group_sizes)),
  group_size = as.integer(final_group_sizes)
)

ldg_ranking <- ldg_ranking[
  ldg_ranking$group_size > 1,
]

ldg_ranking <- ldg_ranking[
  order(
    -ldg_ranking$group_size,
    ldg_ranking$original_group
  ),
]

ldg_ranking$low_divergence_group <- paste0(
  "LDG",
  seq_len(nrow(ldg_ranking))
)


# Create isolate-level assignment table
final_group_table <- data.frame(
  isolate = indNames(x),
  original_group = as.integer(final_assignments)
)

final_group_table$low_divergence_group_size <- as.integer(
  final_group_sizes[
    as.character(final_group_table$original_group)
  ]
)

final_group_table$low_divergence_group <- ldg_ranking$low_divergence_group[
  match(
    final_group_table$original_group,
    ldg_ranking$original_group
  )
]

final_group_table$low_divergence_group[
  final_group_table$low_divergence_group_size == 1
] <- "Singletons"


# Order LDGs first, followed by singletons
final_group_table$group_order <- match(
  final_group_table$low_divergence_group,
  c(ldg_ranking$low_divergence_group, "Singletons")
)

final_group_table <- final_group_table[
  order(
    final_group_table$group_order,
    final_group_table$isolate
  ),
]

final_group_table$group_order <- NULL
rownames(final_group_table) <- NULL

print(ldg_ranking)
print(final_group_table)

# Write reproducible outputs used by the downstream LOH workflow
write.table(
  cutoff_summary,
  file = "ldg_cutoff_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

ldg_metadata <- data.frame(
  Identifier = final_group_table$isolate,
  LDG = ifelse(
    final_group_table$low_divergence_group_size == 1,
    "Singleton",
    final_group_table$low_divergence_group
  ),
  stringsAsFactors = FALSE
)

write.table(
  ldg_metadata,
  file = "LDG.list",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# -----------------------------
# Confirm validation group recovery
# -----------------------------

validation_at_final_cutoff <- do.call(
  rbind,
  lapply(
    names(validation_groups),
    function(group_name) {
      isolate_ids <- validation_groups[[group_name]]
      assigned_groups <- unique(final_assignments[isolate_ids])
      
      data.frame(
        validation_group = group_name,
        n_isolates = length(isolate_ids),
        n_inferred_groups = length(assigned_groups),
        inferred_groups = paste(assigned_groups, collapse = ","),
        recovered_as_one_group = length(assigned_groups) == 1
      )
    }
  )
)

rownames(validation_at_final_cutoff) <- NULL
print(validation_at_final_cutoff)


# -----------------------------
# Confirm KG1 and KG2 remain distinct
# -----------------------------

kg1_group <- unique(final_assignments[validation_groups$KG1])
kg2_group <- unique(final_assignments[validation_groups$KG2])

cat(
  "KG1 inferred group:", kg1_group,
  "\nKG2 inferred group:", kg2_group,
  "\n"
)

stopifnot(
  length(kg1_group) == 1,
  length(kg2_group) == 1,
  kg1_group != kg2_group
)
