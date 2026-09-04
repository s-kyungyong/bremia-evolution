#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(SeqArray)
    library(tidyverse)
})

vcf_path <- "nuclear.raw.biallelic.filtered.vcf.gz"
poplist_path <- "usa_historical_groups.tsv"

out_dir <- "usa_historical_persistence_out"
gds_dir <- "eu_usa_diversity_out"
gds_path <- file.path(gds_dir, "nuclear.raw.biallelic.filtered.gds")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(gds_dir, showWarnings = FALSE, recursive = TRUE)

old1_label <- "USA_old1"
old2_early_label <- "USA_old2_early"
old2_late_label <- "USA_old2_late"
modern_label <- "USA_modern"

chunk_size <- 2000000L
historical_maf_threshold <- 0.05
ibs_max_snps <- NULL
window_size_bp <- 500000L
min_snps_per_window_pair <- 100L

genotype_to_dosage <- function(gt, n_samples, n_variants) {
    d <- dim(gt)
    if (length(d) != 3L) stop("Unexpected genotype dimensions: ", paste(d, collapse=" x "))
    sample_dim <- which(d == n_samples)
    variant_dim <- which(d == n_variants)
    if (length(sample_dim) != 1L || length(variant_dim) != 1L) {
        stop("Could not identify sample/variant dimensions.")
    }
    ploidy_dim <- setdiff(seq_along(d), c(sample_dim, variant_dim))
    gt <- aperm(gt, c(variant_dim, sample_dim, ploidy_dim))
    a1 <- gt[, , 1, drop=TRUE]
    a2 <- gt[, , 2, drop=TRUE]
    dosage <- a1 + a2
    dosage[is.na(a1) | is.na(a2)] <- NA_real_
    dosage
}

population_allele_counts <- function(dosage) {
    n_called <- rowSums(!is.na(dosage))
    allele_n <- 2L * n_called
    alt_count <- rowSums(dosage, na.rm=TRUE)
    ref_count <- allele_n - alt_count
    tibble(
        allele_n = allele_n,
        ref_count = ref_count,
        alt_count = alt_count,
        ref_freq = ifelse(allele_n > 0, ref_count / allele_n, NA_real_),
        alt_freq = ifelse(allele_n > 0, alt_count / allele_n, NA_real_)
    )
}

pairwise_ibs_distance <- function(x, y) {
    good <- is.finite(x) & is.finite(y)
    n_joint <- sum(good)
    if (n_joint == 0L) return(c(distance=NA_real_, n_joint=0))
    c(
        distance = mean(abs(x[good] - y[good]) / 2),
        n_joint = n_joint
    )
}

retention_counts <- function(focal, recipient, maf_threshold) {
    focal_ref_obs <- focal$ref_count > 0
    focal_alt_obs <- focal$alt_count > 0
    rec_ref_obs <- recipient$ref_count > 0
    rec_alt_obs <- recipient$alt_count > 0

    focal_ref_info <- focal_ref_obs & focal$ref_freq >= maf_threshold
    focal_alt_info <- focal_alt_obs & focal$alt_freq >= maf_threshold

    tibble(
        observed_alleles = sum(focal_ref_obs) + sum(focal_alt_obs),
        retained_alleles = sum(focal_ref_obs & rec_ref_obs) + sum(focal_alt_obs & rec_alt_obs),
        absent_alleles = sum(focal_ref_obs & !rec_ref_obs) + sum(focal_alt_obs & !rec_alt_obs),
        informative_alleles = sum(focal_ref_info) + sum(focal_alt_info),
        informative_retained = sum(focal_ref_info & rec_ref_obs) + sum(focal_alt_info & rec_alt_obs),
        informative_absent = sum(focal_ref_info & !rec_ref_obs) + sum(focal_alt_info & !rec_alt_obs)
    )
}

poplist <- read_delim(
    poplist_path, delim="\t",
    col_names=c("iid","pop"),
    col_types=cols(iid=col_character(), pop=col_character()),
    trim_ws=TRUE
)

needed_labels <- c(old1_label, old2_early_label, old2_late_label, modern_label)
missing_labels <- setdiff(needed_labels, unique(poplist$pop))
if (length(missing_labels) > 0L) {
    stop("Missing population labels: ", paste(missing_labels, collapse=", "))
}

if (!file.exists(gds_path)) {
    if (!file.exists(vcf_path)) stop("Missing VCF: ", vcf_path)
    cat("\nCreating GDS from ", vcf_path, "\n", sep="")
    seqVCF2GDS(
        vcf.fn=vcf_path,
        out.fn=gds_path,
        storage.option="LZ4_RA",
        parallel=52L,
        info.import=character(0),
        verbose=TRUE
    )
} else {
    cat("\nExisting GDS found; skipping conversion:\n", gds_path, "\n", sep="")
}

gds <- seqOpen(gds_path)
on.exit(seqClose(gds), add=TRUE)

gds_samples <- as.character(seqGetData(gds, "sample.id"))

sample_table <- tibble(iid=gds_samples) %>%
    left_join(poplist, by="iid") %>%
    filter(pop %in% needed_labels)

cat("\nSample counts:\n")
print(sample_table %>% count(pop))

old1_ids <- sample_table %>% filter(pop == old1_label) %>% pull(iid)
old2_early_ids <- sample_table %>% filter(pop == old2_early_label) %>% pull(iid)
old2_late_ids <- sample_table %>% filter(pop == old2_late_label) %>% pull(iid)
modern_ids <- sample_table %>% filter(pop == modern_label) %>% pull(iid)

if (any(c(length(old1_ids), length(old2_early_ids), length(old2_late_ids), length(modern_ids)) == 0L)) {
    stop("One or more focal groups has zero samples after matching to the GDS.")
}

group_ids <- list(
    USA_old1 = old1_ids,
    USA_old2_early = old2_early_ids,
    USA_old2_late = old2_late_ids,
    USA_modern = modern_ids
)

keep_ids <- unlist(group_ids, use.names=FALSE)

seqResetFilter(gds, verbose=FALSE)
all_variant_ids <- seqGetData(gds, "variant.id")
n_variants <- length(all_variant_ids)

chromosome <- tryCatch(as.character(seqGetData(gds, "chromosome")), error=function(e) NULL)
position <- tryCatch(as.numeric(seqGetData(gds, "position")), error=function(e) NULL)
have_coordinates <- !is.null(chromosome) && !is.null(position) &&
    length(chromosome) == n_variants && length(position) == n_variants

cat("\n============================================================\n")
cat("A. Temporal allele retention\n")
cat("============================================================\n")

comparisons <- tribble(
    ~comparison, ~focal_group, ~recipient_group,
    "old1_to_modern", old1_label, modern_label,
    "old2_early_to_old2_late", old2_early_label, old2_late_label,
    "old2_early_to_modern", old2_early_label, modern_label,
    "old2_late_to_modern", old2_late_label, modern_label
)

retention_acc <- comparisons %>%
    mutate(
        observed_alleles=0,
        retained_alleles=0,
        absent_alleles=0,
        informative_alleles=0,
        informative_retained=0,
        informative_absent=0
    )

chunks <- split(
    seq_along(all_variant_ids),
    ceiling(seq_along(all_variant_ids) / chunk_size)
)

for (chunk_i in seq_along(chunks)) {
    idx <- chunks[[chunk_i]]
    variant_ids <- all_variant_ids[idx]

    cat(sprintf(
        "\rAllele chunk %d/%d SNPs %s-%s",
        chunk_i, length(chunks),
        format(min(idx), big.mark=","),
        format(max(idx), big.mark=",")
    ))

    seqResetFilter(gds, verbose=FALSE)
    seqSetFilter(
        gds,
        sample.id=keep_ids,
        variant.id=variant_ids,
        verbose=FALSE
    )

    gt <- seqGetData(gds, "genotype")
    dosage <- genotype_to_dosage(
        gt,
        n_samples=length(keep_ids),
        n_variants=length(variant_ids)
    )
    rm(gt)
    colnames(dosage) <- keep_ids

    stats_by_group <- lapply(group_ids, function(ids) {
        population_allele_counts(dosage[, ids, drop=FALSE])
    })

    for (i in seq_len(nrow(comparisons))) {
        focal_name <- comparisons$focal_group[i]
        recipient_name <- comparisons$recipient_group[i]

        rc <- retention_counts(
            stats_by_group[[focal_name]],
            stats_by_group[[recipient_name]],
            historical_maf_threshold
        )

        retention_acc$observed_alleles[i] <- retention_acc$observed_alleles[i] + rc$observed_alleles
        retention_acc$retained_alleles[i] <- retention_acc$retained_alleles[i] + rc$retained_alleles
        retention_acc$absent_alleles[i] <- retention_acc$absent_alleles[i] + rc$absent_alleles
        retention_acc$informative_alleles[i] <- retention_acc$informative_alleles[i] + rc$informative_alleles
        retention_acc$informative_retained[i] <- retention_acc$informative_retained[i] + rc$informative_retained
        retention_acc$informative_absent[i] <- retention_acc$informative_absent[i] + rc$informative_absent
    }

    rm(dosage, stats_by_group)
    gc(verbose=FALSE)
}

cat("\n")

retention_summary <- retention_acc %>%
    mutate(
        historical_maf_threshold=historical_maf_threshold,
        fraction_retained=retained_alleles / observed_alleles,
        informative_fraction_retained=informative_retained / informative_alleles
    ) %>%
    select(
        comparison,
        focal_group,
        recipient_group,
        historical_maf_threshold,
        observed_alleles,
        retained_alleles,
        absent_alleles,
        fraction_retained,
        informative_alleles,
        informative_retained,
        informative_absent,
        informative_fraction_retained
    )

cat("\nTemporal allele-retention summary:\n")
print(retention_summary, width=Inf)

write_csv(
    retention_summary,
    file.path(out_dir, "temporal_allele_retention_summary.csv")
)

cat("\n============================================================\n")
cat("B. Whole-genome IBS temporal continuity\n")
cat("============================================================\n")

ibs_variant_ids <- all_variant_ids

if (!is.null(ibs_max_snps) && length(ibs_variant_ids) > ibs_max_snps) {
    set.seed(1)
    ibs_variant_ids <- sort(sample(ibs_variant_ids, ibs_max_snps))
}

seqResetFilter(gds, verbose=FALSE)
seqSetFilter(
    gds,
    sample.id=keep_ids,
    variant.id=ibs_variant_ids,
    verbose=FALSE
)

gt <- seqGetData(gds, "genotype")
ibs_dosage <- genotype_to_dosage(
    gt,
    n_samples=length(keep_ids),
    n_variants=length(ibs_variant_ids)
)
rm(gt)
colnames(ibs_dosage) <- keep_ids

ibs_comparisons <- tribble(
    ~comparison, ~focal_group, ~recipient_group,
    "old1_to_modern", old1_label, modern_label,
    "old2_early_to_old2_late", old2_early_label, old2_late_label,
    "old2_early_to_modern", old2_early_label, modern_label,
    "old2_late_to_modern", old2_late_label, modern_label
)

pairwise_rows <- list()
row_i <- 0L

for (i in seq_len(nrow(ibs_comparisons))) {
    comparison_name <- ibs_comparisons$comparison[i]
    focal_name <- ibs_comparisons$focal_group[i]
    recipient_name <- ibs_comparisons$recipient_group[i]

    focal_ids <- group_ids[[focal_name]]
    recipient_ids <- group_ids[[recipient_name]]

    for (focal_id in focal_ids) {
        for (recipient_id in recipient_ids) {
            x <- pairwise_ibs_distance(
                ibs_dosage[, focal_id],
                ibs_dosage[, recipient_id]
            )

            row_i <- row_i + 1L
            pairwise_rows[[row_i]] <- tibble(
                comparison=comparison_name,
                focal_group=focal_name,
                recipient_group=recipient_name,
                focal_isolate=focal_id,
                recipient_isolate=recipient_id,
                ibs_distance=unname(x["distance"]),
                n_joint_snps=unname(x["n_joint"])
            )
        }
    }
}

pairwise_IBS <- bind_rows(pairwise_rows)

nearest_recipient <- pairwise_IBS %>%
    group_by(
        comparison,
        focal_group,
        recipient_group,
        focal_isolate
    ) %>%
    slice_min(
        order_by=ibs_distance,
        n=1,
        with_ties=FALSE
    ) %>%
    ungroup()

cat("\nNearest later/modern isolate for each focal isolate:\n")
print(nearest_recipient, n=Inf, width=Inf)

write_csv(
    pairwise_IBS,
    file.path(out_dir, "temporal_pairwise_IBS.csv")
)

write_csv(
    nearest_recipient,
    file.path(out_dir, "nearest_later_population_isolate_by_IBS.csv")
)

if (have_coordinates) {

    cat("\n============================================================\n")
    cat("C. Windowed temporal similarity\n")
    cat("============================================================\n")

    variant_index_lookup <- match(ibs_variant_ids, all_variant_ids)
    chr_ibs <- chromosome[variant_index_lookup]
    pos_ibs <- position[variant_index_lookup]

    window_table <- tibble(
        variant_index=seq_along(ibs_variant_ids),
        chromosome=chr_ibs,
        position=pos_ibs,
        window_start=floor((pos_ibs - 1) / window_size_bp) * window_size_bp + 1,
        window_end=floor((pos_ibs - 1) / window_size_bp) * window_size_bp + window_size_bp
    )

    windows <- window_table %>%
        group_by(chromosome, window_start, window_end) %>%
        summarise(
            indices=list(variant_index),
            n_snps_total=n(),
            .groups="drop"
        )

    reference_groups <- c(
        old1_label,
        old2_early_label,
        old2_late_label
    )

    mosaic_rows <- list()
    mosaic_i <- 0L

    for (w in seq_len(nrow(windows))) {
        idx <- windows$indices[[w]]

        for (modern_id in modern_ids) {
            distance_rows <- list()

            for (reference_group in reference_groups) {
                reference_ids <- group_ids[[reference_group]]

                tmp <- map_dfr(reference_ids, function(ref_id) {
                    x <- pairwise_ibs_distance(
                        ibs_dosage[idx, modern_id],
                        ibs_dosage[idx, ref_id]
                    )

                    tibble(
                        reference_group=reference_group,
                        reference_isolate=ref_id,
                        distance=unname(x["distance"]),
                        n_joint=unname(x["n_joint"])
                    )
                }) %>%
                    filter(n_joint >= min_snps_per_window_pair)

                if (nrow(tmp) > 0L) {
                    distance_rows[[reference_group]] <- tmp
                }
            }

            if (length(distance_rows) == 0L) next

            distances <- bind_rows(distance_rows)

            nearest_by_group <- distances %>%
                group_by(reference_group) %>%
                slice_min(order_by=distance, n=1, with_ties=FALSE) %>%
                ungroup()

            closest <- nearest_by_group %>%
                slice_min(order_by=distance, n=1, with_ties=FALSE)

            wide <- nearest_by_group %>%
                select(reference_group, distance) %>%
                pivot_wider(
                    names_from=reference_group,
                    values_from=distance,
                    names_prefix="distance_"
                )

            mosaic_i <- mosaic_i + 1L

            mosaic_rows[[mosaic_i]] <- bind_cols(
                tibble(
                    chromosome=windows$chromosome[w],
                    window_start=windows$window_start[w],
                    window_end=windows$window_end[w],
                    n_snps_total=windows$n_snps_total[w],
                    modern_isolate=modern_id,
                    closest_historical_group=closest$reference_group,
                    closest_historical_isolate=closest$reference_isolate,
                    closest_distance=closest$distance
                ),
                wide
            )
        }

        if (w %% 100 == 0L || w == nrow(windows)) {
            cat(sprintf("\rWindow %d/%d", w, nrow(windows)))
        }
    }

    cat("\n")

    if (length(mosaic_rows) > 0L) {
        windowed_similarity <- bind_rows(mosaic_rows)

        write_csv(
            windowed_similarity,
            file.path(
                out_dir,
                paste0(
                    "windowed_temporal_similarity_",
                    window_size_bp,
                    "bp.csv"
                )
            )
        )

        mosaic_summary <- windowed_similarity %>%
            count(
                modern_isolate,
                closest_historical_group,
                name="n_windows"
            ) %>%
            group_by(modern_isolate) %>%
            mutate(
                fraction_windows=n_windows / sum(n_windows)
            ) %>%
            ungroup()

        write_csv(
            mosaic_summary,
            file.path(out_dir, "windowed_temporal_similarity_summary.csv")
        )

        cat("\nWindowed temporal similarity summary:\n")
        print(mosaic_summary, n=Inf, width=Inf)
    }
}

cat("\n============================================================\n")
cat("Historical USA temporal persistence analysis complete\n")
cat("============================================================\n")
cat("\nResults written to: ", out_dir, "\n", sep="")
