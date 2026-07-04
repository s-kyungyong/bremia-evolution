################################################################################
# analysis_phenotype_monterey.R
#
# Phenotype analysis of Bremia lactucae isolates from Monterey county.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(cluster)
  library(Rtsne)
  library(pheatmap)
})

################################################################################
# Input
################################################################################

input_file  <- "phenotype_metadata.txt"

pheno_cols  <- 8:94
meta_cols   <- c(1:7, 95:103)

min_pheno_per_isolate_monterey <- 20
min_pairwise_shared_cultivars  <- 7
tsne_perplexity_max            <- 45
tsne_seed                      <- 1

################################################################################
# Helper functions
################################################################################

read_bremia_table <- function(path) {
  read.csv(
    file = path,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

convert_phenotypes <- function(pheno_raw,
                               score_map,
                               valid_states,
                               isolate_ids) {
  pheno_mat <- as.matrix(pheno_raw)
  pheno_mat[!pheno_mat %in% valid_states] <- NA
  
  numeric_mat <- matrix(
    score_map[as.character(pheno_mat)],
    nrow = nrow(pheno_mat),
    ncol = ncol(pheno_mat),
    dimnames = dimnames(pheno_mat)
  )
  
  storage.mode(numeric_mat) <- "numeric"
  rownames(numeric_mat) <- isolate_ids
  
  numeric_mat
}

summarize_observed_states <- function(pheno_raw, valid_states) {
  observed_raw <- sort(unique(na.omit(as.character(as.matrix(pheno_raw)))))
  
  pheno_mat <- as.matrix(pheno_raw)
  pheno_mat[!pheno_mat %in% valid_states] <- NA
  observed_valid <- sort(unique(na.omit(as.character(pheno_mat))))
  
  list(
    observed_raw = observed_raw,
    observed_valid = observed_valid,
    invalid_states = setdiff(observed_raw, valid_states)
  )
}

add_binomial_ci <- function(df, success_col, total_col) {
  df %>%
    rowwise() %>%
    mutate(
      ci_low = binom.test(.data[[success_col]], .data[[total_col]])$conf.int[1],
      ci_high = binom.test(.data[[success_col]], .data[[total_col]])$conf.int[2]
    ) %>%
    ungroup()
}

filter_by_pairwise_overlap <- function(X, min_shared = 10) {
  X_filt <- X
  
  repeat {
    obs <- !is.na(X_filt)
    shared_n <- obs %*% t(obs)
    diag(shared_n) <- Inf
    
    min_overlap <- apply(shared_n, 1, min)
    
    if (all(min_overlap >= min_shared)) break
    
    worst_id <- names(which.min(min_overlap))
    X_filt <- X_filt[rownames(X_filt) != worst_id, , drop = FALSE]
  }
  
  X_filt
}

run_tsne_from_distance <- function(Dmat, seed = 1, perplexity_max = 45) {
  set.seed(seed)
  
  perplexity <- min(perplexity_max, floor((nrow(Dmat) - 1) / 3))
  
  Rtsne(
    as.dist(Dmat),
    is_distance = TRUE,
    perplexity = perplexity,
    theta = 0.5,
    check_duplicates = FALSE
  )$Y
}

dist_to_center <- function(x, center, min_overlap = 10) {
  keep <- !is.na(x) & !is.na(center)
  if (sum(keep) < min_overlap) return(NA_real_)
  mean(abs(x[keep] - center[keep]) / 4)
}

define_b1_group <- function(tsne_df,
                            X,
                            year_min,
                            year_max,
                            mating_type = "B1",
                            seed_quantile = 0.80,
                            expansion_quantile = 0.95,
                            min_overlap = 10) {
  seed_ids <- tsne_df %>%
    filter(
      mating.type == mating_type,
      Year.listed >= year_min,
      Year.listed <= year_max
    ) %>%
    pull(ID)
  
  center0 <- colMeans(X[seed_ids, , drop = FALSE], na.rm = TRUE)
  
  seed_dist <- apply(
    X[seed_ids, , drop = FALSE],
    1,
    dist_to_center,
    center = center0,
    min_overlap = min_overlap
  )
  
  core_ids <- names(seed_dist)[
    seed_dist <= quantile(seed_dist, seed_quantile, na.rm = TRUE)
  ]
  
  center <- colMeans(X[core_ids, , drop = FALSE], na.rm = TRUE)
  
  all_dist <- apply(
    X,
    1,
    dist_to_center,
    center = center,
    min_overlap = min_overlap
  )
  
  cutoff <- quantile(all_dist[rownames(X) %in% core_ids], expansion_quantile, na.rm = TRUE)
  
  expanded_ids <- tsne_df %>%
    mutate(distance_to_group = all_dist[ID]) %>%
    filter(mating.type == mating_type, distance_to_group <= cutoff) %>%
    pull(ID)
  
  list(
    seed_ids = seed_ids,
    core_ids = core_ids,
    expanded_ids = expanded_ids,
    center = center,
    distance = all_dist,
    cutoff = cutoff
  )
}

compare_groups <- function(X,
                           meta,
                           group_col,
                           group1,
                           group2,
                           min_n1 = 5,
                           min_n2 = 5) {
  res <- lapply(seq_len(ncol(X)), function(j) {
    x <- X[, j]
    g <- meta[[group_col]]
    
    keep <- !is.na(x) & g %in% c(group1, group2)
    x <- x[keep]
    g <- factor(g[keep], levels = c(group1, group2))
    
    if (sum(g == group1) < min_n1 || sum(g == group2) < min_n2) {
      return(NULL)
    }
    
    data.frame(
      Cultivar = colnames(X)[j],
      group1 = group1,
      group2 = group2,
      n_group1 = sum(g == group1),
      n_group2 = sum(g == group2),
      mean_group1 = mean(x[g == group1]),
      mean_group2 = mean(x[g == group2]),
      delta_group2_minus_group1 = mean(x[g == group2]) - mean(x[g == group1]),
      p_value = wilcox.test(x ~ g)$p.value
    )
  })
  
  bind_rows(res) %>%
    mutate(FDR = p.adjust(p_value, method = "BH")) %>%
    arrange(desc(abs(delta_group2_minus_group1)))
}

################################################################################
# Load and convert phenotype data
################################################################################

score_map <- c("-" = 0, "(-)" = 1, "%" = 2, "(+)" = 3, "+" = 4)
valid_states <- names(score_map)

data <- read_bremia_table(input_file)

names(data) <- make.names(names(data))

pheno_raw <- data[, pheno_cols, drop = FALSE]
metadata <- data[, meta_cols, drop = FALSE]

rownames(metadata) <- data$Unique.ID

metadata <- metadata %>%
  mutate(
    isolate_id = rownames(.),
    region = case_when(
      Country == "United States" ~ "USA",
      Continent == "Europe" ~ "Europe",
      TRUE ~ NA_character_
    )
  )

state_summary <- summarize_observed_states(pheno_raw, valid_states)
print(state_summary$observed_raw)
print(state_summary$observed_valid)
print(state_summary$invalid_states)

numeric_data <- convert_phenotypes(
  pheno_raw = pheno_raw,
  score_map = score_map,
  valid_states = valid_states,
  isolate_ids = data$Unique.ID
)

################################################################################
# Mating type dynamics: North America, CA/AZ focus
################################################################################

mt_df <- metadata %>%
  mutate(
    mating.type = trimws(Mating.type),
    mating.type = factor(mating.type, levels = c("B1", "B2", "Self"))
  ) %>%
  filter(
    Continent == "North America",
    State %in% c("CA", "AZ"),
    mating.type %in% c("B1", "B2", "Self"),
    !is.na(Year.listed)
  )

mt_state_year <- mt_df %>%
  count(State, Year.listed, mating.type, name = "n") %>%
  group_by(State, Year.listed) %>%
  mutate(
    year_n = sum(n),
    freq = n / year_n
  ) %>%
  ungroup()

mt_state_year_filtered <- mt_state_year %>%
  filter(year_n >= 10)

p_mating_state <- ggplot(mt_state_year_filtered, aes(Year.listed, freq, fill = mating.type)) +
  geom_col(position = "fill") +
  facet_wrap(~ State) +
  theme_classic() +
  labs(
    x = "Year",
    y = "Mating type proportion",
    fill = "Mating type"
  )

print(p_mating_state)

mt_b1b2 <- mt_df %>%
  filter(mating.type %in% c("B1", "B2"))

tab_state_mating <- table(mt_b1b2$State, mt_b1b2$mating.type)
print(tab_state_mating)
print(fisher.test(tab_state_mating))

################################################################################
# CA county-level B1/B2 dynamics
################################################################################

ca_county_year <- mt_b1b2 %>%
  filter(State == "CA", !is.na(County), !is.na(Year.listed)) %>%
  group_by(County, Year.listed) %>%
  summarise(
    n_total = n(),
    n_B1 = sum(mating.type == "B1"),
    prop_B1 = n_B1 / n_total,
    .groups = "drop"
  ) %>%
  filter(n_total >= 5) %>%
  add_binomial_ci("n_B1", "n_total")

county_totals <- ca_county_year %>%
  group_by(County) %>%
  summarise(total_n = sum(n_total), .groups = "drop") %>%
  mutate(County_label = paste0(County, " (n=", total_n, ")"))

ca_county_plot_df <- ca_county_year %>%
  inner_join(county_totals, by = "County")

p_ca_county <- ggplot(ca_county_plot_df, aes(Year.listed, prop_B1)) +
  geom_point(aes(size = n_total), alpha = 0.8) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, alpha = 0.5) +
  scale_size_continuous(
    name = "Number of isolates",
    breaks = c(10, 20, 40, 60, 80),
    range = c(2, 8)
  ) +
  geom_line() +
  facet_wrap(~ County_label) +
  theme_classic() +
  labs(
    x = "Year",
    y = "B1 proportion",
    size = "Number of isolates"
  )

print(p_ca_county)

################################################################################
# Monterey County B1 frequency over time
################################################################################

monterey_mt <- mt_b1b2 %>%
  filter(State == "CA", County == "Monterey", !is.na(Year.listed)) %>%
  group_by(Year.listed) %>%
  summarise(
    n_total = n(),
    n_B1 = sum(mating.type == "B1"),
    prop_B1 = n_B1 / n_total,
    .groups = "drop"
  ) %>%
  filter(n_total >= 5) %>%
  add_binomial_ci("n_B1", "n_total")

mean_B1 <- sum(monterey_mt$n_B1) / sum(monterey_mt$n_total)

p_monterey_mt <- ggplot(monterey_mt, aes(Year.listed, prop_B1)) +
  geom_hline(yintercept = mean_B1, linetype = "dashed") +
  geom_point(aes(size = n_total)) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3) +
  geom_line() +
  scale_size_continuous(
    name = "Number of isolates",
    breaks = c(10, 20, 40, 60, 80),
    range = c(2, 8)
  ) +
  theme_classic() +
  labs(
    x = "Year",
    y = "B1 proportion in Monterey"
  )

print(p_monterey_mt)

################################################################################
# Monterey isolates with mating type + phenotype
################################################################################

meta_mon <- metadata %>%
  mutate(
    ID = as.character(Unique.ID),
    mating.type = trimws(Mating.type),
    mating.type = factor(mating.type, levels = c("B1", "B2", "Self"))
  ) %>%
  filter(
    State == "CA",
    County == "Monterey",
    mating.type %in% c("B1", "B2", "Self")
  )

rownames(meta_mon) <- meta_mon$ID

X_mon <- numeric_data[meta_mon$ID, , drop = FALSE]

keep_mon <- rowSums(!is.na(X_mon)) >= 15
X_mon <- X_mon[keep_mon, , drop = FALSE]
meta_mon <- meta_mon[rownames(X_mon), , drop = FALSE]

print(dim(X_mon))
print(table(meta_mon$mating.type))

################################################################################
# Monterey phenotype heatmap
################################################################################

X_heat <- X_mon
meta_heat <- meta_mon

keep_rows <- rowSums(!is.na(X_heat)) >= 15
keep_cols <- colSums(!is.na(X_heat)) >= 20

X_heat <- X_heat[keep_rows, keep_cols, drop = FALSE]
meta_heat <- meta_heat[rownames(X_heat), , drop = FALSE]

row_order_by_meta <- order(meta_heat$Year.listed, meta_heat$mating.type)

X_plot <- X_heat[row_order_by_meta, , drop = FALSE]
meta_plot <- meta_heat[row_order_by_meta, , drop = FALSE]

annotation_row <- data.frame(
  Year = meta_plot$Year.listed,
  MatingType = meta_plot$mating.type
)

rownames(annotation_row) <- rownames(meta_plot)

D_heat <- daisy(X_plot, metric = "gower")
hc_heat <- hclust(D_heat, method = "ward.D2")
row_order_hclust <- hc_heat$order

pheatmap(
  X_plot[row_order_hclust, ],
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = annotation_row[row_order_hclust, ],
  show_rownames = FALSE,
  na_col = "grey90"
)

################################################################################
# Monterey phenotype distance matrix
################################################################################

X_mon_filt <- numeric_data[meta_mon$ID, , drop = FALSE]

keep <- rowSums(!is.na(X_mon_filt)) >= min_pheno_per_isolate_monterey
X_mon_filt <- X_mon_filt[keep, , drop = FALSE]
meta_mon_filt <- meta_mon[rownames(X_mon_filt), , drop = FALSE]

X_mon_filt <- filter_by_pairwise_overlap(
  X_mon_filt,
  min_shared = min_pairwise_shared_cultivars
)

meta_mon_filt <- meta_mon_filt[rownames(X_mon_filt), , drop = FALSE]

D_mon <- daisy(X_mon_filt, metric = "gower")
Dmat_mon <- as.matrix(D_mon)

obs <- !is.na(X_mon_filt)
shared_n <- obs %*% t(obs)

print(summary(as.vector(shared_n[upper.tri(shared_n)])))

hist(
  shared_n[upper.tri(shared_n)],
  breaks = 40,
  xlab = "Shared cultivars",
  main = ""
)

cat("Number of Monterey isolates before filtering:", nrow(numeric_data[meta_mon$ID, , drop = FALSE]), "\n")
cat("Number of Monterey isolates retained:", nrow(X_mon_filt), "\n")
cat("Number of cultivars before filtering:", ncol(numeric_data[meta_mon$ID, , drop = FALSE]), "\n")
cat("Number of cultivars retained:", ncol(X_mon_filt), "\n")
print(table(meta_mon_filt$mating.type))

################################################################################
# Monterey t-SNE and PCoA
################################################################################

tsne_mon <- run_tsne_from_distance(
  Dmat = Dmat_mon,
  seed = tsne_seed,
  perplexity_max = tsne_perplexity_max
)

meta_mon_filt_no_id <- meta_mon_filt %>%
  select(-any_of("ID"))

tsne_mon_df <- data.frame(
  tSNE1 = tsne_mon[, 1],
  tSNE2 = tsne_mon[, 2],
  ID = rownames(Dmat_mon),
  meta_mon_filt_no_id,
  check.names = FALSE
) %>%
  mutate(
    Year.listed = as.integer(Year.listed),
    mating.type = factor(mating.type, levels = c("B1", "B2", "Self"))
  )

p_tsne_mating <- ggplot(tsne_mon_df, aes(tSNE1, tSNE2, color = mating.type)) +
  geom_point(size = 1.5, alpha = 0.8) +
  theme_classic() +
  labs(x = "tSNE1", y = "tSNE2", color = "Mating type")

print(p_tsne_mating)

year_levels <- sort(unique(na.omit(tsne_mon_df$Year.listed)))

tsne_by_year_df <- tidyr::crossing(
  plot_year = year_levels,
  tsne_mon_df
) %>%
  mutate(
    in_panel_year = Year.listed == plot_year
  )

p_tsne_by_year <- ggplot(tsne_by_year_df, aes(tSNE1, tSNE2)) +
  geom_point(
    data = filter(tsne_by_year_df, !in_panel_year),
    color = "grey85",
    size = 0.6,
    alpha = 0.25
  ) +
  geom_point(
    data = filter(tsne_by_year_df, in_panel_year),
    aes(color = mating.type),
    size = 1.3,
    alpha = 0.9
  ) +
  facet_wrap(~ plot_year, ncol = 5) +
  theme_classic() +
  labs(x = "tSNE1", y = "tSNE2", color = "Mating type")

print(p_tsne_by_year)

pcoa_mon <- cmdscale(as.dist(Dmat_mon), k = 2, eig = TRUE)

pcoa_mon_df <- data.frame(
  PCoA1 = pcoa_mon$points[, 1],
  PCoA2 = pcoa_mon$points[, 2],
  ID = rownames(Dmat_mon),
  meta_mon_filt_no_id,
  check.names = FALSE
)

eig_mon <- pcoa_mon$eig
var_exp_mon <- eig_mon[eig_mon > 0] / sum(eig_mon[eig_mon > 0])
print(var_exp_mon[1:10])

p_pcoa_mating <- ggplot(pcoa_mon_df, aes(PCoA1, PCoA2, color = mating.type)) +
  geom_point(size = 1.5, alpha = 0.8) +
  theme_classic() +
  labs(color = "Mating type")

print(p_pcoa_mating)

################################################################################
# Define B1-associated phenotype groups
################################################################################

X_all <- X_mon_filt[tsne_mon_df$ID, , drop = FALSE]

b1_1 <- define_b1_group(
  tsne_df = tsne_mon_df,
  X = X_all,
  year_min = 2014,
  year_max = 2019
)

b1_2 <- define_b1_group(
  tsne_df = tsne_mon_df,
  X = X_all,
  year_min = 2024,
  year_max = 2025
)

expanded_b1_1_ids <- b1_1$expanded_ids
expanded_b1_2_ids <- b1_2$expanded_ids

tsne_mon_df <- tsne_mon_df %>%
  mutate(
    dist_B1_1 = b1_1$distance[ID],
    dist_B1_2 = b1_2$distance[ID]
  )

print(
  tsne_mon_df %>%
    filter(ID %in% expanded_b1_1_ids) %>%
    count(Year.listed, mating.type) %>%
    arrange(Year.listed)
)

print(
  tsne_mon_df %>%
    filter(ID %in% expanded_b1_2_ids) %>%
    count(Year.listed, mating.type) %>%
    arrange(Year.listed)
)

p_b1_1 <- ggplot(tsne_mon_df, aes(tSNE1, tSNE2)) +
  geom_point(color = "grey70", size = 1.2, alpha = 0.7) +
  geom_point(
    data = subset(tsne_mon_df, ID %in% expanded_b1_1_ids),
    color = "red",
    size = 1.8
  ) +
  geom_point(
    data = subset(tsne_mon_df, ID %in% b1_1$core_ids),
    color = "blue",
    size = 1.2
  ) +
  theme_classic() +
  labs(title = "B1-1", x = "tSNE1", y = "tSNE2")

p_b1_2 <- ggplot(tsne_mon_df, aes(tSNE1, tSNE2)) +
  geom_point(color = "grey70", size = 1.2, alpha = 0.7) +
  geom_point(
    data = subset(tsne_mon_df, ID %in% expanded_b1_2_ids),
    color = "red",
    size = 1.8
  ) +
  geom_point(
    data = subset(tsne_mon_df, ID %in% b1_2$core_ids),
    color = "blue",
    size = 1.2
  ) +
  theme_classic() +
  labs(title = "B1-2", x = "tSNE1", y = "tSNE2")

p_b1_overlay <- ggplot(tsne_mon_df, aes(tSNE1, tSNE2)) +
  geom_point(color = "grey70", size = 1.2, alpha = 0.7) +
  geom_point(
    data = subset(tsne_mon_df, ID %in% expanded_b1_1_ids),
    color = "red",
    size = 1.2
  ) +
  geom_point(
    data = subset(tsne_mon_df, ID %in% expanded_b1_2_ids),
    color = "blue",
    size = 1.2
  ) +
  theme_classic() +
  labs(x = "tSNE1", y = "tSNE2")

print(p_b1_1)
print(p_b1_2)
print(p_b1_overlay)

################################################################################
# Compare key cultivars across B1-1, B1-2, and time-matched B2 groups
################################################################################

X_cmp <- X_mon_filt
meta_cmp <- meta_mon_filt[rownames(X_cmp), , drop = FALSE]

meta_cmp <- meta_cmp %>%
  mutate(
    comparison_group = case_when(
      ID %in% expanded_b1_1_ids ~ "B1-1",
      ID %in% expanded_b1_2_ids ~ "B1-2",
      mating.type == "B2" & Year.listed >= 2014 & Year.listed <= 2019 ~ "B2_2014_2019",
      mating.type == "B2" & Year.listed >= 2023 & Year.listed <= 2025 ~ "B2_2023_2025",
      TRUE ~ NA_character_
    )
  )

b1_1_b1_2_assoc <- compare_groups(
  X_cmp, meta_cmp, "comparison_group",
  "B1-1", "B1-2",
  min_n1 = 5,
  min_n2 = 5
)

b1_1_b2_assoc <- compare_groups(
  X_cmp, meta_cmp, "comparison_group",
  "B2_2014_2019", "B1-1",
  min_n1 = 10,
  min_n2 = 5
)

b1_2_b2_assoc <- compare_groups(
  X_cmp, meta_cmp, "comparison_group",
  "B2_2023_2025", "B1-2",
  min_n1 = 10,
  min_n2 = 5
)

key_cultivars_all <- unique(c(
  b1_1_b1_2_assoc %>% filter(abs(delta_group2_minus_group1) > 2) %>% pull(Cultivar),
  b1_1_b2_assoc %>% filter(abs(delta_group2_minus_group1) > 2) %>% pull(Cultivar),
  b1_2_b2_assoc %>% filter(abs(delta_group2_minus_group1) > 2) %>% pull(Cultivar)
))

print(key_cultivars_all)

plot_long <- as.data.frame(X_cmp[, key_cultivars_all, drop = FALSE]) %>%
  mutate(
    ID = rownames(X_cmp),
    comparison_group = meta_cmp$comparison_group
  ) %>%
  filter(!is.na(comparison_group)) %>%
  pivot_longer(
    cols = all_of(key_cultivars_all),
    names_to = "Cultivar",
    values_to = "score"
  ) %>%
  filter(!is.na(score))

summary_df <- plot_long %>%
  group_by(comparison_group, Cultivar) %>%
  summarise(
    n = n(),
    mean_score = mean(score),
    .groups = "drop"
  )

heat_mat <- summary_df %>%
  select(comparison_group, Cultivar, mean_score) %>%
  pivot_wider(
    names_from = comparison_group,
    values_from = mean_score
  ) %>%
  as.data.frame()

rownames(heat_mat) <- heat_mat$Cultivar
heat_mat$Cultivar <- NULL
heat_mat <- as.matrix(heat_mat)

heat_mat <- heat_mat[, c(
  "B2_2014_2019",
  "B1-1",
  "B2_2023_2025",
  "B1-2"
), drop = FALSE]

pheatmap(
  heat_mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  scale = "none",
  na_col = "grey90",
  main = "Virulence profiles of B1 groups and time-matched B2"
)

################################################################################
# Temporal phenotype shifts: all cultivars
################################################################################

focus_cultivars_all <- colnames(numeric_data)

X_time_all <- numeric_data[, focus_cultivars_all, drop = FALSE]
meta_time_all <- metadata[rownames(X_time_all), , drop = FALSE]

pheno_long_all <- as.data.frame(X_time_all) %>%
  mutate(
    ID = rownames(.),
    Year = meta_time_all$Year.listed,
    State = meta_time_all$State,
    mating.type = trimws(meta_time_all$Mating.type),
    Group = case_when(
      ID %in% expanded_b1_1_ids ~ "B1-1",
      ID %in% expanded_b1_2_ids ~ "B1-2",
      mating.type == "B2" & State == "CA" ~ "CA B2",
      mating.type == "B2" & State == "AZ" ~ "AZ B2",
      TRUE ~ NA_character_
    )
  ) %>%
  pivot_longer(
    cols = all_of(focus_cultivars_all),
    names_to = "Cultivar",
    values_to = "Score"
  ) %>%
  filter(!is.na(Score), !is.na(Group), !is.na(Year))


valid_group_cultivars_all <- pheno_long_all %>%
  group_by(Cultivar, Group) %>%
  summarise(
    n_total = n(),
    n_years = n_distinct(Year),
    .groups = "drop"
  ) %>%
  filter(
    Group %in% c("CA B2", "AZ B2", "B1-1", "B1-2"),
    case_when(
      Group %in% c("CA B2", "AZ B2") ~ n_total >= 20 & n_years >= 4,
      Group %in% c("B1-1", "B1-2") ~ n_total >= 2,
      TRUE ~ FALSE
    )
  )

valid_cultivars_all <- valid_group_cultivars_all %>%
  count(Cultivar, name = "n_groups") %>%
  filter(n_groups == 4) %>%
  pull(Cultivar)


b2_year_all <- pheno_long_all %>%
  filter(Group %in% c("CA B2", "AZ B2")) %>%
  group_by(Cultivar, Year, Group) %>%
  summarise(
    n = n(),
    mean_score = mean(Score),
    se = sd(Score) / sqrt(n),
    .groups = "drop"
  )

valid_group_cultivars_all <- pheno_long_all %>%
  group_by(Cultivar, Group) %>%
  summarise(
    n_total = n(),
    n_years = n_distinct(Year),
    .groups = "drop"
  ) %>%
  filter(
    Group %in% c("CA B2", "AZ B2", "B1-1", "B1-2"),
    case_when(
      Group %in% c("CA B2", "AZ B2") ~ n_total >= 20 & n_years >= 4,
      Group %in% c("B1-1", "B1-2") ~ n_total >= 2,
      TRUE ~ FALSE
    )
  )

valid_cultivars_all <- valid_group_cultivars_all %>%
  count(Cultivar, name = "n_groups") %>%
  filter(n_groups == 4) %>%
  pull(Cultivar)

b2_year_plot_all <- b2_year_all %>%
  filter(n >= 5, Cultivar %in% valid_cultivars_all)

b1_year_all <- pheno_long_all %>%
  filter(Group %in% c("B1-1", "B1-2")) %>%
  group_by(Cultivar, Year, Group) %>%
  summarise(
    n = n(),
    mean_score = mean(Score),
    se = sd(Score) / sqrt(n),
    .groups = "drop"
  ) %>%
  filter(n >= 2, Cultivar %in% valid_cultivars_all)

p_temporal_smooth_all <- ggplot() +
  geom_smooth(
    data = b2_year_plot_all,
    aes(Year, mean_score, color = Group, fill = Group),
    method = "loess",
    se = TRUE,
    linewidth = 0.75,
    alpha = 0.15,
    span = 0.8
  ) +
  geom_point(
    data = b1_year_all,
    aes(Year, mean_score, color = Group, size = n),
    alpha = 0.95
  ) +
  facet_wrap(~ Cultivar, ncol = 6) +
  coord_cartesian(ylim = c(0, 4)) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 7),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  ) +
  labs(
    x = "Year",
    y = "Mean infection score",
    color = NULL,
    fill = NULL,
    size = "n isolates"
  )

p_temporal_lines_all <- ggplot() +
  geom_line(
    data = b2_year_plot_all,
    aes(Year, mean_score, color = Group, group = Group),
    linewidth = 0.7,
    alpha = 0.7
  ) +
  geom_point(
    data = b2_year_plot_all,
    aes(Year, mean_score, color = Group, size = n),
    alpha = 0.6
  ) +
  geom_point(
    data = b1_year_all,
    aes(Year, mean_score, color = Group, size = n),
    alpha = 0.95
  ) +
  facet_wrap(~ Cultivar, ncol = 6) +
  coord_cartesian(ylim = c(0, 4)) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 7),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  ) +
  labs(
    x = "Year",
    y = "Mean infection score",
    color = NULL,
    size = "n isolates"
  )

print(p_temporal_smooth_all)
print(p_temporal_lines_all)




supp_temporal_stats_all <- pheno_long_all %>%
  filter(Cultivar %in% valid_cultivars_all) %>%
  group_by(Cultivar, Year, Group) %>%
  summarise(
    n = n(),
    mean_score = mean(Score),
    sd_score = sd(Score),
    se_score = sd_score / sqrt(n),
    ci_low = mean_score - qt(0.975, df = n - 1) * se_score,
    ci_high = mean_score + qt(0.975, df = n - 1) * se_score,
    median_score = median(Score),
    q25_score = quantile(Score, 0.25),
    q75_score = quantile(Score, 0.75),
    .groups = "drop"
  ) %>%
  mutate(
    ci_low = pmax(ci_low, 0),
    ci_high = pmin(ci_high, 4)
  ) %>%
  arrange(Cultivar, Group, Year)

supp_temporal_stats_all <- bind_rows(
  b2_year_plot_all,
  b1_year_all
) %>%
  mutate(
    ci_low = ifelse(n >= 2, ci_low, NA_real_),
    ci_high = ifelse(n >= 2, ci_high, NA_real_)
  ) %>%
  arrange(Cultivar, Group, Year)

write.csv(
  supp_temporal_stats_all,
  file = "Table_SX_temporal_phenotype_summary_all_cultivars.csv",
  row.names = FALSE
)
