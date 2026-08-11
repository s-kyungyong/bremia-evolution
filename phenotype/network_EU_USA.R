#!/usr/bin/env Rscript

################################################################################
# analyze_pairwise_virulence_coupling.R
#
# Pairwise phenotype-coupling analysis for Bremia lactucae.
#
# Main workflow:
#
#   1. Load and binary-encode phenotype data
#   2. Annotate differential cultivars by known/postulated resistance genes
#   3. Calculate pairwise phi + state-balance statistics
#   4. Build full-history pairwise table by region
#   5. Global phi-vs-balance landscape
#   6. Basic QC
#   7. Phi and state balance by region and Dm-annotation category
#   8. Summary table for each annotation category
#   9. Network visualization, with edges colored by annotation category
#  10. Temporal analysis module for ANY two cultivars in ONE region
#
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(DescTools)
  library(igraph)
  library(ggrepel)
  library(patchwork)
})

################################################################################
# 0. Settings
################################################################################

INPUT_FILE <- "../US_vs_EU/phenotype_metadata.txt"
OUTPUT_DIR <- "pairwise_virulence_results"
dir.create(OUTPUT_DIR, showWarnings = FALSE)

REGIONS <- c("Europe", "USA")

# Initial full-history coverage floor.
# Keep this relatively permissive so the master table remains broadly useful.
MIN_PAIR_N <- 30

# Manuscript-level pair filter used consistently in Sections 7 and 8.
DM_ANALYSIS_MIN_N <- 200
DM_ANALYSIS_MIN_ABS_PHI <- 0.10

# Default network thresholds.
NETWORK_MIN_N <- 200
NETWORK_MIN_ABS_PHI <- 0.30
NETWORK_MIN_BALANCE <- 0.40

# Minimum pairwise-complete isolates per year for temporal plots/tests.
MIN_YEAR_N <- 20

################################################################################
# 1. Load and encode phenotype data
################################################################################

dat <- read.delim(
  INPUT_FILE,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

names(dat) <- make.names(names(dat), unique = TRUE)

stopifnot(
  all(c("Unique.ID", "Country", "Continent", "Year.listed") %in% names(dat)),
  !anyDuplicated(dat$Unique.ID)
)

PHENO_COLS <- 8:94

score_map <- c(
  "-"   = 0,
  "(-)" = 1,
  "%"   = 2,
  "(+)" = 3,
  "+"   = 4
)

region <- ifelse(
  dat$Country == "United States",
  "USA",
  ifelse(dat$Continent == "Europe", "Europe", NA_character_)
)

keep_region <- region %in% REGIONS

pheno_raw <- as.matrix(dat[, PHENO_COLS, drop = FALSE])
rownames(pheno_raw) <- dat$Unique.ID
pheno_raw[!pheno_raw %in% names(score_map)] <- NA_character_

X_ord <- matrix(
  score_map[as.character(pheno_raw)],
  nrow = nrow(pheno_raw),
  ncol = ncol(pheno_raw),
  dimnames = dimnames(pheno_raw)
)
storage.mode(X_ord) <- "numeric"
X_ord <- X_ord[keep_region, , drop = FALSE]

meta <- data.frame(
  isolate_id = dat$Unique.ID[keep_region],
  region = factor(region[keep_region], levels = REGIONS),
  year = suppressWarnings(as.numeric(dat$Year.listed[keep_region])),
  stringsAsFactors = FALSE,
  row.names = dat$Unique.ID[keep_region]
)

# Binary phenotype used in all analyses below:
# 0 = avirulent: - or (-)
# 1 = virulent:   + or (+)
# % remains NA.
X_bin <- matrix(
  NA_real_,
  nrow = nrow(X_ord),
  ncol = ncol(X_ord),
  dimnames = dimnames(X_ord)
)
X_bin[X_ord %in% c(0, 1)] <- 0
X_bin[X_ord %in% c(3, 4)] <- 1

stopifnot(
  identical(rownames(X_ord), rownames(meta)),
  identical(rownames(X_bin), rownames(meta))
)

message(
  "Loaded ", nrow(X_bin), " isolates x ", ncol(X_bin),
  " cultivars. Europe=", sum(meta$region == "Europe"),
  ", USA=", sum(meta$region == "USA"), "."
)

################################################################################
# 2. Known/postulated resistance-gene annotation
################################################################################

dm_annotation <- tribble(
  ~cultivar,                  ~gene_set,
  "lednicky",                 "Dm1",
  "UCDM2",                    "Dm2",
  "Dandie",                   "Dm3",
  "R4T57D",                   "Dm4",
  "Valmaine",                 "Dm5/8",
  "Sabine",                   "Dm6",
  "LSE57.15",                 "Dm7",
  "UC.DM10",                   "Dm10",
  "Capitan",                  "Dm11",
  "HildeII",                  "Dm12",
  "Pennlake",                 "Dm13",
  "UCDM14",                   "Dm14",
  "NunDm15..UC.DM15.",        "Dm15",
  "CGDm16",                   "Dm16",
  "NunDm17",                  "Dm17/25",
  "Colorado",                 "Dm18",
  "Ninja",                    "Dm3;Dm4;Dm11;Dm36/37",
  "Discovery",                "Dm7;Dm36/37",
  "FrRsal.1",                 "Dm36/37",
  "Argeles",                  "Dm24/38",
  "RYZ2164",                  "Dm17/25",
  "RYZ910457",                "Dm52",
  "Bedford",                  "Dm53",
  "Balesta",                  "Dm54",
  "Bellissimo",               "n5",
  "Bartoli",                  "Dm55",
  "Kigalie",                  "Dm11;Dm57",
  "Design",                   "Dm56",
  "Kibrille",                 "Dm11;Dm57",
  "RYZ20007",                 "Dm11;Dm58",
  "Bataille",                 "Dm59",
  "UC12103",                  "Dm62;Dm63",
  "VIAE",                     "Dm3;Dm7;R20",
  "Fenston",                  "R65",
  "Alpha",                    "Dm1;Dm5/8",
  "Amanda",                   "Dm2;Dm4",
  "Amplus",                   "Dm2;Dm4;R40",
  "Avondefiance",             "Dm6;Dm5/8",
  "BGBH",                     "Dm4;Dm10",
  "Blondine",                 "Dm1;Dm18",
  "Calmar",                   "Dm7;Dm5/8;Dm13",
  "Climax",                   "Dm0",
  "Diana",                    "Dm1;Dm3;Dm7;Dm5/8",
  "El.Dorado",                "Dm18",
  "El.Toro",                  "Dm13",
  "Empire",                   "Dm13",
  "Femke",                    "Dm11",
  "Fila",                     "Dm2;Dm11",
  "G.Winterkonig",            "Dm4;Dm13;Dm14",
  "GBA",                      "Dm8;Dm9",
  "GL66",                     "Dm7",
  "Hilde.x.serriola",         "Dm11",
  "Kinemontepas",             "Dm10;Dm13;Dm16",
  "Kordaat",                  "Dm1;Dm3;Dm4",
  "Kwiek",                    "Dm3;Dm4",
  "Lobjoits",                 "Dm0",
  "LS.102",                   "Dm17/25",
  "LSE.18",                   "Dm16",
  "Mariska",                  "Dm18",
  "Mesa",                     "Dm7;Dm13",
  "Mildura",                  "Dm1;Dm3",
  "Mondian",                  "Dm11",
  "Nun.Dexter",               "Dm16",
  "PIVT1309",                 "Dm15",
  "Portato",                  "Dm1;Dm2;Dm7",
  "R32",                      "R32;Dm18",
  "Riba",                     "Dm1;Dm2",
  "Saffier",                  "Dm1;Dm3;Dm7;Dm16",
  "Salinas",                  "Dm5/8;Dm7;Dm13",
  "Salvius",                  "Dm17/25",
  "Saravia",                  "R31",
  "Sea.Green",                "Dm10",
  "Succrine",                 "Dm5/8;Dm10",
  "Target",                   "Dm5/8;Dm11;Dm13",
  "Valverde",                 "Dm5/8",
  "Van.75",                   "Dm7;Dm10;Dm13",
  "Vanguard",                 "Dm7;Dm10;Dm13",
  "Winterhaven",              "Dm7;Dm10;Dm13",
  "Cobham.Green",     NA_character_,
  "Green.Towers",     NA_character_,
  "Celtuce",          NA_character_,
  "FAR",              NA_character_,
  "Garwick",          NA_character_,
  "Kares",            NA_character_,
  "Parella",          NA_character_,
  "Rapide",           NA_character_,
  "Rob",              NA_character_
)

################################################################################
# Cultivar-name audit
################################################################################

pheno_cultivars <- colnames(X_bin)
annotation_cultivars <- dm_annotation$cultivar

# Phenotype cultivars that do not have a matching annotation name
missing_annotation <- setdiff(
  pheno_cultivars,
  annotation_cultivars
)

# Annotation names that do not match any phenotype column
missing_phenotype <- setdiff(
  annotation_cultivars,
  pheno_cultivars
)

cat("\nPhenotype cultivars without annotation match:\n")
print(missing_annotation)

cat("\nAnnotation entries without phenotype-column match:\n")
print(missing_phenotype)

cat(
  "\nMatched:",
  length(intersect(pheno_cultivars, annotation_cultivars)),
  "of", length(pheno_cultivars),
  "phenotype cultivars\n"
)

###############################################################################


dm_lookup <- setNames(dm_annotation$gene_set, dm_annotation$cultivar)

get_genes <- function(cultivar) {
  x <- unname(dm_lookup[cultivar])
  if (length(x) == 0 || is.na(x) || x == "") return(character(0))
  strsplit(x, ";", fixed = TRUE)[[1]]
}

classify_dm_relationship <- function(c1, c2) {
  g1 <- get_genes(c1)
  g2 <- get_genes(c2)
  
  if (length(g1) == 0 || length(g2) == 0) return("unknown")
  
  g1_clean <- gsub("\\?", "", g1)
  g2_clean <- gsub("\\?", "", g2)
  
  if (setequal(g1_clean, g2_clean)) {
    "same annotation"
  } else if (length(intersect(g1_clean, g2_clean)) > 0) {
    "overlapping annotation"
  } else {
    "different annotation"
  }
}

################################################################################
# 3. Pairwise statistics
################################################################################

pair_stats <- function(x, y) {
  
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]
  y <- y[ok]
  
  # Numeric/double counts prevent integer overflow in phi denominator.
  a  <- as.numeric(sum(x == 1 & y == 1))  # ++
  d  <- as.numeric(sum(x == 0 & y == 0))  # --
  b  <- as.numeric(sum(x == 1 & y == 0))  # +-
  cc <- as.numeric(sum(x == 0 & y == 1))  # -+
  
  n <- a + d + b + cc
  
  denom <- sqrt( (a + b) * (cc + d) * (a + cc) * (b + d))
  
  phi <- if (denom > 0) { 
    (a * d - b * cc) / denom
  } else {
    NA_real_
  }
  
  # For positive phi, ++ and -- support the association.
  # For negative phi, +- and -+ support the association.
  if (is.na(phi) || phi == 0) {
    state1 <- NA_real_
    state2 <- NA_real_
  } else if (phi > 0) {
    state1 <- a
    state2 <- d
  } else {
    state1 <- b
    state2 <- cc
  }
  
  support_total <- state1 + state2
  
  support_balance <- if (!is.na(support_total) && support_total > 0) {
    2 * min(state1, state2) / support_total
  } else {
    NA_real_
  }
  
  minor_support_count <- if (!is.na(state1)) {
    min(state1, state2)
  } else {
    NA_real_
  }
  
  minor_support_fraction <- if (!is.na(support_total) && support_total > 0) {
    min(state1, state2) / support_total
  } else {
    NA_real_
  }
  
  dominant_support_state <- case_when(
    is.na(phi) | phi == 0 ~ NA_character_,
    phi > 0 & a > d ~ "++",
    phi > 0 & d > a ~ "--",
    phi < 0 & b > cc ~ "+-",
    phi < 0 & cc > b ~ "-+",
    TRUE ~ "tie"
  )
  
  tibble(
    n_complete = n,
    n_pp = a,
    n_mm = d,
    n_pm = b,
    n_mp = cc,
    phi = phi,
    effect_direction = case_when(
      phi > 0 ~ "positive",
      phi < 0 ~ "negative",
      TRUE ~ NA_character_
    ),
    n_support_state1 = state1,
    n_support_state2 = state2,
    support_balance = support_balance,
    minor_support_count = minor_support_count,
    minor_support_fraction = minor_support_fraction,
    dominant_support_state = dominant_support_state
  )
}

################################################################################
# 4. Full-history pairwise landscape, separately by region
################################################################################

full_history <- map_dfr(REGIONS, function(reg) {
  
  idx <- which(meta$region == reg)
  mat <- X_bin[idx, , drop = FALSE]
  
  pairs <- t(combn(colnames(mat), 2))
  
  map_dfr(seq_len(nrow(pairs)), function(i) {
    
    c1 <- pairs[i, 1]
    c2 <- pairs[i, 2]
    
    tibble(
      region = reg,
      from = c1,
      to = c2
    ) %>%
      bind_cols(pair_stats(mat[, c1], mat[, c2]))
  })
}) %>%
  filter(n_complete >= MIN_PAIR_N) %>%
  rowwise() %>%
  mutate(
    dm_from = ifelse(
      from %in% names(dm_lookup),
      unname(dm_lookup[from]),
      NA_character_
    ),
    dm_to = ifelse(
      to %in% names(dm_lookup),
      unname(dm_lookup[to]),
      NA_character_
    ),
    dm_relationship = classify_dm_relationship(from, to)
  ) %>%
  ungroup() %>%
  mutate(
    dm_relationship = factor(
      dm_relationship,
      levels = c(
        "same annotation",
        "overlapping annotation",
        "different annotation",
        "unknown"
      )
    )
  )

full_history

write.csv(
  full_history,
  file.path(OUTPUT_DIR, "pairwise_phi_balance_full_history.csv"),
  row.names = FALSE
)

################################################################################
# 5. Global phi-vs-balance landscape
################################################################################

p_landscape <- ggplot(
  full_history,
  aes(
    x = abs(phi),
    y = support_balance,
    color = dm_relationship
  )
) +
  geom_point(alpha = 0.45, size = 1.6) +
  facet_wrap(~region) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    title = "Pairwise virulence coupling across host differentials",
    x = expression("|" * phi * "|"),
    y = "Support balance",
    color = "Known resistance\ngene relationship"
  ) +
  theme_classic(base_size = 12)

p_landscape

ggsave(
  file.path(OUTPUT_DIR, "phi_vs_support_balance_by_region.pdf"),
  p_landscape,
  width = 8,
  height = 4.5
)

################################################################################
# 6. Basic QC
################################################################################

message("\nFull-history pairs by region:")
print(full_history %>% count(region))

message("\nPairs by Dm-annotation relationship:")
print(full_history %>% count(region, dm_relationship))

message("\nSame-annotation pair coverage:")
print(
  full_history %>%
    filter(dm_relationship == "same annotation") %>%
    group_by(region) %>%
    summarise(
      n_pairs = n(),
      n_ge_100 = sum(n_complete >= 100),
      median_n_complete = median(n_complete),
      max_n_complete = max(n_complete),
      .groups = "drop"
    )
)

################################################################################
# 7. Phi and state balance by region and annotation category
#
# IMPORTANT:
# Both panels use exactly the same filtered pair set.
################################################################################

dm_analysis <- full_history %>%
  filter(
    dm_relationship != "unknown",
    n_complete >= DM_ANALYSIS_MIN_N,
    abs(phi) >= DM_ANALYSIS_MIN_ABS_PHI
  )

p_dm_phi <- ggplot(
  dm_analysis,
  aes(
    x = dm_relationship,
    y = abs(phi),
    fill = region
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.7,
    alpha = 0.6,
    position = position_dodge(width = 0.75)
  ) +
  geom_point(
    aes(color = region),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.75
    ),
    alpha = 0.7,
    size = 2
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Phenotype coupling by known resistance-gene relationship",
    x = NULL,
    y = expression("|" * phi * "|"),
    fill = NULL,
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

p_dm_balance <- ggplot(
  dm_analysis,
  aes(
    x = dm_relationship,
    y = support_balance,
    fill = region
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.7,
    alpha = 0.6,
    position = position_dodge(width = 0.75)
  ) +
  geom_point(
    aes(color = region),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.75
    ),
    alpha = 0.7,
    size = 2
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "State balance by known resistance-gene relationship",
    x = NULL,
    y = "Support balance",
    fill = NULL,
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

print(p_dm_phi)
print(p_dm_balance)

ggsave(
  file.path(OUTPUT_DIR, "phi_by_Dm_relationship.pdf"),
  p_dm_phi,
  width = 7,
  height = 4.5
)

ggsave(
  file.path(OUTPUT_DIR, "support_balance_by_Dm_relationship.pdf"),
  p_dm_balance,
  width = 7,
  height = 4.5
)

################################################################################
# 8. Summary table for each annotation category
################################################################################

dm_summary <- dm_analysis %>%
  mutate(abs_phi = abs(phi)) %>%
  group_by(region, dm_relationship) %>%
  summarise(
    n_pairs = n(),
    
    median_n_complete = median(n_complete, na.rm = TRUE),
    
    median_abs_phi = median(abs_phi, na.rm = TRUE),
    q1_abs_phi = quantile(abs_phi, 0.25, na.rm = TRUE),
    q3_abs_phi = quantile(abs_phi, 0.75, na.rm = TRUE),
    
    median_balance = median(support_balance, na.rm = TRUE),
    q1_balance = quantile(support_balance, 0.25, na.rm = TRUE),
    q3_balance = quantile(support_balance, 0.75, na.rm = TRUE),
    
    fraction_phi_ge_0.30 = mean(abs_phi >= 0.30, na.rm = TRUE),
    fraction_balance_ge_0.50 = mean(support_balance >= 0.50, na.rm = TRUE),
    
    fraction_pp_dominant = mean(dominant_support_state == "++", na.rm = TRUE),
    fraction_mm_dominant = mean(dominant_support_state == "--", na.rm = TRUE),
    
    .groups = "drop"
  )

print(dm_summary)

write.csv(
  dm_summary,
  file.path(OUTPUT_DIR, "Dm_relationship_summary_by_region.csv"),
  row.names = FALSE
)

# Also save every pair entering Sections 7-8, so the manuscript summary
# can always be traced back to individual cultivar pairs.
write.csv(
  dm_analysis,
  file.path(OUTPUT_DIR, "Dm_relationship_pairs_used_in_sections_7_8.csv"),
  row.names = FALSE
)

################################################################################
# 8b. Candidate resource: unexpected strong/balanced coupling
#
# Hypothesis-generating only. These are NOT interpreted as evidence of linkage.
################################################################################

candidate_unexpected <- dm_analysis %>%
  filter(
    dm_relationship == "different annotation",
    abs(phi) >= 0.50,
    support_balance >= 0.50
  ) %>%
  mutate(
    candidate_score = abs(phi) * support_balance
  ) %>%
  arrange(desc(candidate_score), desc(n_complete))

print(candidate_unexpected)

write.csv(
  candidate_unexpected,
  file.path(OUTPUT_DIR, "candidate_different_annotation_high_phi_high_balance.csv"),
  row.names = FALSE
)

################################################################################
# 9. Network analysis
#
# The network is now a visualization module rather than the primary analysis.
#
# Edge:
#   color = Dm annotation category
#   width = |phi|
#   line type = positive/negative phi
#
# Example:
#   plot_pair_network("Europe")
#   plot_pair_network("USA", min_phi = 0.4, min_balance = 0.3)
################################################################################

plot_pair_network <- function(
    reg,
    min_n = NETWORK_MIN_N,
    min_phi = NETWORK_MIN_ABS_PHI,
    min_balance = NETWORK_MIN_BALANCE,
    include_unknown = FALSE,
    save_pdf = TRUE) {
  
  edges <- full_history %>%
    filter(
      region == reg,
      n_complete >= min_n,
      abs(phi) >= min_phi,
      support_balance >= min_balance
    )
  
  if (!include_unknown) {
    edges <- edges %>%
      filter(dm_relationship != "unknown")
  }
  
  edges <- edges %>%
    mutate(
      dm_relationship = as.character(dm_relationship),
      direction = if_else(phi >= 0, "positive", "negative")
    )
  
  if (nrow(edges) == 0) {
    message("No edges pass the requested network thresholds for ", reg, ".")
    return(invisible(NULL))
  }
  
  g <- graph_from_data_frame(
    edges %>%
      select(
        from, to,
        phi, support_balance,
        dm_relationship, direction,
        n_complete
      ),
    directed = FALSE
  )
  
  category_colors <- c(
    "same annotation" = "#0072B2",
    "overlapping annotation" = "#E69F00",
    "different annotation" = "#009E73",
    "unknown" = "grey70"
  )
  
  E(g)$color <- unname(category_colors[E(g)$dm_relationship])
  E(g)$width <- 1 + 5 * abs(E(g)$phi)
  E(g)$lty <- ifelse(E(g)$direction == "positive", 1, 2)
  
  # Modest degree-based node sizing.
  V(g)$size <- 6 + 2 * log1p(degree(g))
  V(g)$label.cex <- 0.7
  V(g)$color <- "grey90"
  V(g)$frame.color <- "grey40"
  
  set.seed(1)
  lay <- layout_with_fr(g)
  
  plot_network <- function() {
    plot(
      g,
      layout = lay,
      vertex.label.color = "black",
      edge.curved = 0.08,
      main = paste0(
        reg,
        ": |phi| >= ", min_phi,
        ", balance >= ", min_balance,
        ", N >= ", min_n
      )
    )
    
    legend(
      "topleft",
      legend = names(category_colors),
      col = category_colors,
      lwd = 3,
      bty = "n",
      cex = 0.8,
      title = "Dm relationship"
    )
    
    legend(
      "bottomleft",
      legend = c("positive phi", "negative phi"),
      lty = c(1, 2),
      lwd = 2,
      bty = "n",
      cex = 0.8
    )
  }
  
  plot_network()
  
  if (save_pdf) {
    outfile <- file.path(
      OUTPUT_DIR,
      paste0(
        "network_", reg,
        "_phi", min_phi,
        "_balance", min_balance,
        "_N", min_n,
        ".pdf"
      )
    )
    
    pdf(outfile, width = 8, height = 8)
    plot_network()
    dev.off()
    
    write.csv(
      edges,
      sub("\\.pdf$", "_edges.csv", outfile),
      row.names = FALSE
    )
  }
  
  invisible(list(
    graph = g,
    edges = edges,
    layout = lay,
    plot = plot_network
  ))
}



# Uncomment when desired:
net_EU <- plot_pair_network("Europe")
net_USA <- plot_pair_network("USA")

net_EU$plot()
net_USA$plot()

################################################################################
# 9b. Network statistics
################################################################################
build_igraph_for_region <- function(
    reg,
    full_history,
    min_n = NETWORK_MIN_N,
    min_phi = NETWORK_MIN_ABS_PHI,
    min_balance = NETWORK_MIN_BALANCE
) {
  
  edges <- full_history %>%
    filter(
      region == reg,
      n_complete >= min_n,
      abs(phi) >= min_phi,
      support_balance >= min_balance
    ) %>%
    mutate(weight = abs(phi))
  
  graph_from_data_frame(
    edges %>% select(from, to, weight, phi, dm_relationship),
    directed = FALSE
  )
}

community_summary <- map_dfr(REGIONS, function(reg) {
  g <- build_igraph_for_region(reg, full_history)
  
  wt <- cluster_walktrap(g, weights = E(g)$weight)
  
  tibble(
    region = reg,
    n_nodes = vcount(g),
    n_edges = ecount(g),
    n_communities = length(unique(membership(wt))),
    modularity = modularity(wt),
    largest_community_fraction = max(table(membership(wt))) / vcount(g)
  )
})

print(community_summary)


# Quick null comparison: for each region, generate random graphs matched
# on node count and edge count, and see where the observed modularity sits.
compare_to_null <- function(g, n_null = 200) {
  observed_mod <- modularity(cluster_walktrap(g, weights = E(g)$weight))
  
  null_mods <- replicate(n_null, {
    g_null <- sample_gnm(vcount(g), ecount(g))
    # random graph has no natural weights; use unweighted walktrap for the null
    modularity(cluster_walktrap(g_null))
  })
  
  tibble(
    observed_modularity = observed_mod,
    null_mean = mean(null_mods),
    null_sd = sd(null_mods),
    z_score = (observed_mod - mean(null_mods)) / sd(null_mods)
  )
}

null_comparison <- map_dfr(REGIONS, function(reg) {
  g <- build_igraph_for_region(reg, full_history)
  compare_to_null(g) %>% mutate(region = reg, .before = 1)
})

print(null_comparison)

balance_sweep_final <- map_dfr(
  c(0.00, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70),
  function(bal) {
    
    map_dfr(REGIONS, function(reg) {
      
      g <- build_igraph_for_region(
        reg,
        full_history,
        min_n = NETWORK_MIN_N,
        min_phi = NETWORK_MIN_ABS_PHI,
        min_balance = bal
      )
      
      if (vcount(g) < 5) return(tibble())
      
      compare_to_null(g) %>%
        mutate(
          region = reg,
          min_balance = bal,
          .before = 1
        )
    })
  }
)

print(balance_sweep_final)

################################################################################
# 10. Temporal analysis module for any two cultivars in one region
# Example:
#
#   x <- analyze_temporal_pair("NunDm17", "RYZ2164", "Europe")
#   x$full_history
#   x$tests
#   x$yearly
#   x$metrics_plot
#   x$states_plot
#
################################################################################

analyze_temporal_pair <- function(
    cultivar1,
    cultivar2,
    reg,
    min_year_n = MIN_YEAR_N,
    save_files = TRUE) {
  
  if (!cultivar1 %in% colnames(X_bin)) {
    stop("Cultivar not found: ", cultivar1)
  }
  
  if (!cultivar2 %in% colnames(X_bin)) {
    stop("Cultivar not found: ", cultivar2)
  }
  
  if (!reg %in% REGIONS) {
    stop("Region must be one of: ", paste(REGIONS, collapse = ", "))
  }
  
  # ---------------------------------------------------------------------------
  # 10a. Full-history statistics for this pair in this region
  # ---------------------------------------------------------------------------
  
  idx_reg <- which(meta$region == reg)
  
  pair_full <- pair_stats(
    X_bin[idx_reg, cultivar1],
    X_bin[idx_reg, cultivar2]
  ) %>%
    mutate(
      region = reg,
      cultivar1 = cultivar1,
      cultivar2 = cultivar2,
      dm1 = ifelse(
        cultivar1 %in% names(dm_lookup),
        unname(dm_lookup[cultivar1]),
        NA_character_
      ),
      dm2 = ifelse(
        cultivar2 %in% names(dm_lookup),
        unname(dm_lookup[cultivar2]),
        NA_character_
      ),
      dm_relationship = classify_dm_relationship(cultivar1, cultivar2),
      .before = 1
    )
  
  # ---------------------------------------------------------------------------
  # 10b. Yearly statistics
  # ---------------------------------------------------------------------------
  
  years <- sort(unique(
    meta$year[
      meta$region == reg &
        !is.na(meta$year)
    ]
  ))
  
  yearly <- map_dfr(years, function(yr) {
    
    idx <- which(
      meta$region == reg &
        meta$year == yr
    )
    
    stats <- pair_stats(
      X_bin[idx, cultivar1],
      X_bin[idx, cultivar2]
    )
    
    tibble(
      region = reg,
      cultivar1 = cultivar1,
      cultivar2 = cultivar2,
      year = yr
    ) %>%
      bind_cols(stats)
  }) %>%
    filter(n_complete > 0) %>%
    mutate(
      enough_n = n_complete >= min_year_n,
      both_states_cultivar1 = (n_pp + n_pm > 0) & (n_mp + n_mm > 0),
      both_states_cultivar2 = (n_pp + n_mp > 0) & (n_pm + n_mm > 0),
      informative_for_stratified_test =
        enough_n &
        both_states_cultivar1 &
        both_states_cultivar2,
      f_pp = n_pp / n_complete,
      f_mm = n_mm / n_complete,
      f_pm = n_pm / n_complete,
      f_mp = n_mp / n_complete
    )
  
  yearly_plot <- yearly %>%
    filter(enough_n)
  
  # ---------------------------------------------------------------------------
  # 10c. Build 2 x 2 x year array for CMH / Breslow-Day
  #
  # Formal tests use only years with adequate N and both states represented
  # for each cultivar, so each stratum contributes information about the OR.
  # ---------------------------------------------------------------------------
  
  informative <- yearly %>%
    filter(informative_for_stratified_test)
  
  arr <- NULL
  
  if (nrow(informative) >= 2) {
    
    arr <- array(
      NA_real_,
      dim = c(2, 2, nrow(informative)),
      dimnames = list(
        cultivar1 = c("virulent", "avirulent"),
        cultivar2 = c("virulent", "avirulent"),
        year = as.character(informative$year)
      )
    )
    
    for (i in seq_len(nrow(informative))) {
      arr[, , i] <- matrix(
        c(
          informative$n_pp[i],
          informative$n_pm[i],
          informative$n_mp[i],
          informative$n_mm[i]
        ),
        nrow = 2,
        byrow = TRUE
      )
    }
  }
  
  # ---------------------------------------------------------------------------
  # 10d. CMH and Breslow-Day
  # ---------------------------------------------------------------------------
  
  if (is.null(arr)) {
    
    tests <- tibble(
      region = reg,
      cultivar1 = cultivar1,
      cultivar2 = cultivar2,
      n_years_with_data = nrow(yearly),
      n_years_plotted = nrow(yearly_plot),
      n_informative_years = nrow(informative),
      informative_years = paste(informative$year, collapse = ";"),
      cmh_or = NA_real_,
      cmh_p = NA_real_,
      bd_statistic = NA_real_,
      bd_df = NA_real_,
      bd_p = NA_real_
    )
    
  } else {
    
    cmh <- mantelhaen.test(arr)
    
    bd <- tryCatch(
      DescTools::BreslowDayTest(
        arr,
        OR = unname(cmh$estimate)
      ),
      error = function(e) NULL
    )
    
    tests <- tibble(
      region = reg,
      cultivar1 = cultivar1,
      cultivar2 = cultivar2,
      n_years_with_data = nrow(yearly),
      n_years_plotted = nrow(yearly_plot),
      n_informative_years = nrow(informative),
      informative_years = paste(informative$year, collapse = ";"),
      cmh_or = unname(cmh$estimate),
      cmh_p = cmh$p.value,
      bd_statistic = if (is.null(bd)) NA_real_ else unname(bd$statistic),
      bd_df = if (is.null(bd)) NA_real_ else unname(bd$parameter),
      bd_p = if (is.null(bd)) NA_real_ else bd$p.value
    )
  }
  
  # ---------------------------------------------------------------------------
  # 10e. Temporal phi + state-balance plots
  #
  # Phi is always shown from -1 to 1.
  # Support balance is always shown from 0 to 1.
  # ---------------------------------------------------------------------------
  
  p_phi <- ggplot(
    yearly_plot,
    aes(x = year, y = phi)
  ) +
    geom_hline(
      yintercept = 0,
      linetype = 3
    ) +
    geom_line(linewidth = 0.7, na.rm = TRUE) +
    geom_point(
      aes(size = n_complete),
      alpha = 0.8,
      na.rm = TRUE
    ) +
    scale_y_continuous(
      limits = c(-1, 1),
      breaks = seq(-1, 1, 0.5)
    ) +
    scale_size_continuous(range = c(1.5, 5)) +
    labs(
      title = expression(phi),
      x = NULL,
      y = expression(phi),
      size = "Shared isolates"
    ) +
    theme_classic(base_size = 11)
  
  p_balance <- ggplot(
    yearly_plot,
    aes(x = year, y = support_balance)
  ) +
    geom_line(linewidth = 0.7, na.rm = TRUE) +
    geom_point(
      aes(size = n_complete),
      alpha = 0.8,
      na.rm = TRUE
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.25)
    ) +
    scale_size_continuous(range = c(1.5, 5)) +
    labs(
      title = "Support balance",
      x = "Collection year",
      y = "Support balance",
      size = "Shared isolates"
    ) +
    theme_classic(base_size = 11)
  
  p_metrics <- (
    p_phi /
      p_balance
  ) +
    patchwork::plot_annotation(
      title = paste0(
        cultivar1, " – ", cultivar2,
        " (", reg, ")"
      ),
      subtitle = paste0(
        "CMH P = ",
        ifelse(
          is.na(tests$cmh_p),
          "NA",
          format.pval(tests$cmh_p, digits = 3)
        ),
        "; Breslow-Day P = ",
        ifelse(
          is.na(tests$bd_p),
          "NA",
          format.pval(tests$bd_p, digits = 3)
        )
      )
    )
  
  # ---------------------------------------------------------------------------
  # 10f. Joint-state composition plot
  #
  # 100% stacked bars show the actual composition of pairwise-complete isolates
  # in each year:
  #   ++ = virulent on both cultivars
  #   -- = avirulent on both cultivars
  #   +- / -+ = discordant reactions
  # ---------------------------------------------------------------------------
  
  state_long <- yearly_plot %>%
    select(
      year, n_complete,
      f_pp, f_mm, f_pm, f_mp
    ) %>%
    pivot_longer(
      cols = starts_with("f_"),
      names_to = "state",
      values_to = "frequency"
    ) %>%
    mutate(
      state = recode(
        state,
        f_pp = "++",
        f_mm = "--",
        f_pm = "+-",
        f_mp = "-+"
      ),
      state = factor(
        state,
        levels = c("++", "+-", "-+", "--")
      )
    )
  
  p_states <- ggplot(
    state_long,
    aes(
      x = factor(year),
      y = frequency,
      fill = state
    )
  ) +
    geom_col(
      width = 0.85,
      color = "white",
      linewidth = 0.15
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      labels = scales::percent_format(),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = paste0(
        "Joint phenotype composition: ",
        cultivar1, " – ", cultivar2,
        " (", reg, ")"
      ),
      x = "Collection year",
      y = "Fraction of pairwise-complete isolates",
      fill = "Joint state"
    ) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )
  
  # ---------------------------------------------------------------------------
  # 10g. Optional outputs
  # ---------------------------------------------------------------------------
  
  if (save_files) {
    
    safe_name <- paste(
      gsub("[^A-Za-z0-9]+", "_", cultivar1),
      gsub("[^A-Za-z0-9]+", "_", cultivar2),
      gsub("[^A-Za-z0-9]+", "_", reg),
      sep = "__"
    )
    
    write.csv(
      pair_full,
      file.path(
        OUTPUT_DIR,
        paste0("pair_", safe_name, "_full_history.csv")
      ),
      row.names = FALSE
    )
    
    write.csv(
      yearly,
      file.path(
        OUTPUT_DIR,
        paste0("pair_", safe_name, "_yearly.csv")
      ),
      row.names = FALSE
    )
    
    write.csv(
      tests,
      file.path(
        OUTPUT_DIR,
        paste0("pair_", safe_name, "_CMH_BreslowDay.csv")
      ),
      row.names = FALSE
    )
    
    ggsave(
      file.path(
        OUTPUT_DIR,
        paste0("pair_", safe_name, "_temporal_phi_balance.pdf")
      ),
      p_metrics,
      width = 6.5,
      height = 6
    )
    
    ggsave(
      file.path(
        OUTPUT_DIR,
        paste0("pair_", safe_name, "_joint_states.pdf")
      ),
      p_states,
      width = 7,
      height = 4.5
    )
  }
  
  invisible(list(
    full_history = pair_full,
    tests = tests,
    yearly = yearly,
    informative_years = informative,
    array = arr,
    metrics_plot = p_metrics,
    states_plot = p_states
  ))
}


################################################################################

check_network_thresholds <- function(
    reg,
    full_history,
    min_n = NETWORK_MIN_N,
    min_phi = NETWORK_MIN_ABS_PHI,
    min_balance = NETWORK_MIN_BALANCE
) {
  
  edges <- full_history %>%
    filter(
      region == reg,
      n_complete >= min_n,
      abs(phi) >= min_phi,
      support_balance >= min_balance
    ) %>%
    mutate(
      node1 = pmin(from, to),
      node2 = pmax(from, to)
    ) %>%
    distinct(node1, node2, .keep_all = TRUE)
  
  nodes <- sort(unique(c(edges$from, edges$to)))
  
  cat("\nRegion:", reg, "\n")
  cat("Thresholds:\n")
  cat("  N >=", min_n, "\n")
  cat("  |phi| >=", min_phi, "\n")
  cat("  balance >=", min_balance, "\n\n")
  
  cat("Number of nodes:", length(nodes), "\n")
  cat("Number of edges:", nrow(edges), "\n")
  
  list(
    region = reg,
    thresholds = c(
      min_n = min_n,
      min_phi = min_phi,
      min_balance = min_balance
    ),
    n_nodes = length(nodes),
    n_edges = nrow(edges),
    nodes = nodes,
    edges = edges
  )
}


check_EU <- check_network_thresholds(
  "Europe",
  full_history
)

check_USA <- check_network_thresholds(
  "USA",
  full_history
)
