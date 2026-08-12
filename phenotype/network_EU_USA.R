#!/usr/bin/env Rscript

################################################################################
# cultivar_eu_usa_contrast_breakpoints.R
#
# Single-script analysis of:
#   1) cultivar-specific Europe vs USA phenotype contrasts
#   2) temporal-stratified checks of those contrasts
#
# Regional contrast:
#   5-state ordinal phenotype scale
#
# Breakpoint analysis:
#   binary virulence scale
#   0 = avirulent: - or (-)
#   1 = virulent:   + or (+)
#   % = NA
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(segmented)
})

################################################################################
# 0. Settings
################################################################################

INPUT_FILE <- "../US_vs_EU/phenotype_metadata.txt"
OUTPUT_DIR <- "outputs"

dir.create(
  OUTPUT_DIR,
  showWarnings = FALSE,
  recursive = TRUE
)

REGIONS <- c("Europe", "USA")

# Regional contrast
RB_N_BOOT              <- 4999      # use 4999 for final run
RB_MIN_GROUP_N         <- 20
RB_MIN_GROUP_N_PER_BIN <- 10
TEMPORAL_BIN_WIDTH     <- 3
MIN_TEMPORAL_BINS      <- 2
MIN_ABS_EFFECT_R       <- 0.20
RB_SEED                <- 12345

# frequency plot
MIN_N_PER_BIN <- 20
BIN_WIDTH     <- 1

set.seed(RB_SEED)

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
  ifelse(
    dat$Continent == "Europe",
    "Europe",
    NA_character_
  )
)

keep_region <- region %in% REGIONS

pheno_raw <- as.matrix(
  dat[, PHENO_COLS, drop = FALSE]
)

rownames(pheno_raw) <- dat$Unique.ID

# Any phenotype symbol outside the five expected states becomes NA.
pheno_raw[!pheno_raw %in% names(score_map)] <- NA_character_

# Ordinal matrix: 0,1,2,3,4
X_ord <- matrix(
  score_map[as.character(pheno_raw)],
  nrow = nrow(pheno_raw),
  ncol = ncol(pheno_raw),
  dimnames = dimnames(pheno_raw)
)

storage.mode(X_ord) <- "numeric"

X_ord <- X_ord[
  keep_region,
  ,
  drop = FALSE
]

meta <- data.frame(
  isolate_id = dat$Unique.ID[keep_region],
  region = factor(
    region[keep_region],
    levels = REGIONS
  ),
  year = suppressWarnings(
    as.numeric(dat$Year.listed[keep_region])
  ),
  stringsAsFactors = FALSE,
  row.names = dat$Unique.ID[keep_region]
)

# Binary matrix used for breakpoint analyses.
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
  "Loaded ",
  nrow(X_bin),
  " isolates x ",
  ncol(X_bin),
  " cultivars. Europe=",
  sum(meta$region == "Europe"),
  ", USA=",
  sum(meta$region == "USA"),
  "."
)

################################################################################
# 1a. Shared temporal-bin definition
################################################################################

TEMPORAL_BIN_ORIGIN <- floor(
  min(meta$year, na.rm = TRUE) / TEMPORAL_BIN_WIDTH
) * TEMPORAL_BIN_WIDTH

floor_year_bin <- function(
    year,
    width = TEMPORAL_BIN_WIDTH,
    start = TEMPORAL_BIN_ORIGIN
) {
  start + width * floor((year - start) / width)
}

################################################################################
# 2. Rank-biserial Europe-USA contrast
################################################################################

rank_biserial <- function(x, g) {
  
  g <- droplevels(g)
  
  if (nlevels(g) != 2) {
    return(NA_real_)
  }
  
  n1 <- sum(g == levels(g)[1])
  n2 <- sum(g == levels(g)[2])
  
  if (n1 == 0 || n2 == 0) {
    return(NA_real_)
  }
  
  ranks <- rank(
    x,
    ties.method = "average"
  )
  
  U1 <- sum(
    ranks[g == levels(g)[1]]
  ) - n1 * (n1 + 1) / 2
  
  2 * U1 / (n1 * n2) - 1
}

################################################################################
# 2a. Year-block bootstrap CI
################################################################################

block_bootstrap_rb_ci <- function(
    x,
    g,
    year_bin,
    n_boot = RB_N_BOOT,
    min_n_per_bin = RB_MIN_GROUP_N_PER_BIN,
    min_bins = MIN_TEMPORAL_BINS
) {
  
  ok <- !is.na(x) &
    !is.na(g) &
    !is.na(year_bin)
  
  x <- x[ok]
  g <- droplevels(g[ok])
  year_bin <- year_bin[ok]
  
  if (nlevels(g) != 2) {
    return(c(NA_real_, NA_real_))
  }
  
  lv <- levels(g)
  
  counts_1 <- table(
    year_bin[g == lv[1]]
  )
  
  counts_2 <- table(
    year_bin[g == lv[2]]
  )
  
  bins_1 <- as.numeric(
    names(counts_1)[
      counts_1 >= min_n_per_bin
    ]
  )
  
  bins_2 <- as.numeric(
    names(counts_2)[
      counts_2 >= min_n_per_bin
    ]
  )
  
  if (
    length(bins_1) < min_bins ||
    length(bins_2) < min_bins
  ) {
    return(c(NA_real_, NA_real_))
  }
  
  boots <- replicate(
    n_boot,
    {
      
      b1 <- sample(
        bins_1,
        length(bins_1),
        replace = TRUE
      )
      
      b2 <- sample(
        bins_2,
        length(bins_2),
        replace = TRUE
      )
      
      idx1 <- unlist(
        lapply(
          b1,
          function(bl) {
            which(
              g == lv[1] &
                year_bin == bl
            )
          }
        ),
        use.names = FALSE
      )
      
      idx2 <- unlist(
        lapply(
          b2,
          function(bl) {
            which(
              g == lv[2] &
                year_bin == bl
            )
          }
        ),
        use.names = FALSE
      )
      
      xb <- x[
        c(idx1, idx2)
      ]
      
      gb <- factor(
        c(
          rep(lv[1], length(idx1)),
          rep(lv[2], length(idx2))
        ),
        levels = lv
      )
      
      if (length(unique(xb)) < 2) {
        return(NA_real_)
      }
      
      rank_biserial(
        xb,
        gb
      )
    }
  )
  
  if (all(is.na(boots))) {
    return(c(NA_real_, NA_real_))
  }
  
  as.numeric(
    quantile(
      boots,
      c(0.025, 0.975),
      na.rm = TRUE
    )
  )
}

################################################################################
# 2b. Temporal-stratified regional effect
################################################################################

compute_temporal_stratified_r <- function(
    x,
    g,
    year,
    width = TEMPORAL_BIN_WIDTH,
    start = TEMPORAL_BIN_ORIGIN,
    min_n_per_bin = RB_MIN_GROUP_N_PER_BIN,
    min_bins = MIN_TEMPORAL_BINS,
    reference_r
) {
  
  g <- droplevels(g)
  
  if (nlevels(g) != 2) {
    return(
      list(
        temporal_r = NA_real_,
        n_bins_tested = 0L,
        direction_consistent_frac = NA_real_
      )
    )
  }
  
  lv <- levels(g)
  
  bin_id <- floor_year_bin(
    year,
    width,
    start
  )
  
  dat_tmp <- tibble(
    x = x,
    g = g,
    bin = bin_id
  ) %>%
    filter(
      !is.na(x),
      !is.na(bin)
    )
  
  per_bin <- dat_tmp %>%
    group_by(bin) %>%
    summarise(
      n1 = sum(g == lv[1]),
      n2 = sum(g == lv[2]),
      n_distinct_x = n_distinct(x),
      .groups = "drop"
    ) %>%
    filter(
      n1 >= min_n_per_bin,
      n2 >= min_n_per_bin,
      n_distinct_x >= 2
    )
  
  if (nrow(per_bin) < min_bins) {
    return(
      list(
        temporal_r = NA_real_,
        n_bins_tested = nrow(per_bin),
        direction_consistent_frac = NA_real_
      )
    )
  }
  
  per_bin$r <- map_dbl(
    per_bin$bin,
    function(bl) {
      
      d <- dat_tmp %>%
        filter(
          bin == bl
        )
      
      rank_biserial(
        d$x,
        droplevels(d$g)
      )
    }
  )
  
  weights <- per_bin$n1 *
    per_bin$n2
  
  temporal_r <- weighted.mean(
    per_bin$r,
    weights
  )
  
  list(
    temporal_r = temporal_r,
    n_bins_tested = nrow(per_bin),
    direction_consistent_frac =
      mean(
        sign(per_bin$r) ==
          sign(reference_r)
      )
  )
}

################################################################################
# 2c. Run cultivar-by-cultivar regional contrasts
################################################################################

compute_cultivar_contrast <- function(
    X,
    meta,
    group1 = "Europe",
    group2 = "USA",
    min_n = RB_MIN_GROUP_N
) {
  
  map_dfr(
    colnames(X),
    function(cult) {
      
      df <- tibble(
        isolate = rownames(X),
        score = X[, cult],
        group = meta[
          rownames(X),
          "region"
        ],
        year = meta[
          rownames(X),
          "year"
        ]
      ) %>%
        filter(
          group %in% c(
            group1,
            group2
          ),
          !is.na(score)
        )
      
      n1 <- sum(
        df$group == group1
      )
      
      n2 <- sum(
        df$group == group2
      )
      
      if (
        n1 < min_n ||
        n2 < min_n
      ) {
        return(NULL)
      }
      
      if (
        n_distinct(df$score) < 2
      ) {
        
        return(
          tibble(
            cultivar = cult,
            n_Europe = n1,
            n_USA = n2,
            effect_r = NA_real_,
            ci_lo = NA_real_,
            ci_hi = NA_real_,
            prob_Europe_higher = NA_real_,
            temporal_r = NA_real_,
            ratio_temporal_to_overall = NA_real_,
            n_bins_tested = NA_integer_,
            direction_consistent_frac = NA_real_,
            p = NA_real_,
            temporal_flag = "invariant_cultivar"
          )
        )
      }
      
      df$group <- factor(
        df$group,
        levels = c(
          group1,
          group2
        )
      )
      
      r <- rank_biserial(
        df$score,
        df$group
      )
      
      ci <- block_bootstrap_rb_ci(
        df$score,
        df$group,
        floor_year_bin(
          df$year
        )
      )
      
      temporal <- compute_temporal_stratified_r(
        df$score,
        df$group,
        df$year,
        reference_r = r
      )
      
      p <- wilcox.test(
        score ~ group,
        data = df,
        exact = FALSE
      )$p.value
      
      temporal_flag <- case_when(
        is.na(temporal$temporal_r) ~
          "insufficient_temporal_data",
        
        sign(temporal$temporal_r) != sign(r) ~
          "sign_reversal_temporal_artifact",
        
        abs(temporal$temporal_r) <
          0.5 * abs(r) ~
          "attenuated_temporal_artifact",
        
        TRUE ~
          "temporally_consistent"
      )
      
      tibble(
        cultivar = cult,
        n_Europe = n1,
        n_USA = n2,
        effect_r = r,
        ci_lo = ci[1],
        ci_hi = ci[2],
        
        # Europe > USA probability, with ties given half weight.
        prob_Europe_higher =
          (1 + r) / 2,
        
        temporal_r =
          temporal$temporal_r,
        
        ratio_temporal_to_overall =
          ifelse(
            r == 0,
            NA_real_,
            temporal$temporal_r / r
          ),
        
        n_bins_tested =
          temporal$n_bins_tested,
        
        direction_consistent_frac =
          temporal$direction_consistent_frac,
        
        p = p,
        temporal_flag = temporal_flag
      )
    }
  ) %>%
    mutate(
      FDR = p.adjust(
        p,
        method = "BH"
      )
    ) %>%
    arrange(
      desc(
        abs(effect_r)
      )
    )
}

cultivar_diff <- compute_cultivar_contrast(
  X_ord,
  meta
)

write.csv(
  cultivar_diff,
  file.path(
    OUTPUT_DIR,
    "cultivar_eu_usa_contrast.csv"
  ),
  row.names = FALSE
)

top_cultivars <- cultivar_diff %>%
  filter(
    !is.na(effect_r),
    abs(effect_r) >= MIN_ABS_EFFECT_R
  ) %>%
  slice_max(
    abs(effect_r),
    n = 20,
    with_ties = FALSE
  )

cat(
  "\nStrongest Europe-USA cultivar contrasts:\n"
)

print(
  top_cultivars
)

################################################################################
# 3. Plot strongest regional contrasts
################################################################################

top_cultivars_display <- cultivar_diff %>%
  filter(
    !is.na(effect_r),
    abs(effect_r) >= MIN_ABS_EFFECT_R,
    !temporal_flag %in% c(
      "sign_reversal_temporal_artifact",
      "attenuated_temporal_artifact"
    )
  ) %>%
  slice_max(
    abs(effect_r),
    n = 20,
    with_ties = FALSE
  )

p_cultivar_diff <- ggplot(
  top_cultivars_display,
  aes(
    x = reorder(
      cultivar,
      effect_r
    ),
    y = effect_r
  )
) +
  geom_col(
    fill = "grey45"
  ) +
  geom_errorbar(
    aes(
      ymin = ci_lo,
      ymax = ci_hi
    ),
    width = 0.2,
    color = "grey20"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  coord_flip() +
  theme_classic(
    base_size = 12
  ) +
  labs(
    x = "Differential cultivar",
    y = paste0(
      "Rank-biserial effect\n",
      "(positive = higher virulence score in Europe)"
    ),
    title = "Strongest cultivar-specific Europe-USA virulence contrasts",
    subtitle = paste0(
      "95% year-block bootstrap CI; ",
      RB_N_BOOT,
      " replicates"
    )
  )

ggsave(
  file.path(
    OUTPUT_DIR,
    "cultivar_eu_usa_contrast.pdf"
  ),
  p_cultivar_diff,
  width = 9,
  height = 5
)

################################################################################
# 2. Build temporal virulence-frequency table
################################################################################

TEMPORAL_BIN_ORIGIN <- floor(
  min(
    meta$year,
    na.rm = TRUE
  ) / BIN_WIDTH
) * BIN_WIDTH

floor_year_bin <- function(
    year,
    width = BIN_WIDTH,
    start = TEMPORAL_BIN_ORIGIN
) {
  start +
    width *
    floor(
      (year - start) / width
    )
}

freq_binned <- as.data.frame(
  X_bin
) %>%
  rownames_to_column(
    "isolate"
  ) %>%
  pivot_longer(
    -isolate,
    names_to = "Cultivar",
    values_to = "virulent"
  ) %>%
  left_join(
    meta %>%
      rownames_to_column(
        "isolate"
      ) %>%
      transmute(
        isolate,
        Region = as.character(region),
        year
      ),
    by = "isolate"
  ) %>%
  filter(
    Region %in% REGIONS,
    !is.na(year),
    !is.na(virulent)
  ) %>%
  mutate(
    bin_start =
      floor_year_bin(year),
    
    bin_mid =
      bin_start +
      (BIN_WIDTH - 1) / 2
  ) %>%
  group_by(
    Cultivar,
    Region,
    bin_start,
    bin_mid
  ) %>%
  summarise(
    n = n(),
    n_virulent =
      sum(
        virulent == 1
      ),
    freq =
      mean(
        virulent == 1
      ),
    .groups = "drop"
  ) %>%
  filter(
    n >= MIN_N_PER_BIN
  )

write.csv(
  freq_binned,
  file.path(
    OUTPUT_DIR,
    "cultivar_virulence_frequency_binned.csv"
  ),
  row.names = FALSE
)

################################################################################
# 3. Fixed point-size scale across all plots
################################################################################

# IMPORTANT:
# Every plot uses the SAME n limits and breaks.
# Therefore a circle representing n = 500 has the same area in every panel.

GLOBAL_N_RANGE <- range(
  freq_binned$n,
  na.rm = TRUE
)

candidate_breaks <- c(
  15,
  25,
  50,
  100,
  250,
  500,
  750,
  1000,
  1250,
  1500
)

GLOBAL_N_BREAKS <- candidate_breaks[
  candidate_breaks >= GLOBAL_N_RANGE[1] &
    candidate_breaks <= GLOBAL_N_RANGE[2]
]

# If the automatic list gives too many legend values,
# manually choose a smaller common set here, e.g.:
#
# GLOBAL_N_BREAKS <- c(50, 250, 500, 1000)

cat(
  "\nGlobal sample-size range:",
  GLOBAL_N_RANGE[1],
  "to",
  GLOBAL_N_RANGE[2],
  "\n"
)

cat(
  "Point-size legend breaks:",
  paste(
    GLOBAL_N_BREAKS,
    collapse = ", "
  ),
  "\n"
)

################################################################################
# 4. Deployment-history annotations
#
# These are deliberately approximate regional deployment starts based on
# the historical table. They should be interpreted as reference points,
# not exact dates of first commercial exposure.
################################################################################

deployment_history <- tribble(
  ~Cultivar,     ~Region,   ~deploy_start, ~deployment_note,
  
  "Ninja",       "Europe",   1993, "Large number of varieties since 1990s",
  "Ninja",       "USA",      2010, "Deployed since 2010s",
  
  "Argeles",     "Europe",   2000, "Large number of varieties since 2000s",
  "Argeles",     "USA",      2010, "Deployed since 2010s",
  
  "RYZ2164",     "Europe",   2000, "Large number of varieties since 2000s",
  "RYZ2164",     "USA",      2010, "Deployed since 2010s",
  
  "RYZ910457",   "Europe",   2005, "Medium number of varieties since ~2005",
  "RYZ910457",   "USA",      2015, "Deployed since 2015s"
)

################################################################################
# 5. Plotting function
################################################################################

plot_virulence_frequency <- function(
    cult,
    show_deployment = TRUE
) {
  
  df <- freq_binned %>%
    filter(
      Cultivar == cult
    )
  
  if (
    nrow(df) == 0
  ) {
    stop(
      "No frequency data found for cultivar: ",
      cult
    )
  }
  
  p <- ggplot(
    df,
    aes(
      x = bin_mid,
      y = freq,
      color = Region,
      group = Region
    )
  ) +
    geom_line(
      linewidth = 0.6,
      alpha = 0.7
    ) +
    geom_point(
      aes(
        size = n
      ),
      alpha = 0.85
    ) +
    scale_size_area(
      max_size = 10,
      limits = GLOBAL_N_RANGE,
      breaks = GLOBAL_N_BREAKS,
      name = "n isolates"
    ) +
    coord_cartesian(
      ylim = c(0, 1)
    ) +
    scale_y_continuous(
      breaks = seq(
        0,
        1,
        by = 0.25
      )
    ) +
    theme_classic(
      base_size = 12
    ) +
    labs(
      title =
        paste0(
          "Temporal virulence frequency: ",
          cult
        ),
      x =
        paste0(
          BIN_WIDTH,
          "-year bin midpoint"
        ),
      y =
        "Frequency of virulence",
      color =
        "Region"
    )
  
  if (
    show_deployment
  ) {
    
    deploy_df <- deployment_history %>%
      filter(
        Cultivar == cult
      )
    
    if (
      nrow(deploy_df) > 0
    ) {
      
      p <- p +
        geom_vline(
          data = deploy_df,
          aes(
            xintercept = deploy_start,
            color = Region
          ),
          linetype = "dashed",
          linewidth = 0.6,
          alpha = 0.8,
          show.legend = FALSE
        )
    }
  }
  
  p
}



################################################################################
# 7. Optional: plot any cultivar manually
################################################################################

# Examples:
#
print(plot_virulence_frequency("RYZ910457"))
# print(plot_virulence_frequency("Argeles"))
# print(plot_virulence_frequency("RYZ2164"))
# print(plot_virulence_frequency("RYZ910457"))
#
# Without deployment reference lines:
#
# print(
#   plot_virulence_frequency(
#     "RYZ910457",
#     show_deployment = FALSE
#   )
# )

################################################################################
# 8. Summary
################################################################################

cat(
  "\nDone.\n"
)

cat(
  "Frequency table: ",
  file.path(
    OUTPUT_DIR,
    "cultivar_virulence_frequency_binned.csv"
  ),
  "\n",
  sep = ""
)

cat(
  "Selected cultivar plots written to: ",
  OUTPUT_DIR,
  "\n",
  sep = ""
)
