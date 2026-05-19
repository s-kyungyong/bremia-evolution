library(data.table)
library(dplyr)
library(ggplot2)
library(tidyr)


files <- c(
  "266A.mosdepth.regions.bed.gz",
  "266B.mosdepth.regions.bed.gz",
  "266C.mosdepth.regions.bed.gz"
)

names(files) <- c("266A", "266B", "266C")

depth_list <- lapply(names(files), function(nm) {
  x <- fread(files[[nm]], col.names = c("chr", "start", "end", nm))
  x
})

depth <- Reduce(function(x, y) merge(x, y, by = c("chr", "start", "end")), depth_list)

depth <- depth %>%
  filter(!grepl("mitochondria", chr, ignore.case = TRUE))

#-------------------------------------------------------------------------------
# sample-level median depth
depth_summary <- data.frame(
  sample = names(files),
  median_depth = sapply(names(files), function(nm) {
    median(depth[[nm]][depth[[nm]] > 0], na.rm = TRUE)
  }),
  mean_depth = sapply(names(files), function(nm) {
    mean(depth[[nm]][depth[[nm]] > 0], na.rm = TRUE)
  })
)
depth_summary


depth_long <- depth %>%
  pivot_longer(
    cols = c("266A", "266B", "266C"),
    names_to = "sample",
    values_to = "depth"
  )

depth_summary <- depth_summary %>%
  mutate(
    lower = median_depth * 0.7,
    upper = median_depth * 1.3
  )

ggplot(depth_long, aes(x = depth)) +
  geom_histogram(bins = 500) +
  
  # median
  geom_vline(
    data = depth_summary,
    aes(xintercept = median_depth),
    linetype = "solid",
    linewidth = 0.7
  ) +
  
  # mean
  geom_vline(
    data = depth_summary,
    aes(xintercept = mean_depth),
    linetype = "dashed",
    linewidth = 0.7
  ) +
  
  # lower threshold
  geom_vline(
    data = depth_summary,
    aes(xintercept = lower),
    color = "red",
    linetype = "dotted",
    linewidth = 0.8
  ) +
  
  # upper threshold
  geom_vline(
    data = depth_summary,
    aes(xintercept = upper),
    color = "red",
    linetype = "dotted",
    linewidth = 0.8
  ) +
  
  facet_wrap(~sample, scales = "free_y") +
  coord_cartesian(xlim = c(0, 40)) +
  theme_minimal() +
  labs(
    x = "Mean depth per 10 kb window",
    y = "Number of windows",
    title = "SF5 MAPQ30 primary-alignment depth distribution"
  )
#-------------------------------------------------------------------------------


clean <- depth %>%
  mutate(
    rep1_ratio = `266A` / meds["266A"],
    rep2_ratio = `266B` / meds["266B"],
    rep3_ratio = `266C` / meds["266C"],
    mean_ratio = rowMeans(across(ends_with("_ratio"))),
    sd_ratio = apply(across(ends_with("_ratio")), 1, sd),
    cv_ratio = sd_ratio / mean_ratio
  ) %>%
  filter(
    rep1_ratio >= 0.7, rep1_ratio <= 1.3,
    rep2_ratio >= 0.7, rep2_ratio <= 1.3,
    rep3_ratio >= 0.7, rep3_ratio <= 1.3,
    cv_ratio <= 0.3
  ) %>%
  select(chr, start, end)

sum(clean$end - clean$start)
nrow(clean)

fwrite(clean, "SF5.mappable_positions.bed",
       sep = "\t", col.names = FALSE)

