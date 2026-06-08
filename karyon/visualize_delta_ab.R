
data <- read.csv( file = "34_30-142.comparison.tsv ", header = TRUE, sep = "\t")

binwidth <- 0.02

q95 <- quantile(
  abs(data$AB_diff),
  probs = 0.95,
  na.rm = TRUE
)

ggplot(data, aes(x = AB_diff)) +
  annotate(
    "rect",
    xmin = -q95,
    xmax = q95,
    ymin = -Inf,
    ymax = Inf,
    alpha = 0.12
  ) +
  geom_histogram(
    aes(y = after_stat(density)),
    binwidth = binwidth,
    boundary = 0,
    closed = "left",
    fill = "grey70",
    color = "grey35",
    linewidth = 0.15
  ) +
  geom_density(
    linewidth = 1.1,
    adjust = 2.0
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  theme_bw(base_size = 14) +
  coord_cartesian(
    xlim = c(-0.8, 0.8),
    ylim = c(0, 5)
  ) +
  labs(
    title = "Allele-balance difference",
    subtitle = "Heterokaryon versus artificial homokaryon merge",
    x = expression(Delta * " allele balance"),
    y = "Density"
  )
