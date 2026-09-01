################################################################################
# visualize_PCA.R
#
# A script used to visualize PCA based in mitochondiral SNPs
################################################################################

library(ggplot2)
library(plotly)
library(dplyr)
library(readr)

# -----------------------------
# Input files
# -----------------------------

pca_file <- "mito.pca.eigenvec"
eig_file <- "mito.pca.eigenval"
metadata_file <- "genotype_metadata.txt"

# -----------------------------
# Load PCA results
# -----------------------------

pca <- read.table(pca_file, header = FALSE)
eig <- scan(eig_file)

colnames(pca) <- c("FID", "IID", paste0("PC", seq_len(ncol(pca) - 2)))

pca <- pca %>%
  mutate(IID = as.character(IID))

# -----------------------------
# Load metadata
# -----------------------------

meta <- read_tsv(metadata_file, show_col_types = FALSE) %>%
  mutate(Label = as.character(Identifier))

# -----------------------------
# Merge PCA and metadata
# -----------------------------

pca_meta <- pca %>%
  left_join(meta, by = c("IID" = "Identifier")) %>%
  mutate(
    Continent = if_else(is.na(Continent) | Continent == "", "Unknown", Continent),
    Country = if_else(is.na(Country) | Country == "", "Unknown", Country)
  )

# -----------------------------
# Calculate variance explained
# -----------------------------

var_explained <- eig / sum(eig) * 100

pc1_label <- paste0("PC1 (", round(var_explained[1], 2), "%)")
pc2_label <- paste0("PC2 (", round(var_explained[2], 2), "%)")

# -----------------------------
# Reusable PCA plotting function
# -----------------------------

plot_pca <- function(data, title = NULL) {
  ggplot(data, aes(x = PC1, y = PC2, color = as.factor(Continent))) +
    geom_point(size = 2.5, alpha = 0.9) +
    theme_minimal(base_size = 12) +
    labs(
      x = pc1_label,
      y = pc2_label,
      color = "Continent",
      title = title
    )
}

# -----------------------------
# Full PCA plot
# -----------------------------

plot_pca(
  pca_meta,
  title = "Mitochondrial SNP PCA"
)

# -----------------------------
# Subset plots
# -----------------------------

group1_pca_meta <- pca_meta %>%
  filter(PC1 < 0.125, PC2 < -0.1)

plot_pca(
  group1_pca_meta,
  title = "Mitochondrial SNP PCA: Group 1"
)

group2_pca_meta <- pca_meta %>%
  filter(PC1 < 0.125, PC2 < 0.05, PC2 > 0.00)

plot_pca(
  group2_pca_meta,
  title = "Mitochondrial SNP PCA: Group 2"
)



# -----------------------------
# interactive plots
# -----------------------------

p <- ggplot(
  pca_meta,
  aes(
    x = PC1,
    y = PC2,
    color = Continent,
    text = paste0(
      "IID: ", IID,
      "<br>Continent: ", Continent,
      "<br>Country: ", Country,
      "<br>mt_group: ", Lineage,
      "<br>PC1: ", round(PC1, 4),
      "<br>PC2: ", round(PC2, 4)
    )
  )
) +
  geom_point(size = 2) +
  theme_minimal()

ggplotly(p, tooltip = "text")
