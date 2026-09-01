# Phenotype analyses

This directory contains the R scripts used to analyze historical virulence phenotypes of *Bremia lactucae* isolates.

## Data availability

The analyses use `phenotype_metadata.txt`, which contains isolate metadata and virulence scores for the lettuce differential cultivars. A compressed copy is available as [`data/phenotype_metadata.zip`](../data/phenotype_metadata.zip).

Extract the archive before running the analyses:

```bash
unzip ../data/phenotype_metadata.zip
```

Before running a script, set its `INPUT_FILE` variable to the location of the extracted `phenotype_metadata.txt`.

## Software requirements

The scripts use R packages including `cluster`, `vegan`, `dplyr`, `tidyr`, `purrr`, `tibble`, `readr`, `ggplot2`, `segmented`, `DescTools`, `igraph`, `ggrepel`, `patchwork`, `Rtsne`, `pheatmap`, `geosphere`, `tigris`, and `sf`. Packages required for geographic and interactive exploratory plots are loaded within `explore_europe_usa_phenotypes.R`.

## Analyses

### 1. Regional phenotype diversity and temporal turnover (Figure 1)

[`explore_europe_usa_phenotypes.R`](explore_europe_usa_phenotypes.R) generates the Figure 1 sampling summaries and supporting visualizations, including geographic maps, temporal sampling distributions, pathotype composition, and phenotype ordinations.

```bash
Rscript explore_europe_usa_phenotypes.R
```

[`compare_europe_usa_phenotypes.R`](compare_europe_usa_phenotypes.R) performs the principal regional phenotype comparisons:

- PERMANOVA of overall regional differentiation
- PERMDISP analysis of within-region phenotypic dispersion
- balanced comparison of mean pairwise Gower distances
- phenotype richness across clustering thresholds
- annual Bray–Curtis virulence turnover
- summaries and bootstrap comparisons of turnover episodicity

```bash
Rscript compare_europe_usa_phenotypes.R
```

### 2. Cultivar-level virulence contrasts and association networks (Figure 2)

[`compare_europe_usa_cultivar_virulence.R`](compare_europe_usa_cultivar_virulence.R) performs cultivar-specific Europe–USA comparisons and temporal analyses:

- rank-biserial regional contrasts on the five-state ordinal phenotype scale
- year-block bootstrap confidence intervals
- temporally stratified regional comparisons
- temporal virulence-frequency summaries
- visualization of selected trajectories with deployment-history annotations

```bash
Rscript compare_europe_usa_cultivar_virulence.R
```

[`analyze_europe_usa_virulence_associations.R`](analyze_europe_usa_virulence_associations.R) analyzes pairwise coupling among cultivar virulence phenotypes:

- pairwise phi coefficients and state-balance statistics
- regional comparisons of virulence associations
- annotation of cultivar pairs by known or postulated resistance genes
- virulence-association network visualization and network statistics
- temporal analysis of selected cultivar pairs

```bash
Rscript analyze_europe_usa_virulence_associations.R
```

### 3. U.S. spatial and temporal phenotype structure

[`analyze_usa_spatiotemporal_structure.R`](analyze_usa_spatiotemporal_structure.R) evaluates the relative contributions of geography and collection time to virulence structure within the USA:

- county-scale Mantel analysis of geographic and phenotypic distances
- California–Arizona PERMANOVA and PERMDISP
- time-adjusted state comparisons
- comparisons among lettuce-production regions
- balanced-resampling sensitivity analyses
- geographic-group and time-bin coverage diagnostics

```bash
Rscript analyze_usa_spatiotemporal_structure.R
```

### 4. Monterey County and mating-type analyses (Figure 3)

[`analyze_monterey_mating_type_phenotypes.R`](analyze_monterey_mating_type_phenotypes.R) performs the Monterey County analyses:

- temporal B₁ and B₂ mating-type dynamics
- identification of the B₁-I and B₁-II phenotype groups
- pairwise Gower-distance summaries and phenotype ordination
- PERMANOVA and PERMDISP comparison of B₁-I and B₁-II
- temporal similarity of B₂ isolates to the B₁ groups
- novelty and year-to-year turnover within B₂ populations
- cultivar-level virulence comparisons among B₁-I, B₁-II, and temporally matched B₂ populations

```bash
Rscript analyze_monterey_mating_type_phenotypes.R
```
