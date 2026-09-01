# Phenotype analyses

This directory contains the R scripts used to analyze historical virulence phenotypes of *Bremia lactucae* isolates.

## Data availability

The analyses use `phenotype_metadata.txt`, which contains isolate metadata and virulence scores for the lettuce differential cultivars. The repository copy is located in the [`data/`](../data/) directory.

The scripts currently expect `phenotype_metadata.txt` in the working directory. When running an analysis from this directory, copy or link the input file here first.

## Software requirements

The regional comparison requires R with the following packages:

```r
cluster
vegan
dplyr
ggplot2
```

Additional packages required by the exploratory and Monterey County analyses are loaded within their respective scripts.

## Analyses

### 1. Phenotypic comparison between Europe and the USA

[`contrast_EU_USA.R`](contrast_EU_USA.R) performs the principal regional phenotype analyses reported in the manuscript:

- PERMANOVA of overall regional differentiation
- PERMDISP analysis of within-region phenotypic dispersion
- balanced comparison of mean pairwise Gower distances
- phenotype richness across clustering thresholds
- annual Bray–Curtis virulence turnover
- summaries and bootstrap comparisons of turnover episodicity

The script uses a fixed random seed and writes cached calculations to `cache/` and result tables and figures to `outputs/`.

```bash
Rscript contrast_EU_USA.R
```

### 2. Exploratory regional phenotype analyses

[`analysis_phenotype_us_eu.R`](analysis_phenotype_us_eu.R) generates supporting summaries and visualizations of European and U.S. isolates, including sampling distributions, geographic maps, phenotype ordinations, and cultivar-level temporal summaries.

```bash
Rscript analysis_phenotype_us_eu.R
```

### 3. Monterey County and mating-type analyses

[`analysis_phenotype_monterey.R`](analysis_phenotype_monterey.R) analyzes temporal mating-type dynamics and virulence phenotypes in Monterey County, including the two B₁-associated phenotype groups described in the manuscript.

```bash
Rscript analysis_phenotype_monterey.R
```
