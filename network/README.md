# Genotype–phenotype network analyses

## Data availability

Primary and derived inputs are available elsewhere in this repository or through the associated deposits:

- [`../nuclear/nuclear.ibs.zip`](../nuclear/nuclear.ibs.zip): compressed square genome-wide 1 − IBS distance matrix
- [`../nuclear/nuclear.ibs.mdist.id`](../nuclear/nuclear.ibs.mdist.id): sample order for the IBS matrix
- [`../data/genotype_metadata.txt`](../data/genotype_metadata.txt): sequencing identifiers, isolate names, geographic metadata, and inferred karyotic states
- [`../data/phenotype_metadata.zip`](../data/phenotype_metadata.zip): historical differential-cultivar reactions; the analysis reads `phenotype_metadata.txt` directly from this archive


## Software
```
```
---
## Analysis

### Genotype–phenotype network and type-isolate comparisons (Figure 8A–B)

[`analyze_genotype_phenotype_network.R`](analyze_genotype_phenotype_network.R) performs the complete analysis:

- calculates ordinal Gower distances from phenotype scores shared by each isolate pair;
- builds genotype and phenotype networks using distances ≤0.044 and ≤0.10, respectively;
- retains up to three nearest neighbors for each distance metric;
- requires at least 13 shared differential cultivars for phenotype comparisons;
- distinguishes genotype-only, phenotype-only, and shared network edges;
- tests genotype–phenotype coherence using 9,999 phenotype-label permutations stratified by geographic region;
- compares unthresholded genomic distances of phenotype-close European type-isolate pairs with the remaining European background;
- exports the network objects used by the companion Shiny application.

The permutation analysis excludes samples outside the focal European, U.S., and Brazilian populations from the statistical comparisons while retaining all eligible isolates in the plotted network.

**Inputs**

- `../nuclear/nuclear.ibs.mdist`
- `../nuclear/nuclear.ibs.mdist.id`
- `../data/genotype_metadata.txt`
- `../data/phenotype_metadata.zip`

Extract the compressed IBS matrix once, then run the analysis from this directory:

```bash
unzip -o ../nuclear/nuclear.ibs.zip -d ../nuclear
Rscript analyze_genotype_phenotype_network.R
```

Figure 8C, showing the first- and last-detected years of European type isolates, is generated from the historical phenotype records and is documented with the phenotype analyses.
