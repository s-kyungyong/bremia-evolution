# bremia-evolution

[![Preprint](https://img.shields.io/badge/Preprint-coming%20soon-B31B1B)](https://www.biorxiv.org/content/10.64898/2026.12.25.776141v1)
[![Zenodo](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.21223912-1682D4?logo=zenodo&logoColor=white)](https://doi.org/10.5281/zenodo.21223912)
[![BioProject](https://img.shields.io/badge/NCBI-PRJNA387192-4A90E2)](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA387192)

This repository contains the analysis scripts and documented workflows supporting the manuscript:
### **Four decades of virulence phenotypes and genomes reveal the evolutionary processes that shape resistance-breaking variants of the lettuce downy mildew pathogen *Bremia lactucae***

The study integrates historical virulence records for more than 10,000 *Bremia lactucae* isolates with whole-genome sequencing of more than 200 isolates sampled across Europe, the United States, and other lettuce-producing regions. The analyses examine phenotypic turnover, population structure, migration, genomic linkage, karyotic variation, loss of heterozygosity, and the relationship between virulence phenotypes and genome-wide ancestry.

## Repository organization

| Directory | Description |
|---|---|
| [`alignment/`](alignment/) | Read processing, reference alignment, duplicate marking, and sequencing-quality assessment |
| [`mitochondria/`](mitochondria/) | Mitochondrial variant calling and population analyses |
| [`nuclear/`](nuclear/) | Nuclear variant calling and population-genomic analyses |
| [`karyon/`](karyon/) | Allele-balance and karyotic-state analyses |
| [`loh/`](loh/) | Loss-of-heterozygosity and within-lineage variation analyses |
| [`recombination/`](recombination/) | Standardized index of association and linkage-disequilibrium analyses |
| [`phenotype/`](phenotype/) | Virulence phenotype processing, diversity, temporal turnover, and mating-type analyses |
| [`network/`](network/) | Integrated genotype–phenotype network analyses |
| [`data/`](data/) | Phenotype and genotype metadata distributed with the repository |

## Data availability

| Repository | Data |
|---|---|
| [NCBI SRA](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA387192) | Raw sequencing data under BioProject **PRJNA387192**. Refer to [`data/genotype_metadata.txt`](data/genotype_metadata.txt) to identify samples analyzed here. |
| [Zenodo](https://doi.org/10.5281/zenodo.21223912) | Representative input datasets and final processed outputs required to reproduce the analyses. |
| [Bremia database](https://bremia.ucdavis.edu/bremia_database_main.php) | Historical isolate metadata and virulence phenotypes. |
