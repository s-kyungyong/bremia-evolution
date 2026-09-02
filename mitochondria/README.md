# Mitochondrial analyses

## Data availability

Primary inputs and joint variant calls are deposited on [Zenodo](https://doi.org/10.5281/zenodo.21223912):

- [`BlacSF5-v10.2.fasta`](https://doi.org/10.5281/zenodo.21223912) — nuclear reference assembly combined with the mitochondrial sequence during read alignment
- [`SF5_mitochondria.fasta`](https://doi.org/10.5281/zenodo.21223912) — mitochondrial reference used for coverage assessment and variant calling
- [`mitochondria.raw.vcf.gz`](https://doi.org/10.5281/zenodo.21223912) — joint haploid mitochondrial variant calls used as input for SNP filtering
- [`data/genotype_metadata.txt`](../data/genotype_metadata.txt) — isolate sampling metadata and mitochondrial lineage assignments used to annotate Figure 4

Derived outputs used for mitochondrial population analyses are provided in this directory:

- [`mitochondria.filtered.min4.phy`](mitochondria.filtered.min4.phy) — PHYLIP alignment generated from filtered mitochondrial SNPs and used for RAxML-NG phylogenetic inference
- [`mt_GTR_ASC_all.raxml.nwk`](mt_GTR_ASC_all.raxml.nwk) — maximum-likelihood mitochondrial tree used in Figure 4D
- [`mito.pca.eigenval`](mito.pca.eigenval) and [`mito.pca.eigenvec`](mito.pca.eigenvec) — PLINK PCA outputs used to generate Figure 4C

The filtered mitochondrial VCF is generated from `mitochondria.raw.vcf.gz` using the commands in Section 3 and serves as the input for both phylogenetic analysis and PCA.

## Software versions

```text
bcftools v1.23.1
raxml-ng v2.0.0
plink 2.0.0-a.6.9LM
mosdepth v0.3.10
```

## Analysis
### 1. Sample assessment

**Input**

- `*.dedup.sorted.bam`: duplicate-marked read alignments

Generate mitochondrial coverage summaries for each isolate:

```bash
for folder in */; do
  sample="${folder%/}"
  mosdepth \
    -Q 20 \
    --fast-mode \
    -t 4 \
    "$sample/$sample" \
    "$sample/$sample.dedup.sorted.bam"
done
```

Extract mean mitochondrial coverage:

```bash
for folder in */; do
  sample="${folder%/}"

  awk -v name="$sample" '
    $1 == "mitochondria" {
      mean_cov = $4
    }
    END {
      print name "\t" mean_cov
    }
  ' "$folder/$sample.mosdepth.summary.txt"
done
```

Calculate the fraction of the mitochondrial genome covered at ≥10×:

```bash
for file in */*.per-base.bed.gz; do
  sample=$(basename "$(dirname "$file")")

  zcat "$file" | \
    awk -v name="$sample" '
      $1 == "mitochondria" {
        length = $3 - $2
        genome += length
        if ($4 >= 10) covered += length
      }
      END {
        if (genome > 0)
          print name "\t" covered / genome
        else
          print name "\tNA"
      }
    '
done
```

<p align="center">
  <img width="563" height="557" alt="Mitochondrial sequencing depth and breadth" src="https://github.com/user-attachments/assets/7e6da6d9-d427-46db-b68e-d4e26a47888a" />
</p>

```text
Minimum coverage: 197×
Median coverage: 2,345×
Mean coverage: 3,633×
Minimum breadth: 0.780
Median breadth: 0.912
Mean breadth: 0.907
```
---
### 2. Variant calling

**Inputs**

- `bam.list`: paths to duplicate-marked BAM files, one per line
- `reference.fa`: combined SF5 nuclear and mitochondrial reference

**Output**

- `mitochondria.raw.vcf.gz`: raw mitochondrial variant calls

```bash
bcftools mpileup \
  -f reference.fa \
  -r mitochondria \
  -b bam.list \
  -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
  --threads 8 \
  -Ou \
  2> mpileup.mitochondria.log | \
bcftools call \
  -mv \
  -Oz \
  --ploidy 1 \
  --threads 8 \
  -o mitochondria.raw.vcf.gz \
  2> call.mitochondria.log

bcftools index -t mitochondria.raw.vcf.gz
```
---
### 3. VCF processing

**Input**

- `mitochondria.raw.vcf.gz`: raw mitochondrial variant calls

**Output**

- `mitochondria.filtered.vcf.gz`: filtered mitochondrial SNPs

```bash
bcftools view \
  -v snps \
  mitochondria.raw.vcf.gz \
  -Ou | \
bcftools filter \
  -e 'QUAL<30' \
  -Ou | \
bcftools view \
  -i 'F_MISSING<0.3' \
  -Oz \
  -o mitochondria.filtered.vcf.gz

bcftools index -t mitochondria.filtered.vcf.gz
```
---
### 4. Phylogenetic analysis

**Input**

- `mitochondria.filtered.vcf.gz`: filtered mitochondrial SNPs

**Outputs**

- `mitochondria.filtered.min4.phy`: PHYLIP alignment
- `mt_GTR_ASC_all.*`: RAxML-NG output files

```bash
vcf2phylip.py --input mitochondria.filtered.vcf.gz

raxml-ng \
  --all \
  --msa mitochondria.filtered.min4.phy \
  --model GTR+ASC_LEWIS \
  --tree pars{20},rand{20} \
  --bs-trees 500 \
  --prefix mt_GTR_ASC_all \
  --threads auto
```

The resulting best-supported tree used for Figure 4D is provided as
[`mt_GTR_ASC_all.raxml.nwk`](mt_GTR_ASC_all.raxml.nwk).

---
### 5. PCA

**Input**

- `mitochondria.filtered.vcf.gz`: filtered mitochondrial SNPs

**Outputs**

- `mito.pca.eigenval`: eigenvalues
- `mito.pca.eigenvec`: eigenvectors

```bash
plink2 \
  --vcf mitochondria.filtered.vcf.gz \
  --allow-extra-chr \
  --make-bed \
  --out mito

plink2 \
  --bfile mito \
  --allow-extra-chr \
  --pca \
  --out mito.pca
```
---
### 6. Visualizing metadata 

The scripts below generate the sampling and mitochondrial population-structure visualizations used in Figure 4. Before running them, make `genotype_metadata.txt` available in the `mitochondria/` working directory:

```bash
cd mitochondria
ln -s ../data/genotype_metadata.txt genotype_metadata.txt
```

A copied metadata file can be used instead on systems where symbolic links are unavailable.

[`visualize_metadata_world.R`](visualize_metadata_world.R) generates the global sampling summaries used in Figure 4A–B:

- global distribution of sequenced isolates by country
- five-year temporal sampling distributions for Europe and South America

```bash
Rscript visualize_metadata_world.R
```

[`visualize_metadata_USA.R`](visualize_metadata_USA.R) generates the U.S. sampling summaries used in Figure 4A–B:

- state-level distribution of U.S. isolates
- county-level distribution in California and Arizona
- five-year temporal sampling distributions for the USA and North America

```bash
Rscript visualize_metadata_USA.R
```

[`visualize_PCA.R`](visualize_PCA.R) visualizes the mitochondrial SNP PCA used in Figure 4C:

- PCA coordinates from [`mito.pca.eigenvec`](mito.pca.eigenvec)
- variance explained from [`mito.pca.eigenval`](mito.pca.eigenval)
- points colored by continent
- full, group-specific, and interactive PCA views

```bash
Rscript visualize_PCA.R
```
