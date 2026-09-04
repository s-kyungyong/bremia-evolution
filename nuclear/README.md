# Nuclear genome analyses


## Data availability

Primary inputs and joint variant calls are deposited on [Zenodo](https://doi.org/10.5281/zenodo.21223912):

- [`BlacSF5-v10.2.fasta`](https://doi.org/10.5281/zenodo.21223912): nuclear reference assembly used for read alignment and variant calling
- [`SF5_mitochondria.fasta`](https://doi.org/10.5281/zenodo.21223912): mitochondrial reference combined with the nuclear assembly during alignment
- [`nuclear.raw.vcf.gz`](https://doi.org/10.5281/zenodo.21223912): joint nuclear variant calls used as input for SNP filtering
- [`data/genotype_metadata.txt`](../data/genotype_metadata.txt): isolate metadata and sequencing-QC measurements used for sample selection and plot annotation

Derived outputs used for population-structure analyses are provided in this directory:

- PCA: [`nuclear.filtered.ldpruned.pca.eigenval`](nuclear.filtered.ldpruned.pca.eigenval) and [`nuclear.filtered.ldpruned.pca.eigenvec`](nuclear.filtered.ldpruned.pca.eigenvec) 
- Admixture: [`admixture/`](admixture/) 
- NeighborNet: [`nuclear.ibs.zip`](nuclear.ibs.zip), [`nuclear.ibs.mdist.id`](nuclear.ibs.mdist.id) and [`nuclear_neighbornet_with_traits.zip`](nuclear_neighbornet_with_traits.zip) 

## Software versions

```text
mosdepth v0.3.10
bcftools v1.23.1
plink v1.9.0-b.8
plink 2.0.0-a.6.9LM
admixture v1.3.0
splitstree v6.5.1
```

## Analyses

### 1. Sample filtering

Nuclear sequencing depth and breadth were evaluated for 202 biological isolates and three independently generated SF5 datasets. A total of 158 isolates and three SF5 controls met the thresholds of mean nuclear depth ≥11× and nuclear genome breadth ≥0.578 at ≥10× coverage, giving 161 datasets for nuclear population-genetic analyses. The retained datasets are identified in Table S4 and [`genotype_metadata.txt`](../data/genotype_metadata.txt).

**Input**

- `*.dedup.sorted.bam`: duplicate-marked read alignments

Generate coverage summaries:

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

Calculate length-weighted mean nuclear depth:

```bash
for folder in */; do
  sample="${folder%/}"

  awk -v name="$sample" '
    $1 != "mitochondria" && $1 != "total" {
      sum_cov += $4 * $2
      sum_len += $2
    }
    END {
      if (sum_len > 0)
        print name "\t" sum_cov / sum_len
      else
        print name "\tNA"
    }
  ' "$folder/$sample.mosdepth.summary.txt"
done
```

Calculate the fraction of the nuclear genome covered at ≥10×:

```bash
for file in */*.per-base.bed.gz; do
  sample=$(basename "$(dirname "$file")")

  zcat "$file" | \
    awk -v name="$sample" '
      $1 != "mitochondria" {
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
---

## 2. Variant calling

Variants were jointly called for the 17 nuclear chromosomes. The example below assumes a SLURM array indexed from 1 to 17.

**Inputs**

- `bam.list`: paths to the 161 retained duplicate-marked BAM files, one per line
- `reference.fa`: combined SF5 nuclear and mitochondrial reference

**Output**

- `nuclear.raw.vcf.gz`: joint nuclear variant calls

```bash
chromosomes=(Chr1 Chr2 Chr3 Chr4 Chr5 Chr6 Chr7 Chr8 Chr9 Chr10 Chr11 Chr12 Chr13 Chr14 Chr15 Chr16 Chr17)
selected="${chromosomes[$((SLURM_ARRAY_TASK_ID - 1))]}"

bcftools mpileup \
  -f reference.fa \
  -r "$selected" \
  -b bam.list \
  -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
  --threads 4 \
  -Ou \
  2> "mpileup.$selected.log" | \
bcftools call \
  -mv \
  -Oz \
  --threads 4 \
  -o "$selected.raw.vcf.gz" \
  2> "call.$selected.log"

bcftools index -t "$selected.raw.vcf.gz"
```

After all chromosome jobs complete, concatenate them in reference order:

```bash
chromosomes=(Chr1 Chr2 Chr3 Chr4 Chr5 Chr6 Chr7 Chr8 Chr9 Chr10 Chr11 Chr12 Chr13 Chr14 Chr15 Chr16 Chr17)

bcftools concat \
  --threads 4 \
  -Oz \
  -o nuclear.raw.vcf.gz \
  "${chromosomes[@]/%/.raw.vcf.gz}"

bcftools index -t nuclear.raw.vcf.gz
```

---

## 3. Variant filtering

The nuclear VCF was restricted to biallelic SNPs with QUAL ≥30. Genotypes supported by depth <5 were set to missing. Allele-count and frequency tags were recalculated, and sites with ≥20% missing data or singleton alleles were excluded.

**Input**

- `nuclear.raw.vcf.gz`: joint nuclear variant calls

**Output**

- `nuclear.raw.biallelic.filtered.vcf.gz`: filtered nuclear SNPs

```bash
bcftools view \
  -m2 -M2 \
  -v snps \
  nuclear.raw.vcf.gz \
  -Ou | \
bcftools filter \
  -i 'QUAL>=30' \
  -Ou | \
bcftools filter \
  -e 'FMT/DP<5' \
  -S . \
  -Ou | \
bcftools +fill-tags \
  -Ou \
  -- -t AC,AN,AF,MAF,F_MISSING | \
bcftools view \
  -i 'F_MISSING<0.2 && AC>=2 && AC<=AN-2' \
  -Oz \
  -o nuclear.raw.biallelic.filtered.vcf.gz

bcftools index -t nuclear.raw.biallelic.filtered.vcf.gz
```
---
## 4. Principal component analysis

SNPs were LD-pruned using a 50-variant window, a 10-variant step, and an `r²` threshold of 0.2 before PCA.

```bash
plink2 \
  --vcf nuclear.raw.biallelic.filtered.vcf.gz \
  --set-all-var-ids @:#:\$r:\$a \
  --allow-extra-chr \
  --make-bed \
  --out nuclear.filtered

plink2 \
  --bfile nuclear.filtered \
  --allow-extra-chr \
  --indep-pairwise 50 10 0.2 \
  --out nuclear.filtered.ld

plink2 \
  --bfile nuclear.filtered \
  --allow-extra-chr \
  --extract nuclear.filtered.ld.prune.in \
  --make-bed \
  --out nuclear.filtered.ldpruned

plink2 \
  --bfile nuclear.filtered.ldpruned \
  --allow-extra-chr \
  --pca \
  --out nuclear.filtered.ldpruned.pca
```

[`plot_nuclear_pca.R`](plot_nuclear_pca.R) merges the PCA coordinates with isolate metadata and generates the nuclear PCA visualizations.

```bash
Rscript plot_nuclear_pca.R
```
---
## 5. ADMIXTURE analysis
ADMIXTURE was evaluated from K = 2 to K = 10 using the LD-pruned PLINK dataset.

```bash
for K in {2..10}; do
  admixture \
    -j32 \
    --cv \
    nuclear.filtered.ldpruned.bed \
    "$K" | tee "log$K.out"
done

grep 'CV' log*.out
```

The minimum cross-validation error was observed at K = 5:

```text
K=2:  0.22251
K=3:  0.21971
K=4:  0.21453
K=5:  0.20820
K=6:  0.21445
K=7:  0.21443
K=8:  0.20969
K=9:  0.21265
K=10: 0.21222
```

[`plot_admixture_ancestry.R`](plot_admixture_ancestry.R) combines `nuclear.filtered.ldpruned.5.Q` and `nuclear.filtered.ldpruned.fam` under `nuclear/admixture/`, and isolate metadata to generate the ancestry plot.

```bash
Rscript plot_admixture_ancestry.R
```

[`plot_admixture_across_k.R`](plot_admixture_across_k.R) visualizes the complete K = 2–10 analysis:

- individual ancestry plots for every K
- a combined K = 2–10 ancestry plot using a shared isolate order defined at K = 5
- ordered-isolate tables for every K
- cross-validation error summaries and plots

```bash
Rscript plot_admixture_across_k.R
```
---

## 6. NeighborNet analysis

Pairwise IBS distances were calculated from the filtered nuclear SNP dataset using PLINK 1.9.

```bash
plink \
  --vcf nuclear.raw.biallelic.filtered.vcf.gz \
  --allow-extra-chr \
  --distance square 1-ibs \
  --out nuclear.ibs
```

[`convert_ibs_to_nexus.R`](convert_ibs_to_nexus.R) combines the PLINK distance matrix with isolate metadata and writes a Nexus file containing TAXA, DISTANCES, and TRAITS blocks for NeighborNet analysis in SplitsTree.

```bash
Rscript convert_ibs_to_nexus.R
```

Open the resulting `nuclear_neighbornet_with_traits.nex` file, provided in [`nuclear_neighbornet_with_traits.zip`](nuclear_neighbornet_with_traits.zip), in SplitsTree and select the NeighborNet method to reproduce the network. The Nexus TRAITS block includes the inferred karyotic-state annotations used to color the network in Figure 6C, as well as other metadata used for the nuclear population-structure visualizations.

---

## 7. European and U.S. nuclear diversity

[`calculate_nuclear_diversity_eu_usa.R`](calculate_nuclear_diversity_eu_usa.R) calculates observed heterozygosity (Ho), unbiased expected heterozygosity (Hs), rarefied allelic richness, and rarefied private allelic richness from the complete filtered biallelic nuclear SNP set without LD pruning or SNP thinning.

Population membership is derived from [`data/genotype_metadata.txt`](../data/genotype_metadata.txt). The analysis retains samples marked `Included in analyses = TRUE`, assigns European isolates from `Continent = Europe`, and assigns U.S. isolates from `Country = United States`. Five isolates classified as `Outgroup_French` in the original population analysis (11210, 199, 11213, 192, and 11359) are explicitly excluded from the European group. This reproduces the manuscript comparison of 50 European and 85 U.S. isolates.

Allelic richness and private allelic richness are rarefied to 80 gene copies in each population. Ho and Hs are calculated using all called genotypes in the retained samples and are not rarefied. The VCF is converted to a disk-backed GDS file and processed in chunks using SeqArray.

The original analysis first extracted these samples from the complete filtered SNP dataset without applying additional site-level filtering:

```bash
awk '$2=="Europe" || $2 ~ /^USA/' poplist.txt | cut -f1 > eu_usa_samples.txt

bcftools view \\
  -S eu_usa_samples.txt \\
  -m2 -M2 -v snps \\
  -Oz \\
  -o eu_usa.full_snps.vcf.gz \\
  ../01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz

bcftools index -t eu_usa.full_snps.vcf.gz
```

Here, `poplist.txt` assigned the five French outgroup isolates separately from Europe. Because this step only subsets samples and repeats the biallelic-SNP restriction, the repository script uses the complete `nuclear.raw.biallelic.filtered.vcf.gz` and performs the identical Europe/USA sample selection internally from `genotype_metadata.txt`. No allele-frequency, missingness, or singleton filters are recalculated after population subsetting.

**Inputs**

- `nuclear.raw.biallelic.filtered.vcf.gz`: complete filtered nuclear SNP set generated in Section 3
- [`data/genotype_metadata.txt`](../data/genotype_metadata.txt): sample inclusion and geographic metadata

**Outputs**

- `heterozygosity.csv`: mean Ho and Hs by population
- `rarefied_allelic_richness.csv`: mean rarefied allelic richness per eligible SNP
- `rarefied_private_allelic_richness.csv`: total expected private allelic richness after rarefaction, with raw private-allele counts retained for reference
- `missingness_summary.csv`: population-specific call-rate diagnostics

Run from the `nuclear/` directory after making the filtered VCF available there:

```bash
Rscript calculate_nuclear_diversity_eu_usa.R
```

---

## 8. Outgroup-f3 and pairwise cladality analyses

[`analyze_nuclear_migration_fstatistics.R`](analyze_nuclear_migration_fstatistics.R) evaluates whether globally sampled isolates are more closely associated with the European or U.S. nuclear populations. It calculates outgroup-\(f_3\) statistics and pairwise qpWave cladality tests for the Europe-associated introduction set (Australia, Chile, Canada, and early and late Brazilian populations) and the USA-associated set (Japan, Mexico, and New Zealand).

The analysis uses both `Outgroup_IL4` and `Outgroup_French` as right/outgroup populations. The required population labels are:

- sources: `Europe` and `USA`
- outgroups: `Outgroup_IL4` and `Outgroup_French`
- Europe-associated populations: `Australia_1970`, `Chile_2002`, `Canada_2004`, `Brazil_early`, and `Brazil_late`
- USA-associated populations: `Japan_2005`, `Mexico_2004`, and `NewZealand_2001`

**Inputs**

- `nuclear.raw.biallelic.filtered.geno`
- `nuclear.raw.biallelic.filtered.snp`
- `nuclear.raw.biallelic.filtered.ind`: population assignments in its third column, using the labels listed above

**Outputs**

- `outgroup_f3_europe_associated.csv`
- `pairwise_cladality_europe_associated.csv`
- `outgroup_f3_usa_associated.csv`
- `pairwise_cladality_usa_associated.csv`

Run with the default ADMIXTOOLS prefix:

```bash
Rscript analyze_nuclear_migration_fstatistics.R
```

Alternatively, provide the genotype prefix and output directory:

```bash
Rscript analyze_nuclear_migration_fstatistics.R \\
  nuclear.raw.biallelic.filtered \\
  nuclear_migration_fstatistics
```

The rank-0 qpWave \(P\) value is used as the pairwise cladality test: rejection indicates that the two populations are distinguishable relative to the specified outgroups.

---

## 9. Historical allele-continuity analysis

[`analyze_usa_historical_allele_continuity.R`](analyze_usa_historical_allele_continuity.R) evaluates whether alleles present in historical U.S. groups were retained in later or modern populations. The exact assignments of the 85 U.S. isolates are provided in [`usa_historical_groups.tsv`](usa_historical_groups.tsv): 2 `USA_old1`, 12 `USA_old2_early`, 8 `USA_old2_late`, and 63 `USA_modern` isolates.

For each directional comparison, alleles observed at frequency ≥5% in the focal historical group are classified as informative and scored as retained when observed at least once in the recipient group. The comparisons are:

- `USA_old1` → `USA_modern`
- `USA_old2_early` → `USA_old2_late`
- `USA_old2_early` → `USA_modern`
- `USA_old2_late` → `USA_modern`

The same script additionally calculates whole-genome pairwise IBS distance between focal and recipient isolates, identifies each focal isolate's nearest later or modern isolate, and summarizes the closest historical reference for each modern isolate in 500-kb windows containing at least 100 jointly called SNPs.

**Inputs**

- `nuclear.raw.biallelic.filtered.vcf.gz`: complete filtered nuclear SNP set generated in Section 3
- [`usa_historical_groups.tsv`](usa_historical_groups.tsv): exact historical and modern U.S. group assignments
- `eu_usa_diversity_out/nuclear.raw.biallelic.filtered.gds`: optional reusable GDS generated by Section 7; the script creates it from the VCF when absent

**Outputs**

- `temporal_allele_retention_summary.csv`: observed and informative allele-retention summaries
- `temporal_pairwise_IBS.csv`: all focal–recipient pairwise IBS distances
- `nearest_later_population_isolate_by_IBS.csv`: nearest recipient for each focal isolate
- `windowed_temporal_similarity_500000bp.csv`: window-level closest historical group and isolate
- `windowed_temporal_similarity_summary.csv`: proportions of windows assigned to each historical group for each modern isolate

Run from the `nuclear/` directory:

```bash
Rscript analyze_usa_historical_allele_continuity.R
```

The manuscript's approximately 98% and 96.1% values correspond to `informative_fraction_retained` for `old2_early_to_modern` and `old2_early_to_old2_late`, respectively.
