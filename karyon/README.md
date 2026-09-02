# Karyon analyses

## Data availability
Primary inputs and joint variant calls are deposited on [Zenodo](https://doi.org/10.5281/zenodo.21223912):  

- [`BlacSF5-v10.2.fasta`](https://doi.org/10.5281/zenodo.21223912): nuclear reference assembly used for read alignment and variant calling
- [`SF5_mitochondria.fasta`](https://doi.org/10.5281/zenodo.21223912): mitochondrial reference combined with the nuclear assembly during alignment
- [`nuclear.raw.vcf.gz`](https://doi.org/10.5281/zenodo.21223912): joint nuclear variant calls used as input for SNP filtering

## Software
```text
bcftools v1.23.1
freebayes v1.3.10
mosdepth v0.3.10
samtools v1.23.1
```
---

## Analyses

### 1. Defining confidently mappable nuclear regions

Deduplicated alignments are restricted to primary alignments with mapping quality ≥30. Mosdepth summarizes coverage in 5-kb windows, and [`define_confident_windows.py`](define_confident_windows.py) retains sample-specific windows with normalized depth between 0.7× and 1.3× the nuclear median.

**Inputs**

- `bam_list.txt`: one deduplicated BAM path per line
- `*.dedup.sorted.bam`: deduplicated alignment outputs from [`../alignment/`](../alignment/)

**Outputs**

- `mosdepth_5kb/*.regions.bed.gz`: coverage in 5-kb windows
- `mosdepth_5kb_confident_summary.tsv`: per-isolate callable-region summary
- `confident_windows/*.nuclear.median_0.7_1.3x.bed`: confidently mappable nuclear windows for each isolate

```bash
mkdir -p mapq30_primary mosdepth_5kb confident_windows

while read -r bam; do
  sample=$(basename "$bam" | cut -d "." -f 1)
  outbam="mapq30_primary/${sample}.primary.mapq30.bam"

  samtools view -@ 16 -b -q 30 -F 2308 "$bam" > "$outbam"
  samtools index -@ 16 "$outbam"

  mosdepth -n --by 5000 --threads 16 \
    "mosdepth_5kb/${sample}.mosdepth" \
    "$outbam"
done < bam_list.txt

python3 define_confident_windows.py \
  -i mosdepth_5kb \
  -o confident_windows \
  -s mosdepth_5kb_confident_summary.tsv
```

---
### 2. Generating isolate-specific confident-region VCFs

Each isolate is extracted from the joint nuclear VCF and restricted to its sample-specific confidently mappable windows.

**Inputs**

- `nuclear.raw.vcf.gz`: joint nuclear SNP calls
- `confident_windows/*.nuclear.median_0.7_1.3x.bed`: isolate-specific confident windows
- [`accessions.list`](accessions.list): VCF identifier-to-sample-name mapping

**Outputs**

- `isolate_confident_vcf/*.confident_windows.vcf.gz`: isolate-specific variant calls within confident windows and their tabix indexes

```bash
vcf="nuclear.raw.vcf.gz"
sample_map="accessions.list"
outdir="isolate_confident_vcf"
mkdir -p "$outdir"

while read -r identifier sample; do
  bed="confident_windows/${sample}.nuclear.median_0.7_1.3x.bed"
  outvcf="${outdir}/${identifier}.confident_windows.vcf.gz"

  bcftools view --threads 4 -a -s "$identifier" -Ou "$vcf" |
    bcftools view --threads 4 -R "$bed" -Oz -o "$outvcf" -

  tabix -f -p vcf "$outvcf"
done < "$sample_map"
```

---
### 3. Calculating per-isolate allele balance

For each isolate, biallelic heterozygous SNPs with total allele depth ≥10 are retained. Alternate-allele balance is calculated as ALT depth divided by the sum of REF and ALT depths.

**Inputs**

- `isolate_confident_vcf/*.confident_windows.vcf.gz`

**Outputs**

- `allele_balance/*.biallelic_het_snps.AD10.allele_balance.tsv`: per-site allele-balance values used for genome-wide summaries and visualization

```bash
mkdir -p allele_balance

for vcf in isolate_confident_vcf/*.confident_windows.vcf.gz; do
  sample=$(basename "$vcf" .confident_windows.vcf.gz)

  bcftools view --threads 20 -m2 -M2 -v snps -i 'GT="het"' "$vcf" |
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%DP\t%AD]\n' |
    awk -F'\t' -v OFS='\t' -v sample="$sample" '
      BEGIN {
        print "sample", "chrom", "pos", "ref", "alt", "gt", "dp", "ref_depth", "alt_depth", "allele_balance"
      }
      {
        split($7, ad, ",")
        ref_depth = ad[1]
        alt_depth = ad[2]
        total_ad = ref_depth + alt_depth
        if (total_ad >= 10) {
          print sample, $1, $2, $3, $4, $5, $6, ref_depth, alt_depth, alt_depth / total_ad
        }
      }
    ' > "allele_balance/${sample}.biallelic_het_snps.AD10.allele_balance.tsv"
done
```
---
### 4. Allele-balance PCA and representative distributions (Figure 6A–B)

[`analyze_allele_balance_pca.R`](analyze_allele_balance_pca.R) converts each isolate's allele-balance distribution into normalized histogram features across the 0.2–0.8 interval, performs PCA, and applies K-means clustering with K = 2. It produces the Figure 6A PCA coordinates and karyotic-state clustering, along with supporting plots and summary tables.

**Inputs**

- `allele_balance/*.biallelic_het_snps.AD10.allele_balance.tsv`: per-isolate allele-balance tables generated in Section 3
- `../data/genotype_metadata.txt`: isolate metadata used to annotate PCA plots

**Outputs**

- `allele_balance_distribution_pca.pca_clusters_with_metadata.tsv`: PCA coordinates, cluster assignments, heterozygous-site counts, and metadata
- `allele_balance_distribution_pca.histogram_features.tsv`: normalized histogram features
- `allele_balance_distribution_pca.summary_stats.tsv`: per-isolate allele-balance summaries
- `allele_balance_distribution_pca.PCA_by_cluster.{pdf,png}`: Figure 6A source visualization
- additional PCA and density plots colored by available metadata

```bash
Rscript analyze_allele_balance_pca.R \
  allele_balance \
  ../data/genotype_metadata.txt \
  allele_balance_distribution_pca
```

[`plot_allele_balance_distributions.R`](plot_allele_balance_distributions.R) plots one isolate at a time and shades the 0.2–0.8 allele-balance interval. It was used to generate the representative isolate distributions assembled into Figure 6B.

```bash
mkdir -p representative_distributions
Rscript plot_allele_balance_distributions.R \
  allele_balance/115.biallelic_het_snps.AD10.allele_balance.tsv \
  representative_distributions/115.allele_balance
```
---

### 5. Running VCFvariance

[`VCFvariance.py`](VCFvariance.py) is a Python reimplementation of the original [VCFvariance workflow](https://github.com/kfletcher88/VCFvariance). FreeBayes calls variants independently for each isolate, after which VCFvariance summarizes allele-balance distributions while excluding the mitochondrial contig.

**Inputs**

- `SF5.reference.fa`: combined nuclear and mitochondrial reference
- `sample_coverage.list`: sample name and expected coverage
- `*.dedup.sorted.bam`: deduplicated alignments

**Outputs**

- `*.freebayes.vcf`: per-isolate FreeBayes calls
- `VCFvariance.log`: VCFvariance summary and inferred karyotic-state diagnostic

```bash
ref="SF5.reference.fa"

while read -r sample cov; do
  vcf="${sample}.freebayes.vcf"

  freebayes \
    -f "$ref" \
    --min-base-quality 20 \
    --min-mapping-quality 30 \
    "${sample}"/*.bam > "${sample}/${vcf}"

  python3 VCFvariance.py \
    -i "${sample}/${vcf}" \
    -e mitochondria \
    -c "$cov" \
    --log VCFvariance.log
done < sample_coverage.list
```
---

### 6. Summarizing heterozygosity

The number of biallelic heterozygous SNPs is normalized by the total length of confidently mappable sequence for each isolate.

**Inputs**

- `confident_windows/*.nuclear.median_0.7_1.3x.bed`
- `isolate_confident_vcf/*.confident_windows.vcf.gz`
- [`accessions.list`](accessions.list)

**Outputs**

- `heterozygosity.tsv`: confident sequence length, heterozygous SNP count, and heterozygosity per base and per megabase

```bash
sample_map="accessions.list"
out="heterozygosity.tsv"

echo -e "identifier\tsample\tconfident_bp\thet_sites\thet_sites_per_bp\thet_sites_per_mb" > "$out"

while read -r identifier sample; do
  bed="confident_windows/${sample}.nuclear.median_0.7_1.3x.bed"
  vcf="isolate_confident_vcf/${identifier}.confident_windows.vcf.gz"

  bp=$(awk '{sum += $3 - $2} END {print sum + 0}' "$bed")
  het=$(bcftools view -H -m2 -M2 -i 'GT="het"' -v snps "$vcf" | wc -l)

  awk -v identifier="$identifier" -v sample="$sample" -v bp="$bp" -v het="$het" \
    'BEGIN {
      if (bp > 0) {
        print identifier "\t" sample "\t" bp "\t" het "\t" het / bp "\t" het / bp * 1000000
      } else {
        print identifier "\t" sample "\t" bp "\t" het "\tNA\tNA"
      }
    }' >> "$out"
done < "$sample_map"
```
---
### 7. Screening homokaryon pairs (Figure 6D)

[`het_ab_pair_screen.py`](het_ab_pair_screen.py) randomly samples 100,000 heterozygous sites from each target heterokaryon and evaluates all pairwise combinations of inferred homokaryons. It reports the fraction of target sites compatible with each pair and the allele-balance difference between the observed and reconstructed profiles.

**Inputs**

- `nuclear.all_snps.biallelic.filtered.vcf.gz`: filtered joint nuclear SNP calls
- `metadata.list`: sample and inferred karyotic state
- `samples.txt`: sample order extracted from the VCF

**Outputs**

- `ab_pair_screen_outputs/*.AB_pair_screen.tsv`: replicate-level results for each target heterokaryon
- `heterokaryon.AB_pair_screen.tsv`: combined homokaryon-pair screening results used for Figure 6D and Table S5

```bash
vcf="nuclear.all_snps.biallelic.filtered.vcf.gz"

bcftools query -f '%CHROM\t%POS[\t%GT:%AD]\n' "$vcf" \
  > nuclear.all_snps.biallelic.filtered.GTAD.tsv
bcftools query -l "$vcf" > samples.txt

awk 'NR > 1 && tolower($2) == "heterokaryon" {print $1}' metadata.list \
  > heterokaryon_targets.txt

TARGET=$(sed -n "${SLURM_ARRAY_TASK_ID}p" heterokaryon_targets.txt)

python3 het_ab_pair_screen.py \
  --gt-ad-table nuclear.all_snps.biallelic.filtered.GTAD.tsv \
  --samples samples.txt \
  --no-header \
  --metadata metadata.list \
  --target "$TARGET" \
  --out "ab_pair_screen_outputs/${TARGET}.AB_pair_screen.tsv" \
  --n-sites 100000 \
  --replicates 3 \
  --seed "$SLURM_ARRAY_TASK_ID" \
  --min-target-depth 10 \
  --min-hom-depth 5 \
  --target-ab-min 0.2 \
  --target-ab-max 0.8 \
  --min-usable-sites 10000
```

After all array jobs finish:

```bash
first=$(find ab_pair_screen_outputs -name '*.AB_pair_screen.tsv' | sort | head -n 1)
head -n 1 "$first" > heterokaryon.AB_pair_screen.tsv

find ab_pair_screen_outputs -name '*.AB_pair_screen.tsv' -print0 | sort -z |\
  while IFS= read -r -d '' file; do
    tail -n +2 "$file"
  done >> heterokaryon.AB_pair_screen.tsv
```
---
### 8. Comparing observed and synthetic heterokaryons (Figure 6E)

Synthetic heterokaryon-like alignments were generated by merging pairs of inferred homokaryons with similar mean alignment depths. A19M2230 (identifier 30; KG1) was paired with 1825EZ, C05R1034, C14C1485, BL28EU, C13A1410, or C18M2011. Their allele-balance profiles were compared with A20M2242 (identifier 34; KG2).

[`compare_common_het_ab.py`](compare_common_het_ab.py) compares observed and synthetic profiles at shared heterozygous biallelic SNPs, reorienting reversed REF/ALT representations before calculating signed and absolute allele-balance differences. [`visualize_delta_ab.R`](visualize_delta_ab.R) plots the residual distribution for a selected comparison.

**Inputs**

- `SF5.reference.fa`
- deduplicated BAMs for the component homokaryons
- `34.freebayes.normalized.vcf.gz`: normalized calls for A20M2242
- normalized FreeBayes VCFs generated from the synthetic mixtures

**Outputs**

- `34_30-*.comparison.tsv`: compatible shared-SNP allele-balance comparisons
- `34_30-*.discordant.tsv`: positions with incompatible or ambiguous allele representations
- `34_30-*.log`: comparison summaries
- `allele_balance_residuals.pdf`: representative residual distribution used for Figure 6E

Merge component alignments and assign a single read group to each synthetic sample:

```bash
homo1="30"

for homo2 in 8 106 130B 65B 122A 142; do
  folder="${homo1}-${homo2}"
  mkdir -p "$folder"

  bam1=$(find "$homo1" -maxdepth 1 -name "*.bam" -print -quit)
  bam2=$(find "$homo2" -maxdepth 1 -name "*.bam" -print -quit)

  samtools merge -@ 40 -u - "$bam1" "$bam2" |
    samtools addreplacerg \
      -@ 40 \
      -m overwrite_all \
      -r "ID:${folder}" \
      -r "SM:${folder}" \
      -r "LB:${folder}" \
      -r "PL:ILLUMINA" \
      -o "${folder}/${folder}.bam" \
      -

  samtools index -@ 40 "${folder}/${folder}.bam"
done
```

Call and normalize variants:

```bash
ref="SF5.reference.fa"
homo1="30"

for homo2 in 8 106 130B 65B 122A 142; do
  folder="${homo1}-${homo2}"

  freebayes \
    -f "$ref" \
    --min-base-quality 20 \
    --min-mapping-quality 30 \
    -b "${folder}/${folder}.bam" \
    > "${folder}/${folder}.vcf"

  bcftools norm \
    -f "$ref" \
    -m -any \
    "${folder}/${folder}.vcf" \
    -Oz \
    -o "${folder}/${folder}.normalized.vcf.gz"

  tabix -f -p vcf "${folder}/${folder}.normalized.vcf.gz"
done

bcftools norm -f "$ref" -m -any 34/34.freebayes.vcf -Oz \
  -o 34.freebayes.normalized.vcf.gz
tabix -f -p vcf 34.freebayes.normalized.vcf.gz
```

Compare observed and synthetic allele balances:

```bash
vcf1="34.freebayes.normalized.vcf.gz"

for folder in 30-*; do
  python3 compare_common_het_ab.py \
    --vcf1 "$vcf1" \
    --vcf2 "${folder}/${folder}.normalized.vcf.gz" \
    --label1 "34" \
    --label2 "$folder" \
    --min-dp 20 \
    --min-ab 0.2 \
    --max-ab 0.8 \
    --out "34_${folder}.comparison.tsv" \
    --discordant-out "34_${folder}.discordant.tsv" \
    > "34_${folder}.log" 2>&1
done

Rscript visualize_delta_ab.R
```

---
### 9. Visualization of karyotic diversity across NeighborNet
Figure 6C was generated from the annotated `nuclear_neighbornet_with_traits.nex` file distributed in [`../nuclear/nuclear_neighbornet_with_traits.zip`](../nuclear/nuclear_neighbornet_with_traits.zip). The Nexus file contains the nuclear 1−IBS distance matrix together with isolate trait annotations, including inferred karyotic state. It can be opened in SplitsTree, analyzed with NeighborNet, and colored by the embedded karyon trait; no additional R plotting script is required.
