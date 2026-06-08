# Karyon analyses

## Data availability 


## Software version

```
bcftools v1.23.1
mosdepth v0.3.10
freebayes v1.3.10
```

### 1. Identifying cleanly mappable regions

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs in 'bam.list'

**📥 Outputs**  
• `mosdepth_5kb_confident_summary.tsv`: mosdepth outputs  
• `*.nuclear.median_0.7_1.3x.bed`: confidence genomic windows for each isolates

⚙️⚙️⚙️ 
```
mkdir -p mapq30_primary mosdepth_5kb

while read -r bam; do
  sample=$(basename "$bam" | cut -d "." -f 1)

  inbam="$bam"
  outbam="mapq30_primary/${sample}.primary.mapq30.bam"

  #get primary alignmetns with q >= 30
  samtools view -@16 -b -q 30 -F 2308 "$inbam" > "$outbam"
  samtools index -@16 "$outbam"

  #get statistics for 5kb windows
  mosdepth -n --by 5000 --threads 16 \
    "mosdepth_5kb/${sample}.mosdepth" \
    "$outbam"

done < bam_list.txt
```
```
python define_confident_windows.py \
  -i mosdepth_5kb \
  -o confident_windows \
  -s mosdepth_5kb_confident_summary.tsv
```
--------------

### 2. isolate-specific vcf

**📥 Inputs**  
• `inclusive.all_snps.vcf.gz`: raw joint variant call output for all chromosomes  
• `*.nuclear.median_0.7_1.3x.bed`: confidence genomic windows for each isolates  

**📥 Outputs**  
• `*.confident_windows.vcf.gz`: variant call outputs for each isolate across confident windows  

⚙️⚙️⚙️ 
```
# Input files
vcf="inclusive.all_snps.vcf.gz"
sample_map="accession.list"

while read -r identifier sample; do
  bed="mosdepth_5kb/confident_windows/${sample}.nuclear.median_0.7_1.3x.bed"
  outvcf="${outdir}/${identifier}.confident_windows.vcf.gz"

  bcftools view \
    --threads 4 \
    -a \
    -s "$identifier" \
    -Ou \
    "$vcf" |
  bcftools view \
    --threads 4 \
    -R "$bed" \
    -Oz \
    -o "$outvcf" \
    -

  tabix -f -p vcf "$outvcf"

done < "$sample_map"
```

--------------

### 3. Allele balance

**📥 Inputs**  
• `*.confident_windows.vcf.gz`: variant call outputs for each isolate across confident windows  

**📥 Outputs**  
• `*.biallelic_het_snps.AD10.allele_balance.tsv`: allell balance estimation per isolate

⚙️⚙️⚙️ 
```
mkdir -p allele_balance
for vcf in isolate_confident_vcf/*.confident_windows.vcf.gz; do
  sample=$(basename "$vcf" .confident_windows.vcf.gz)

  bcftools view \
    --threads 20 \
    -m2 -M2 \
    -v snps \
    -i 'GT="het"' \
    "$vcf" \
  | bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%DP\t%AD]\n' \
  | awk -F'\t' -v OFS='\t' -v sample="$sample" '
      BEGIN {
        print "sample", "chrom", "pos", "ref", "alt", "gt", "dp", "ref_depth", "alt_depth", "allele_balance"
      }
      {
        split($7, ad, ",")
        ref_depth = ad[1]
        alt_depth = ad[2]
        total_ad = ref_depth + alt_depth

        if (total_ad >= 10) {
          ab = alt_depth / total_ad
          print sample, $1, $2, $3, $4, $5, $6, ref_depth, alt_depth, ab
        }
      }
    ' > "allele_balance/${sample}.biallelic_het_snps.AD10.allele_balance.tsv"
done
```

--------------


### 4. VCFvariance

**📥 Inputs**  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mito.fasta (SF5 mitochondrial genome)  
• `*.dedup.sorted.bam`: deduplicated alignment outputs in 'bam.list'

**📥 Outputs**  
• `*.freebayes.vcf`: variant calls from freebayes  
* `VCFVariance.variance.log`: analysis output from VCFvariance

⚙️⚙️⚙️ 
```
ref="reference.fa"
while read -r folder cov; do
  vcf="${folder}.freebayes.vcf"
  freebayes \
    -f "$ref" \
    --min-base-quality 20 \
    --min-mapping-quality 30 \
    ${folder}/*.bam > "${folder}/${vcf}"

  # this python script is re-implementation of https://github.com/kfletcher88/VCFvariance
  python VCFvariance.py \
      -i "${folder}/${vcf}" \
      -e mitochondria \
      -c "$cov"
#      -p 0 # turn on this parameter if the sample is classified as haploid
```
--------------

### 5. Heterozygosity

**📥 Inputs**  
• `*.nuclear.median_0.7_1.3x.bed`: confidence genomic windows for each isolates  
• `*.confident_windows.vcf.gz`: variant call outputs for each isolate across confident windows  

**📥 Outputs**  

```
#!/usr/bin/env bash
set -euo pipefail

sample_map="accession.list"
out="heterozygous.list"

echo -e "identifier\tsample\tconfident_bp\thet_sites\thet_sites_per_bp\thet_sites_per_mb" > "$out"

while read -r identifier sample; do

  bed="mosdepth_5kb/confident_windows/${sample}.nuclear.median_0.7_1.3x.bed"
  vcf="isolate_confident_vcf/${identifier}.confident_windows.vcf.gz"

  bp=$(awk '{sum += $3 - $2} END {print sum + 0}' "$bed")
  het=$(bcftools view -H -m2 -M2 -i 'GT="het"' -v snps "$vcf" | wc -l)

  awk -v identifier="$identifier" \
      -v sample="$sample" \
      -v bp="$bp" \
      -v het="$het" \
      'BEGIN {
        if (bp > 0) {
          print identifier "\t" sample "\t" bp "\t" het "\t" het / bp "\t" het / bp * 1000000
        } else {
          print identifier "\t" sample "\t" bp "\t" het "\tNA\tNA"
        }
      }' >> "$out"

done < "$sample_map"
```



```
for vcf in *.vcf.gz; do
  sample=$(basename "$vcf" | cut -d "." -f1)
  het=$(bcftools view --threads 16 -H "$vcf" | wc -l)
  echo -e "${sample}\t${het}"
done > heterozygous_snp_counts.tsv
```

--------------

### 6. Screening homokaryon lineages 

**📥 Inputs**  
• `inclusive.all_snps.vcf.gz`: raw joint variant call output for all chromosomes  

**📥 Outputs**  
• `*.confident_windows.vcf.gz`: variant call outputs for each isolate across confident windows  

```
bcftools query   -f '%CHROM\t%POS[\t%GT:%AD]\n'   ../01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz   > inclusive.all_snps.biallelic.filtered.GTAD.tsv
bcftools query -l inclusive.all_snps.biallelic.filtered.vcf.gz > samples.txt

awk 'NR > 1 && $2 == "heterokaryon" {print $1}' metadata.list > heterokaryon_targets.txt
awk 'NR > 1 && $2 == "heterokaryon" {print $1}' metadata.list > heterokaryon_targets.txt
```

```
TARGET_LIST="heterokaryon_targets.txt"
TARGET=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TARGET_LIST")

if [[ -z "$TARGET" ]]; then
    echo "No target found for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

echo "Running target: $TARGET"
echo "Started: $(date)"
echo "Host: $(hostname)"

python3 het_ab_pair_screen.py \
  --gt-ad-table inclusive.all_snps.biallelic.filtered.GTAD.tsv \
  --samples samples.txt \
  --no-header \
  --metadata metadata.list \
  --target "$TARGET" \
  --out "ab_pair_screen_outputs/${TARGET}.AB_pair_screen.tsv" \
  --n-sites 100000 \
  --replicates 3 \
  --seed "${SLURM_ARRAY_TASK_ID}" \
  --min-target-depth 10 \
  --min-hom-depth 5 \
  --target-ab-min 0.2 \
  --target-ab-max 0.8 \
  --min-usable-sites 10000

echo "Finished: $(date)"

cat ab_pair_screen_outputs/*.AB_pair_screen.tsv > heterokaryon.AB_pair_screen.tsv
```

--------------

### 7. Simulating heterokaryon

Two homokaryons with similar mean alignment depths will be merged. 12035 (30|A19M2230) is fixed, and one of these homokaryons were used: 10854 (8|1825EZ), 106 (106|C05R1034), 10242 (130B|C14C1485), 12296 (65B|BL28EU), 122A (122A|C13A1410), OR 12038 (142|C18M2011). The target heterokaryon for comparison is 12166 (34|A20M2242).

**📥 Inputs**  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mito.fasta (SF5 mitochondrial genome)  
• `*.dedup.sorted.bam`: deduplicated alignment outputs in 'bam.list'

**📥 Outputs**  
• `*.comparison.tsv`: SNP comparison outputs
* `VCFVariance.variance.log`: analysis output from VCFvariance

```
homo1="30"

for homo2 in 8 106 130B 65B 122A 142; do
    folder="${homo1}-${homo2}"
    mkdir -p "$folder"

    bam1=$(find "../../001.Merge_Final/${homo1}" -maxdepth 1 -name "*.bam" -print -quit)
    bam2=$(find "../../001.Merge_Final/${homo2}" -maxdepth 1 -name "*.bam" -print -quit)

    samtools merge \
        -@ 40 \
        -u \
        - "$bam1" "$bam2" |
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
```
homo1="30"
ref="quobyte/fzmichelgrp/skyungyong/01.Bremia-GenoPheno/0000.Reference/SF5.reference.fa"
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
        -o "${folder}/${folder}.normalized.vcf"
done
```
```
#for heterokaryon
bcftools norm  -f "$ref" -m -any ../../001.Merge_Final/34/34.freebayes.vcf > 34.freebayes.normalized.vcf 

vcf1="34.freebayes.normalized.vcf"
for folder in 30-*; do
    vcf2="${folder}/${folder}.normalized.vcf"

    python3 compare_common_het_ab.py \
        --vcf1 "$vcf1" \
        --vcf2 "$vcf2" \
        --label1 "34" \
        --label2 "$folder" \
        --min-dp 20 \
        --min-ab 0.2 \
        --max-ab 0.8 \
        --out "34_${folder}.comparison.tsv" \
        --discordant-out "34_${folder}.discordant.tsv" \
        > "34_${folder}.log" 2>&1
done
```
```
Rscript visualize_delta_ab.R
```
