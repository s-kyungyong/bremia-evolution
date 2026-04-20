
# Detecting SNPs

## Data availability 


## Software version

```
fastp v1.1.0
bwa v2.3
samtools v1.23
picard v3.4.0
```
---

### 1. Read trimming

**📥 Inputs**  
• `R1`: raw read pair 1  
• `R2`: raw read pair 2  

**📥 Outputs**  
• `trimmed R1`: trimmed read pair 1  
• `trimmed R2`: trimmed read pair 2  

  
⚙️⚙️⚙️ 
```
out1="trimmed/trimmed_${R1}"
out2="trimmed/trimmed_${R2}"

fastp \
  -i "$R1" -I "$R2" \
  -o "$out1" -O "$out2" \
  -w "$THREADS" \
  --detect_adapter_for_pe \
  --trim_poly_g \
  --cut_tail --cut_window_size 4 --cut_mean_quality 15 \
  --length_required 40
```
---
### 2. Read alignment  

**📥 Inputs**  
• `trimmed R1`: trimmed read pair 1  
• `trimmed R2`: trimmed read pair 2  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mito.fasta (SF5 mitochondrial genome)  

**📥 Outputs**  
• `*.bam`: alignment outputs  

  
⚙️⚙️⚙️ 
```
bwa-mem2 index -p Bremia "$ref"
bwa-mem2 mem -t "$THREADS" Bremia "$r1" "$r2" 2> "$log" | \
samtools sort -@ "$THREADS" -o "$raw_bam" - 2>> "$log"
samtools index -@ "$THREADS" "$raw_bam" 2>> "$log"
```
---
### 3. Duplicate marking  

For merged bam files, the same read group was assigned to all reads, and this step was run.   

**📥 Inputs**  
• `*.bam`: alignment outputs  

**📥 Outputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs  

  
⚙️⚙️⚙️ 
```
picard MarkDuplicates \
  I="$raw_bam" \
  O="$dedup_bam" \
  M="$dedup_metrics" \
  CREATE_INDEX=true \
  VALIDATION_STRINGENCY=SILENT \
  2>> "$log"
```
---
### 4. SNP calling   

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mito.fasta (SF5 mitochondrial genome)  

**📥 Outputs**  
• `*.vcf.gz`: variant calls  

  
⚙️⚙️⚙️ 
```
gatk HaplotypeCaller \
    -R "$reference" \
    -I "$dedup_bam" \
    -O "${accession}.vcf.gz"
```

```
gatk HaplotypeCaller \
  -R reference.fa \
  -I sample.dedup.bam \
  -L mitochondria \
  --sample-ploidy 1 \
  -ERC GVCF \
  -O sample.mito.g.vcf.gz
```
  
---


# Mitochondria analyses


bcftools merge -Oz -o all_mito.vcf.gz ../../001.Merge_Final/*/*.mito.g.vcf.gz
bcftools view all_mito.gz | grep -v "#" | wc -l
2534

bcftools view -v snps,indels all_mito.vcf.gz -Ou | bcftools filter -e 'QUAL<30' -Oz -o all_mito.filtered.vcf.gz

bcftools view -v snps all_mito.vcf.gz -Ou | bcftools filter -e 'QUAL<30' -Ou | bcftools view  -i 'F_MISSING<0.3' -Oz -o all_mito.filtered.vcf.gz
bcftools view all_mito.filtered.vcf.gz | grep -v "#" | wc -l
322

python ../../../Software/vcf2phylip/vcf2phylip.py --input all_mito.filtered.vcf.gz
Total of genotypes processed: 322
Genotypes excluded because they exceeded the amount of missing data allowed: 0
Genotypes that passed missing data filter but were excluded for being MNPs: 83
SNPs that passed the filters: 239

iqtree -s all_mito.filtered.min4.phy -m GTR+ASC -B 1000 --bnni -nt AUTO -o 203



plink --vcf all_mito.filtered.vcf.gz --allow-extra-chr --make-bed --out mito
plink --bfile mito --allow-extra-chr --pca --out mito.pca




