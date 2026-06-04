# Karyon analyses

## Data availability 


## Software version

```
bcftools v1.23.1
mosdepth v0.3.10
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

### 3. Allell balance

**📥 Inputs**  
• `*.confident_windows.vcf.gz`: variant call outputs for each isolate across confident windows  

**📥 Outputs**  
• `${sample}.biallelic_het_snps.AD10.allele_balance.tsv`: allell balance estimation per isolate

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



### 3. heterozygosity
```
for vcf in *.confident_windows.vcf.gz; do
  sample=$(basename "$vcf" .confident_windows.vcf.gz)

  het=$(bcftools view \
    --threads 4 \
    -H \
    -m2 -M2 \
    -v snps \
    -i 'GT="het"' \
    "$vcf" 2>/dev/null | wc -l)

  echo -e "${sample}\t${het}"
done

```

### 4. ALLEL BALANCE

mkdir -p allele_balance

for vcf in solate_confident_vcf/*.confident_windows.vcf.gz; do
  sample=$(basename "$vcf" .confident_windows.vcf.gz)

  echo "Processing $sample"

  bcftools view \
    --threads 4 \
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
--> for Kyle's sript keep frebeys style
```


########################################################################
########################################################################



### 1. Identifying cleanly mappable regions

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs for SF5

**📥 Outputs**  
• `SF5.mappable_positions.bed`: coordinates of confidently mappable regions in SF5

⚙️⚙️⚙️ 
```
for sample in 266A 266B 266C; do
  inbam="${sample}.dedup.sorted.bam"
  outbam="${sample}.primary.mapq30.bam"
  
  samtools view -b -q 30 -F 2308 "$inbam" > "$outbam"
  samtools index "$outbam"
  mosdepth --by 5000 ${sample}.mosdepth "$outbam"
done

# regions were selected using Define_mappable_positions.R
Rscript Define_mappable_positions.R
```

----
### 2. Isolate variants across those regions

**📥 Inputs**  
• `SF5.mappable_positions.bed`: coordinates of confidently mappable regions in SF5
• `inclusive.all_snps.vcf.gz`: joint variant calls

**📥 Outputs**  
• `inclusive.all_snps.clean_mappable.vcf.gz`: variants across regions of interests

⚙️⚙️⚙️ 
```
bedtools intersect -header -a inclusive.all_snps.vcf.gz -b SF5.mappable_positions.bed -u | bgzip > inclusive.all_snps.clean_mappable.vcf.gz
```

----
### 3. Heterozygous sites

**📥 Inputs**  
• `inclusive.all_snps.clean_mappable.snps.vcf.gz`: variants across regions of interests

**📥 Outputs**  


```
vcf="inclusive.all_snps.clean_mappable.vcf.gz"
meta="isolate_metadata.txt"

mkdir -p het_sites allele_balance

tail -n +2 "$meta" | while IFS=$'\t' read -r Identifier Isolate Year County State Continent Country Group mito_depth mito_breadth nuclear_depth nuclear_breadth; do
  sample="$Identifier"

  echo "Processing $sample"

  bcftools view \
    --threads 4 \
    -s "$sample" \
    -Ou \
    "$vcf" \  
  | bcftools +fill-tags \
    --threads 4 \
    -Ou \
    -- -t AC,AN \
  | bcftools view \
    --threads 4 \
    -i 'GT="het" && AC=1 && AN=2' \
    -Oz -o "het_sites/${sample}.clean_mappable.het_sites.vcf.gz"

  tabix -p vcf "het_sites/${sample}.clean_mappable.het_sites.vcf.gz"
done
```


```
for vcf in *.vcf.gz; do
  sample=$(basename "$vcf" | cut -d "." -f1)
  het=$(bcftools view --threads 16 -H "$vcf" | wc -l)
  echo -e "${sample}\t${het}"
done > heterozygous_snp_counts.tsv
```


explain the parameters:

----

```
vcf="inclusive.all_snps.clean_mappable.snps.vcf.gz"
meta="isolate_metadata.txt"

mkdir -p allele_balance

tail -n +2 "$meta" | while IFS=$'\t' read -r Identifier Isolate Year County State Continent Country Group mito_depth mito_breadth nuclear_depth nuclear_breadth; do
  sample="$Identifier"

  echo "Processing $sample"

  bcftools query \
    -s "$sample" \
    -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%DP\t%AD]\n' \
    "$vcf" \
  | awk -F'\t' '$5 ~ /0[\/|]1|1[\/|]0/ {
      split($7, ad, ",");
      if (ad[1]+ad[2] >= 10 && ad[1] >= 3 && ad[2] >= 3) {
        ab = ad[2] / (ad[1] + ad[2]);
        print $1, $2, $5, $6, ad[1], ad[2], ab #chrom, pos, ref, alt, ref_depth, alt_depth alt_balance
      }
    }' OFS='\t' \
    > "allele_balance/${sample}.clean_mappable.het_allele_balance.tsv"
done
```

