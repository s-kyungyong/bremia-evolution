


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
  mosdepth --by 10000 ${sample}.mosdepth "$outbam"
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
• `inclusive.all_snps.clean_mappable.snps.vcf.gzd`: variants across regions of interests

⚙️⚙️⚙️ 
```
bedtools intersect -header -a ../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz -b SF5.mappable_positions.bed -u | bgzip > inclusive.all_snps.clean_mappable.snps.vcf.gz
```

----
### 3. Isolate variants across those regions


bcftools view   --threads 4   -s 10996   -Ou   inclusive.all_snps.clean_mappable.snps.vcf.gz | bcftools +fill-tags   --threads 4   -Ou   -- -t AC,AN | bcftools view   --threads 4   -i 'GT="het" && AC=1 && AN=2'   -Oz -o 266A.clean_mappable.het_sites.vcf.gz


sample=266A
vcf=inclusive.all_snps.clean_mappable.snps.vcf.gz

bcftools query \
  -s 10996 \
  -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%DP\t%AD]\n' \
  inclusive.all_snps.clean_mappable.snps.vcf.gz \
| awk -F'\t' '$5 ~ /0[\/|]1|1[\/|]0/ {
    split($7, ad, ",");
    if (ad[1]+ad[2] >= 10 && ad[1] >= 3 && ad[2] >= 3) {
      ab = ad[2] / (ad[1] + ad[2]);
      print $1, $2, $5, $6, ad[1], ad[2], ab
    }
  }' OFS='\t' \
> 266A.clean_mappable.het_allele_balance.tsv
