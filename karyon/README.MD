

samtools view -b -q 30 -F 2308 ../../001.Merge_Final/266A/266A.dedup.sorted.bam > 266A.primary.bam
samtools view -b -q 30 -F 2308 ../../001.Merge_Final/266B/266B.dedup.sorted.bam > 266B.primary.bam
samtools view -b -q 30 -F 2308 ../../001.Merge_Final/266C/266C.dedup.sorted.bam > 266C.primary.bam

for bam in *.bam; do samtools index $bam; done

mosdepth --by 10000 --threads 16 266A.mosdepth 266A.primary.bam
mosdepth --by 10000 --threads 16 266B.mosdepth 266B.primary.bam
mosdepth --by 10000 --threads 16 266C.mosdepth 266C.primary.bam


bedtools intersect -header -a ../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz -b SF5.mappable_positions.bed -u | bgzip > inclusive.all_snps.clean_mappable.snps.vcf.gz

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
