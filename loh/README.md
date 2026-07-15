


awk '{print $1}' KG1.list > KG1.samples.txt

# 1. Subset to one clonal lineage
awk '{print $1}' KG1.list > KG1.samples.txt

bcftools view \
  -S KG1.samples.txt \
  -m2 -M2 -v snps \
  -a \
  -f PASS \
  -Oz \
  -o KG1.subset.vcf.gz \
  ../../01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz

bcftools index -t KG1.subset.vcf.gz

bcftools view \
  -i 'AC>0 && AC<AN' \
  -Oz \
  -o KG1.variable.vcf.gz \
  KG1.subset.vcf.gz

bcftools index -t KG1.variable.vcf.gz

plink2 \
  --vcf KG1.variable.vcf.gz \
  --double-id \
  --allow-extra-chr \
  --make-bed \
  --out KG1
  
plink \
  --bfile KG1 \
  --allow-extra-chr \
  --distance square 1-ibs \
  --out KG1
