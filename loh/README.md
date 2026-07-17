python3 compare_clonal_allelle_balance.py --metadata metadata.tsv --sample-column Identifier --lineage-column "near clonal group" --allele-balance-dir ./allele_balance --output-dir pairwise_allele_balance


plink \
  --vcf ../../002.Data_analysis/01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz \
  --distance square 1-ibs \
  --out isolate_ibs

plink \
  --vcf ../../002.Data_analysis/01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz \
  --double-id \
  --geno 0.01 \
  --thin-count 5000 \
  --recode vcf-iid bgz \
  --out poppr_dummy




awk '{print $1}' KG1.list > KG1.samples.txt


bcftools view \
  -S KG1.samples.txt \
  -a \
  -m2 -M2 \
  -v snps \
  -Ou \
  ../../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz  \
| bcftools filter \
  -i 'QUAL>=30' \
  -Ou \
| bcftools filter \
  -e 'FMT/DP<5' \
  -S . \
  -Ou \
| bcftools +fill-tags \
  -Ou \
  -- -t AC,AN,AC_Het,AC_Hom,F_MISSING,NS \
| bcftools view \
  -i 'AC_Het>0' \
  -Oz \
  -o KG1.loh.vcf.gz
  
bcftools index -t KG1.loh.vcf.gz

python3 ../vcf_to_loh_genotype.py --vcf KG1.loh.vcf.gz --out KG1.loh.genotype.out


#homokaryon
python3 ../infer_clonal_loh_topology_free.py   --genotypes KG1.loh.genotype.out   --output-prefix KG1.strict   --min-het-isolates 1   --max-gap 10000   --max-intervening-het 10   --min-markers 100   --min-informative-markers 100   --min-span 10000   --min-loh-fraction 0.97   --merge-gap 10000

#heterokaryon
python3 ../infer_clonal_loh_topology_free.py   --genotypes Brazil.loh.genotype.out   --output-prefix Brazil.strict   --min-het-isolates 1   --max-gap 10000   --max-intervening-het 20   --min-markers 100   --min-informative-markers 100   --min-span 10000   --min-loh-fraction 0.95   --merge-gap 10000
