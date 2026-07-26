# Karyon analyses

## Data availability 


## Software version

```
bcftools v1.23.1
mosdepth v0.3.10
freebayes v1.3.10
```


### 1. Identifying low-divergence groups

**📥 Inputs**  
• `inclusive.all_snps.biallelic.filtered.vcf.gz`: filtered joint variant call output for all chromosomes  

**📥 Outputs**    
• `isolate_ibs.mdist.id`: 
• `isolate_ibs.mdist`: 

⚙️⚙️⚙️ 
```
plink \
  --vcf inclusive.all_snps.biallelic.filtered.vcf.gz \
  --distance square 1-ibs \
  --out isolate_ibs

#generate a dummy vcf file
plink \
  --vcf inclusive.all_snps.biallelic.filtered.vcf.gz \
  --double-id \
  --geno 0.01 \
  --thin-count 5000 \
  --recode vcf-iid bgz \
  --out poppr_dummy
```
```
Rscript find_low_divergence_group.R
```
--------------


### 2. Defining confidently mappable regions at a finner scale

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated read alignments


```
samtools view \
    -@ "$threads" \
    -b \
    -q 30 \
    -F 3844 \
    -o "$outbam" \
    "$inbam"

samtools index \
    -@ "$threads" \
    "$outbam"

mosdepth \
    -n \
    --by 1000 \
    --thresholds 1,5,10 \
    --threads "$threads" \
    "$prefix" \
    "$outbam"
```

```
while read -r 
python3 make_directional_bins.py \
  --vcf ../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz \
  --metadata LDG.list \
  --sample-column Identifier \
  --lineage-column LDG \
  --window-class-dir ../06.LOH_refined/confident_windows_1kb \
  --output-prefix directional_shifts/NCG71 \
  --lineage NCG71 \
  --summary-bin-bp 3000 \
  --min-depth 15 \
  --min-informative-sites 10 \
  --seed-min-abs-median-dmab 0.10 \
  --seed-min-directional-consistency 0.75 \
  --soft-min-abs-median-dmab 0.08 \
  --soft-min-directional-consistency 0.65 \
  --max-track-gap-bp 10000 \
  --max-hard-run-bp 2000 \
  --bcftools-threads 8
```


python3 discover_directional_ab_shifts_v1.2.py \
  --vcf ../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz \
  --metadata ../06.LOH_refined/sample_clonal_lineages.tsv \
  --sample-column Identifier \
  --lineage-column Lineage \
  --window-class-dir ../06.LOH_refined/confident_windows_1kb \
  --output-prefix directional_shifts/NCG71 \
  --lineage NCG71 \
  --summary-bin-bp 3000 \
  --min-depth 15 \
  --min-informative-sites 10 \
  --seed-min-abs-median-dmab 0.10 \
  --seed-min-directional-consistency 0.75 \
  --soft-min-abs-median-dmab 0.08 \
  --soft-min-directional-consistency 0.65 \
  --max-track-gap-bp 10000 \
  --max-hard-run-bp 2000 \
  --bcftools-threads 8

 python annotate_loh_tracks_v6.py \
  --directional-bins directional_shifts/NCG71.directional_shift_bins.tsv.gz \
  --directional-tracks directional_shifts/NCG71.directional_shift_tracks.tsv \
  --output-prefix loh_tracks/NCG71 \



python3 make_directional_bins.py \
  --vcf ../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz \
  --metadata ../06.LOH_refined/sample_clonal_lineages.tsv \
  --sample-column Identifier \
  --lineage-column Lineage \
  --window-class-dir ../06.LOH_refined/confident_windows_1kb \
  --output-prefix directional_shifts/NCG71 \
  --lineage NCG71 \
  --summary-bin-bp 3000 \
  --min-depth 15 \
  --min-informative-sites 10 \
  --seed-min-abs-median-dmab 0.10 \
  --seed-min-directional-consistency 0.75 \
  --soft-min-abs-median-dmab 0.08 \
  --soft-min-directional-consistency 0.65 \
  --max-track-gap-bp 10000 \
  --max-hard-run-bp 2000 \
  --bcftools-threads 8

python fit_loh_hmm_v1_6.py \
  --directional-bins directional_shifts/NCG91.directional_shift_bins.tsv.gz \
  --lineage NCG91 \
  --sample-a 115 \
  --sample-b 10854 \
  --output-prefix test/NCG91_115_vs_10854 \
  --initial-bg-duration-grid 50,200,1000 \
  --prescreen-iterations 5 \
  --prescreen-keep 2 \
  --max-missing-gap-bp 15000

Rscript plot_pair_loh_ab_chromosome_v11_1.R \
  --hmm-bins test/NCG91_115_vs_10854.hmm_bins.tsv.gz \
  --hmm-tracks test/NCG91_115_vs_10854.hmm_tracks.tsv \
  --coverage-summary mosdepth_1kb_confident_summary.tsv \
  --window-class-dir confident_windows_1kb \
  --isolate 115 \
  --comparator 10854 \
  --chromosome Chr12 \
  --output test/NCG91_115_vs_10854.Chr12.pdf

Rscript plot_pair_loh_ab_chromosome_v11_1.R \
  --hmm-bins test/NCG91_115_vs_10854.hmm_bins.tsv.gz \
  --hmm-tracks test/NCG91_115_vs_10854.hmm_tracks.tsv \
  --coverage-summary ../06.LOH_final/mosdepth_1kb_confident_summary.tsv \
  --window-class-dir ../06.LOH_final/confident_windows_1kb \
  --isolate 115 \
  --comparator 10854 \
  --chromosome Chr12 \
  --output test/NCG91_115_vs_10854.Chr12.pdf
  

### for plotting
bcftools view \
    -s 10854 \
    -m2 -M2 \
    -v snps \
    -i 'GT="het" && FORMAT/DP>=10' \
    ../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz \
    -Ou |
bcftools query \
    -f '%CHROM\t%POS0\t%POS\n' \
    > 10854.heterozygous_snps.bed

bedtools intersect \
    -a ./confident_windows_1kb/120.window_classes_1kb.bed \
    -b 10854.heterozygous_snps.bed \
    -c |
awk 'BEGIN {
         OFS="\t";
         print "chrom","start","end","n_het","n_callable","heterozygosity"
     }
     {
         n_callable=$7;
         n_het=$9;

         if (n_callable > 0)
             rate=n_het/n_callable;
         else
             rate="NA";

         print $1,$2,$3,n_het,n_callable,rate
     }' \
    > 10854.heterozygosity_windows.tsv

Rscript plot_chromosome_coverage_heterozygosity.R \
  --coverage confident_windows_1kb/115.window_classes_1kb.bed \
  --pair-sites loh_ab/NCG_91.pair_sites/NCG91__115__vs__10854.sites.tsv.gz \
  --isolate 115 \
  --comparator 10854 \
  --chromosome Chr12 \
  --quantile 0.05 \
  --output 115_vs_10854.Chr12.q5.pdf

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
