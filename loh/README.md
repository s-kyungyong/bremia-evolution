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
python3 define_windows.py \
  --input_dir mosdepth_1kb \
  --output_dir confident_windows_1kb \
  --summary mosdepth_1kb_confident_summary.tsv \
  --regions_glob "*.mosdepth.regions.bed.gz" \
  --threshold_suffix ".mosdepth.thresholds.bed.gz" \
  --threshold_label 10X \
  --strict_lower_fraction 0.8 \
  --strict_upper_fraction 1.2 \
  --soft_lower_fraction 0.7 \
  --soft_upper_fraction 1.3 \
  --min_fraction_10x 0.5 \
  --atomic_window_bp 1000
```
--------------

### 3. Identify LOH


```
cat LDG.list | awk '{print $2}' | sort -u | while read LDG; do
  python3 make_directional_bins.py \
    --vcf ../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz \
    --metadata LDG.list \
    --sample-column Identifier \
    --lineage-column ${LDG} \
    --window-class-dir confident_windows_1kb \
    --output-prefix directional_shifts/${LDG}\
    --lineage ${LDG} \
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
done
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
  

