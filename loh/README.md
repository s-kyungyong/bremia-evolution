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
python3 define_windows_v2.py \
  --input_dir mosdepth_1kb \
  --output_dir confident_windows_1kb \
  --summary mosdepth_1kb_confident_summary.tsv \
  --regions_glob "*.mosdepth.regions.bed.gz" \
  --threshold_suffix ".mosdepth.thresholds.bed.gz" \
  --threshold_label 10X \
  --normalization_min_fraction 0.1 \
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
    --lineage-column LDG \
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

```
#!/usr/bin/env bash

set -uo pipefail

ldg_list="LDG.list"
directional_dir="directional_shifts"
output_dir="loh_hmm_pairwise"
script="fit_loh_hmm_v1_6.py"

mkdir -p "${output_dir}"

awk 'NR > 1 && $2 != "Singleton" {print $1, $2}' "${ldg_list}" |
    sort -k2,2 -k1,1 |
    awk '
    {
        sample[$2, ++count[$2]] = $1
        groups[$2] = 1
    }
    END {
        for (group in groups) {
            for (i = 1; i <= count[group]; i++) {
                for (j = i + 1; j <= count[group]; j++) {
                    print group, sample[group, i], sample[group, j]
                }
            }
        }
    }
    ' |
    while read -r ldg sample_a sample_b; do

        directional_bins="${directional_dir}/${ldg}.directional_shift_bins.tsv.gz"
        ldg_output_dir="${output_dir}/${ldg}"
        output_prefix="${ldg_output_dir}/${ldg}_${sample_a}_vs_${sample_b}"
        finished_file="${output_prefix}.finished"
        log_file="${output_prefix}.log"

        mkdir -p "${ldg_output_dir}"

        if [[ ! -f "${directional_bins}" ]]; then
            echo "Missing directional-bin file: ${directional_bins}" >&2
            continue
        fi

        if [[ -f "${finished_file}" ]]; then
            echo "Skipping completed: ${ldg} ${sample_a} vs ${sample_b}"
            continue
        fi

        run_pair() {
            local a="$1"
            local b="$2"

            python "${script}" \
                --directional-bins "${directional_bins}" \
                --lineage "${ldg}" \
                --sample-a "${a}" \
                --sample-b "${b}" \
                --output-prefix "${output_prefix}" \
                --initial-bg-duration-grid 50,200,1000 \
                --prescreen-iterations 3 \
                --prescreen-keep 2 \
                --max-missing-gap-bp 15000
        }

        echo "Trying: ${ldg} ${sample_a} vs ${sample_b}"

        if run_pair "${sample_a}" "${sample_b}" >"${log_file}" 2>&1; then
            touch "${finished_file}"
            echo "Completed: ${ldg} ${sample_a} vs ${sample_b}"

        elif grep -q "Pair exists only in reverse order" "${log_file}"; then
            echo "Retrying in reverse order: ${ldg} ${sample_b} vs ${sample_a}"

            if run_pair "${sample_b}" "${sample_a}" >"${log_file}" 2>&1; then
                touch "${finished_file}"
                echo "Completed in reverse order: ${ldg} ${sample_b} vs ${sample_a}"
            else
                echo "Failed after reversing: ${ldg} ${sample_a} vs ${sample_b}" >&2
                cat "${log_file}" >&2
            fi

        else
            echo "Failed: ${ldg} ${sample_a} vs ${sample_b}" >&2
            cat "${log_file}" >&2
        fi

    done
```



Rscript aggregate_loh_karyogram.R \
  --karyotype karyotype.tsv \
  --tracks-dir loh_hmm_pairwise/ \
  --karyon-class Homokaryon \
  --chrom-sizes ../../0000.Reference/BlacSF5-v10.2.fasta.fai \
  --merge-gap-bp 5000 \
  --karyogram-bin-bp 100000 \
  --exclude-ldg LDG12,LDG26,LDG30 \
  --output-prefix karyogram/homokaryon

Rscript aggregate_loh_karyogram.R \
  --karyotype karyotype.tsv \
  --tracks-dir loh_hmm_pairwise/ \
  --karyon-class Heterokaryon \
  --chrom-sizes ../../0000.Reference/BlacSF5-v10.2.fasta.fai \
  --merge-gap-bp 5000 \
  --karyogram-bin-bp 100000 \
  --exclude-ldg LDG12,LDG26,LDG30 \
  --output-prefix karyogram/hetrokaryon

for isolate 115 vs 12165 and 74 vs 11009

configManta.py --bam ../../../001.Merge_Final/115/115.dedup.sorted.filtered.fixed.dedup.bam --runDir 115 --referenceFasta ../../../0000.Reference/SF5.reference.fa
onfigManta.py --bam ../../../001.Merge_Final/33/33.dedup.sorted.bam --runDir 12165 --referenceFasta ../../../0000.Reference/SF5.reference.fa

configManta.py --bam ../../../001.Merge_Final/74/74.dedup.sorted.fixed.dedup.bam --runDir 74 --referenceFasta ../../../0000.Reference/SF5.reference.fa
configManta.py --bam ../../../001.Merge_Final/72/72.dedup.sorted.bam --runDir 11009 --referenceFasta ../../../0000.Reference/SF5.reference.fa

python runWorkflow.py -m local -j 20

python manta_vcf_to_breakpoints.py --input 115=manta/115/results/variants/diploidSV.vcf.gz --input 74=manta/74/results/variants/diploidSV.vcf.gz  --input 12165=manta/12165/results/variants/diploidSV.vcf.gz --input 11009=manta/11009/results/variants/diploidSV.vcf.gz --output compared_isolates.manta.breakpoints.tsv


Rscript plot_pair_loh_ab_chromosome_v12_1.R \
    --hmm-bins loh_hmm_pairwise/LDG5/LDG5_115_vs_12165.hmm_bins.tsv.gz \
    --hmm-tracks loh_hmm_pairwise/LDG5/LDG5_115_vs_12165.hmm_tracks.tsv \
    --coverage-summary mosdepth_1kb_confident_summary.tsv \
    --window-class-dir confident_windows_1kb \
    --sv-breakpoints compared_isolates.manta.breakpoints.tsv \
    --isolate 115 \
    --comparator 12165 \
    --chromosome Chr12 \
    --sv-min-alt-support 5 \
    --sv-min-split-support 5 \
    --sv-require-pass FALSE \
    --sv-require-precise TRUE \
    --sv-buffer-bp 5000 \
    --mapping-gap-bp 10000 \
    --mapping-buffer-bp 5000 \
    --break-max-gap-bp 0 \
    --coverage-smooth-windows 1 \
    --output LDG5_115_vs_12165.Chr12.pdf

Rscript plot_pair_loh_ab_chromosome_v12_1.R \
    --hmm-bins loh_hmm_pairwise/LDG11/LDG11_11009_vs_74.hmm_bins.tsv.gz \
    --hmm-tracks loh_hmm_pairwise/LDG11/LDG11_11009_vs_74.hmm_tracks.tsv \
    --coverage-summary mosdepth_1kb_confident_summary.tsv \
    --window-class-dir confident_windows_1kb \
    --sv-breakpoints compared_isolates.manta.breakpoints.tsv \
    --isolate 11009 \
    --comparator 74 \
    --chromosome Chr16 \
    --sv-min-alt-support 5 \
    --sv-min-split-support 5 \
    --sv-require-pass FALSE \
    --sv-require-precise TRUE \
    --sv-buffer-bp 5000 \
    --mapping-gap-bp 10000 \
    --mapping-buffer-bp 5000 \
    --break-max-gap-bp 0 \
    --coverage-smooth-windows 1 \
    --output LDG11_11009_vs_74.Chr16.pdf


 Rscript plot_pair_loh_ab_chromosome_v12_1.R \
    --hmm-bins loh_hmm_pairwise/LDG19/LDG19_12174_vs_12184.hmm_bins.tsv.gz \
    --hmm-tracks loh_hmm_pairwise/LDG19/LDG19_12174_vs_12184.hmm_tracks.tsv \
    --coverage-summary mosdepth_1kb_confident_summary.tsv \
    --window-class-dir confident_windows_1kb \
    --sv-breakpoints compared_isolates.manta.breakpoints.tsv \
    --isolate 12174 \
    --comparator 12184 \
    --chromosome Chr12 \
    --output LDG19_12174_vs_12184.Chr12.pdf








#----------------------------------
python3 plink_region_ibs.py \
  --vcf ../../01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz \
  --region Chr12 \
  --group-a LDG5.samples.txt --group-b LDG19.samples.txt \
  --focal-a 115 --focal-b 12174 \
  --min-sites 10 \
  --output-prefix out/115_vs_12174.windowed

parameter       value
focal_a_vs_focal_b      0.187506
focal_a_vs_group_a_mean 0.065904275
focal_a_vs_group_b_mean 0.17951050000000002
focal_b_vs_group_a_mean 0.1834674
focal_b_vs_group_b_mean 0.0578431

python3 plink_region_ibs.py \
  --vcf ../../01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz \
  --region Chr12 \
  --group-a LDG5.samples.txt --group-b LDG19.samples.txt \
  --focal-a 115 --focal-b 12174 \
  --window-bp 100000 --min-sites 10 \
  --output-prefix out/115_vs_12174.windowed

Rscript plot_windowed_ibs.R \
  --windowed out/115_vs_12174.windowed.windowed.tsv \
  --focal-a 115 --focal-b 12174 --group-a-label LDG5 --group-b-label LDG19 \
  --tracks-dir-a ../loh_hmm_pairwise/LDG5 --tracks-dir-b ../loh_hmm_pairwise/LDG19 \
  --group-a LDG5.samples.txt --group-b LDG19.samples.txt --chrom Chr12 \
  --min-comparator-support-a 2 --min-comparator-support-b 1 \
  --output 115_vs_12174.windowed_ibs.pdf

python3 count_shared_homozygous_sites.py \
  --vcf ../../01.NUCLEAR/inclusive/nuclear.raw.biallelic.filtered.vcf.gz \
  --tracks-dir-a ../loh_hmm_pairwise/LDG5 --tracks-dir-b ../loh_hmm_pairwise/LDG19 \
  --group-a LDG5.samples.txt --group-b LDG19.samples.txt \
  --focal-a 115 --focal-b 12174 --chrom Chr12 \
  --min-comparator-support-a 2 --min-comparator-support-b 1 \
  --output-prefix out/115_vs_12174.allele_match
