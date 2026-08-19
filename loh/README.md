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
python plink_region_ibs_v4.py \
  --vcf ../../01.NUCLEAR/inclusive/inclusive.all_snps.vcf.gz \
  --region Chr12 \
  --loh ../karyogram/homokaryon.canonical_events.tsv \
  --carrier 115,12174 \
  --pair 115:12165 \
  --pair 115:12174 \
  --window-class-dir ../confident_windows_1kb \
  --coverage-classes strict,soft \
  --min-genotype-depth 15 \
  --min-hom-allele-fraction 0.90 \
  --min-het-allele-depth 2 \
  --write-site-level \
  --output-prefix results/loh_pairwise


Rscript plot_windowed_ibs.R \
  --windowed out/115_vs_12174.windowed.v2_1.windowed.tsv \
  --focal-a 115 --focal-b 12174 --group-a-label LDG5 --group-b-label LDG19 \
  --tracks-dir-a ../loh_hmm_pairwise/LDG5 --tracks-dir-b ../loh_hmm_pairwise/LDG19 \
  --group-a LDG5.samples.txt --group-b LDG19.samples.txt --chrom Chr12 \
  --min-comparator-support-a 2 --min-comparator-support-b 1 \
  --output 115_vs_12174.windowed_ibs.pdf


Rscript plot_windowed_ibs_v2.R \
  --sites-a results/loh_pairwise.115_vs_12165.sites.tsv.gz \
  --sites-b results/loh_pairwise.115_vs_12174.sites.tsv.gz \
  --label-a "115 vs. 12165 (within LDG5)" \
  --label-b "115 vs. 12174 (LDG5 vs LDG19)" \
  --shade-bed results/loh_pairwise.overlap_115_12174.bed \
  --shade-label "Shared LOH track" \
  --window-bp 10000 \
  --min-sites-per-window 50 \
  --xlim-mb 0,6.1 \
  --out results/chr12_windowed_ibs.pdf


#sexual recombinations

plink2 --bfile ../01.NUCLEAR/inclusive/inclusive.filtered.ldpruned \
  --export A \
  --out inclusive.filtered.ldpruned.additive

sed 's/\t/ /g' inclusive.filtered.ldpruned.additive.raw > inclusive.filtered.ldpruned.additive.fixed.raw


  Full genotype dataset
Individuals: 161
SNPs: 1088570

Karyotic states in metadata:

      ambiguous heterokaryon homokaryon
  EU          1           26         28
  USA         5           41         39

========================================
Available samples
========================================
All isolates:
   EU : 55
   USA: 85

Homokaryons only:
   EU : 28
   USA: 39

========================================
Running: All isolates
EU available: 55
USA available: 85
Balanced n: 50 per region
SNPs per replicate: 5000
Replicates: 1000
========================================

========================================
Running: Homokaryons only
EU available: 28
USA available: 39
Balanced n: 23 per region
SNPs per replicate: 5000
Replicates: 1000
========================================


========================================
FINAL SUMMARY
========================================
       comparison n_ind_per_region n_replicates  EU_median     EU_q025
     All isolates               50         1000 0.01020111 0.008815615
 Homokaryons only               23         1000 0.01078982 0.007414585
    EU_q975 USA_median   USA_q025   USA_q975 delta_median  delta_q025
 0.01171334 0.01690596 0.01370035 0.02088719  0.006753929 0.003077027
 0.01439346 0.02252585 0.01492845 0.03345966  0.011741387 0.003390124
 delta_q975 proportion_USA_gt_EU
 0.01093106                1.000
 0.02359202                0.998

Karyotic-state counts:

      ambiguous heterokaryon homokaryon
  EU          1           26         28
  USA         5           41         39

========================================
SUBSET SIZES
========================================
USA all: 85
EU all: 55
USA homokaryons: 39
EU homokaryons: 28


############################################################
# USA - all isolates
############################################################

========================================
Running: USA - all isolates
========================================
Individuals: 85
Available SNPs: 1088570
Sampling 5000 SNPs...
Subset complete.
Individuals: 85
SNPs: 5000
Calculating observed rbarD...
Observed rbarD = 0.01624543
Converting subset to matrix...
Matrix dimensions: 85 x 5000
Starting 9999 permutations on 8 cores...

============================
USA - all isolates
Observed rbarD: 0.01624543
Null mean: 3.748902e-07
Null 95%: -5.620177e-05 - 6.700454e-05
Permutation P: 1e-04
============================
Elapsed time: 1006.619 seconds


############################################################
# EU - all isolates
############################################################

========================================
Running: EU - all isolates
========================================
Individuals: 55
Available SNPs: 1088570
Sampling 5000 SNPs...
Subset complete.
Individuals: 55
SNPs: 5000
Calculating observed rbarD...
Observed rbarD = 0.009508298
Converting subset to matrix...
Matrix dimensions: 55 x 5000
Starting 9999 permutations on 8 cores...

============================
EU - all isolates
Observed rbarD: 0.009508298
Null mean: 2.019029e-07
Null 95%: -5.370664e-05 - 6.447886e-05
Permutation P: 1e-04
============================
Elapsed time: 610.834 seconds


############################################################
# USA - homokaryons only
############################################################

========================================
Running: USA - homokaryons only
========================================
Individuals: 39
Available SNPs: 1088570
Sampling 5000 SNPs...
Subset complete.
Individuals: 39
SNPs: 5000
Calculating observed rbarD...
Observed rbarD = 0.02110957
Converting subset to matrix...
Matrix dimensions: 39 x 5000
Starting 9999 permutations on 8 cores...

============================
USA - homokaryons only
Observed rbarD: 0.02110957
Null mean: -4.346059e-07
Null 95%: -9.45619e-05 - 0.0001156876
Permutation P: 1e-04
============================
Elapsed time: 330.973 seconds
############################################################
# EU - homokaryons only
############################################################

========================================
Running: EU - homokaryons only
========================================
Individuals: 28
Available SNPs: 1088570
Sampling 5000 SNPs...
Subset complete.
Individuals: 28
SNPs: 5000
Calculating observed rbarD...
Observed rbarD = 0.009756264
Converting subset to matrix...
Matrix dimensions: 28 x 5000
Starting 9999 permutations on 8 cores...

============================
EU - homokaryons only
Observed rbarD: 0.009756264
Null mean: 4.791597e-07
Null 95%: -9.09736e-05 - 0.0001185089
Permutation P: 1e-04
============================
Elapsed time: 279.639 seconds


========================================
FINAL SUMMARY
========================================
       analysis                  label n_ind n_snps observed_rbarD
        USA_all     USA - all isolates    85   5000    0.016245426
         EU_all      EU - all isolates    55   5000    0.009508298
 USA_homokaryon USA - homokaryons only    39   5000    0.021109573
  EU_homokaryon  EU - homokaryons only    28   5000    0.009756264
     null_mean      null_sd     null_q025    null_q975 p_value n_perm
  3.748902e-07 3.116189e-05 -5.620177e-05 6.700454e-05   1e-04   9999
  2.019029e-07 2.996724e-05 -5.370664e-05 6.447886e-05   1e-04   9999
 -4.346059e-07 5.409792e-05 -9.456190e-05 1.156876e-04   1e-04   9999
  4.791597e-07 5.344143e-05 -9.097360e-05 1.185089e-04   1e-04   9999
 elapsed_seconds
        1006.619
         610.834
         330.973
         279.639
