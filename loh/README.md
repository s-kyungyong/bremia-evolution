#!/bin/bash
#SBATCH --account=fzmichelgrp
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1
#SBATCH --array=1-180
#SBATCH --job-name=qc
#SBATCH --partition=high
#SBATCH --output=logs/qc_%A_%a.out
#SBATCH --error=logs/qc_%A_%a.err

set -euo pipefail

mkdir -p mapq30_primary mosdepth_1kb logs

threads="${SLURM_CPUS_PER_TASK}"

# Read only the line assigned to this array task.
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" accessions.list)

if [[ -z "$line" ]]; then
    echo "No entry at line ${SLURM_ARRAY_TASK_ID} in accessions.list"
    exit 1
fi

read -r id sample <<< "$line"

# Use the second column to locate the BAM.
# Adjust this pattern if the BAM filenames have a different structure.
bam_matches=(../../001.Merge_Final/"${sample}"*.bam)

if [[ ${#bam_matches[@]} -eq 0 || ! -e "${bam_matches[0]}" ]]; then
    echo "ERROR: No BAM found for ID=${id}, sample=${sample}"
    exit 1
fi

if [[ ${#bam_matches[@]} -gt 1 ]]; then
    echo "ERROR: Multiple BAMs found for ID=${id}, sample=${sample}:"
    printf '  %s\n' "${bam_matches[@]}"
    exit 1
fi

inbam="${bam_matches[0]}"

# Use the first column as the output sample ID.
outbam="mapq30_primary/${id}.primary.mapq30.bam"
prefix="mosdepth_1kb/${id}.mosdepth"

echo "Task:       ${SLURM_ARRAY_TASK_ID}"
echo "ID:         ${id}"
echo "Sample:     ${sample}"
echo "Input BAM:  ${inbam}"
echo "Output BAM: ${outbam}"

# Retain MAPQ >=30 primary, QC-passing, nonduplicate alignments.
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

# Calculate:
#   1. Mean depth in nonoverlapping 1-kb windows
#   2. Bases per window covered at >=1X, >=5X, and >=10X
mosdepth \
    -n \
    --by 1000 \
    --thresholds 1,5,10 \
    --threads "$threads" \
    "$prefix" \
    "$outbam"

echo "Finished ${id}"

python3 define_confident_scannable_regions_v2.py \
    -i mosdepth_1kb \
    -o confident_windows_1kb \
    -s mosdepth_1kb_confident_summary.tsv \
    --strict_lower_fraction 0.8 \
    --strict_upper_fraction 1.2 \
    --soft_lower_fraction 0.7 \
    --soft_upper_fraction 1.3 \
    --min_fraction_10x 0.5 \
    --atomic_window_bp 1000 \
    --scan_step_bp 1000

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
