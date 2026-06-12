#!/usr/bin/env bash

set -euo pipefail

###############################################################################
# Binary phenotype GWAS with REGENIE
#
# Input phenotype file format:
#   - Tab-delimited
#   - First column: sample ID
#   - Header row: phenotype IDs from column 2 onward
#
# Phenotype coding:
#   Disease phenotypes:
#       "-" = class 1 = resistant/control = REGENIE 0
#       "+" = class 2 = susceptible/case = REGENIE 1
#
#   Mating type, if present:
#       "B1" = class 1 = REGENIE 0
#       "B2" = class 2 = REGENIE 1
#
# Intermediate disease scores such as "(+)", "%", and "(-)" are dropped.
###############################################################################

###############################################################################
# Input files and parameters
###############################################################################

VCF="inclusive.all_snps.vcf.gz"
PHENOTYPES="phenotypes.txt"
OUTDIR="gwas_regenie"

THREADS=64

###############################################################################
# Main QC settings
#
# These define the phenotype-specific PLINK dataset.
# This dataset is used by REGENIE Step 2 for association testing.
###############################################################################

MAC=5
GENO=0.10
MIND=0.10

###############################################################################
# REGENIE Step 1 predictor settings
#
# Step 1 uses a cleaner subset of variants than Step 2.
# Step 2 still tests all variants passing the main QC above.
#
# MAC is adaptive because some phenotypes may have modest sample sizes.
###############################################################################

STEP1_N_TINY=50
STEP1_N_SMALL=90

STEP1_MAC_TINY=5
STEP1_MAC_SMALL=8
STEP1_MAC_LARGE=12

STEP1_GENO=0.03

###############################################################################
# Analysis inclusion thresholds
###############################################################################

MIN_CLASS_SIZE=10
PRIMARY_CLASS_SIZE=15

###############################################################################
# LD pruning settings used for REGENIE Step 1
###############################################################################

LD_WINDOW=100
LD_STEP=20
LD_R2=0.05

###############################################################################
# REGENIE settings
###############################################################################

REGENIE_STEP1_BSIZE=1000
REGENIE_STEP2_BSIZE=200
REGENIE_FIRTH_PTHRESH=0.05

###############################################################################
# Optional resume / stop controls
#
# Set to empty strings to run all phenotypes:
#   START_PHENOTYPE=""
#   END_PHENOTYPE=""
###############################################################################

START_PHENOTYPE=""
END_PHENOTYPE=""

mkdir -p "$OUTDIR"

###############################################################################
# Check input files and programs
###############################################################################

for file in "$VCF" "$PHENOTYPES"; do
    if [[ ! -f "$file" ]]; then
        echo "ERROR: Input file not found: $file" >&2
        exit 1
    fi
done

for program in bcftools plink2 regenie awk sed grep sort; do
    if ! command -v "$program" >/dev/null 2>&1; then
        echo "ERROR: Required program not found: $program" >&2
        exit 1
    fi
done

###############################################################################
# Create cleaned phenotype file without modifying the original
###############################################################################

CLEAN_PHENOTYPES="${OUTDIR}/phenotypes.cleaned.txt"

sed 's/\r$//' "$PHENOTYPES" > "$CLEAN_PHENOTYPES"

###############################################################################
# Index master VCF if needed
###############################################################################

if [[ ! -f "${VCF}.tbi" && ! -f "${VCF}.csi" ]]; then
    echo "Indexing master VCF..."

    bcftools index \
        --threads "$THREADS" \
        -t \
        "$VCF"
fi

###############################################################################
# Record VCF samples
###############################################################################

bcftools query -l "$VCF" > "${OUTDIR}/vcf_samples.txt"

n_vcf_samples=$(wc -l < "${OUTDIR}/vcf_samples.txt")

echo "Master VCF contains ${n_vcf_samples} samples."

###############################################################################
# Convert master VCF to PLINK 2 format once
###############################################################################

if [[ ! -f "${OUTDIR}/master_raw.pgen" ||
      ! -f "${OUTDIR}/master_raw.pvar" ||
      ! -f "${OUTDIR}/master_raw.psam" ]]; then

    echo "Converting master VCF to PLINK 2 format..."

    plink2 \
        --vcf "$VCF" \
        --double-id \
        --allow-extra-chr \
        --snps-only just-acgt \
        --max-alleles 2 \
        --set-missing-var-ids '@:#:$r:$a' \
        --sort-vars \
        --threads "$THREADS" \
        --make-pgen \
        --out "${OUTDIR}/master_raw"
else
    echo "Using existing master PLINK 2 dataset."
fi

###############################################################################
# Read phenotype IDs from the first row
###############################################################################

mapfile -t phenotype_ids < <(
    awk -F'\t' '
        NR == 1 {
            for (i = 2; i <= NF; i++) {
                if ($i != "") {
                    print $i
                }
            }
        }
    ' "$CLEAN_PHENOTYPES"
)

if (( ${#phenotype_ids[@]} == 0 )); then
    echo "ERROR: No phenotype IDs were found in the phenotype header." >&2
    exit 1
fi

echo "Found ${#phenotype_ids[@]} phenotype IDs."

###############################################################################
# Process each phenotype
###############################################################################

resume_reached=0

if [[ -z "$START_PHENOTYPE" ]]; then
    resume_reached=1
fi

for phenotype_id in "${phenotype_ids[@]}"; do

    if (( resume_reached == 0 )); then
        if [[ "$phenotype_id" == "$START_PHENOTYPE" ]]; then
            resume_reached=1
        else
            echo "Skipping phenotype ${phenotype_id}; waiting for phenotype ${START_PHENOTYPE}."
            continue
        fi
    fi

    phenotype_dir="${OUTDIR}/phenotype_${phenotype_id}"
    workdir="${phenotype_dir}/all"
    regenie_dir="${workdir}/regenie"

    mkdir -p "$workdir" "$regenie_dir"

    rm -f \
        "${workdir}/SKIPPED.txt" \
        "${workdir}/analysis_status.txt"

    echo
    echo "Preparing phenotype ${phenotype_id}..."

    ###########################################################################
    # Locate phenotype by header ID and recode values
    ###########################################################################

    awk \
        -F'\t' \
        -v OFS='\t' \
        -v phenotype_id="$phenotype_id" '
        NR == 1 {
            for (i = 2; i <= NF; i++) {
                if ($i == phenotype_id) {
                    phenotype_column = i
                    break
                }
            }

            if (!phenotype_column) {
                print "ERROR: phenotype ID " phenotype_id \
                      " not found in header" > "/dev/stderr"
                exit 1
            }

            next
        }

        {
            sample = $1
            score = $phenotype_column

            gsub(/\r/, "", sample)
            gsub(/\r/, "", score)

            gsub(/^[[:space:]]+/, "", sample)
            gsub(/[[:space:]]+$/, "", sample)

            gsub(/^[[:space:]]+/, "", score)
            gsub(/[[:space:]]+$/, "", score)

            if (sample == "") {
                next
            }

            if (score == "-" || score == "B1") {
                print sample, 1
            }
            else if (score == "+" || score == "B2") {
                print sample, 2
            }
        }
    ' "$CLEAN_PHENOTYPES" \
        > "${phenotype_dir}/clear_phenotypes.raw.tsv"

    ###########################################################################
    # Retain only samples present in the joint VCF
    ###########################################################################

    awk '
        BEGIN {
            FS = OFS = "\t"
        }

        NR == FNR {
            if ($1 != "") {
                present[$1] = 1
            }
            next
        }

        $1 in present {
            print
        }
    ' "${OUTDIR}/vcf_samples.txt" \
      "${phenotype_dir}/clear_phenotypes.raw.tsv" \
        > "${workdir}/phenotype_values.tsv"

    phenotype_values="${workdir}/phenotype_values.tsv"

    ###########################################################################
    # Count input phenotype classes
    ###########################################################################

    n_class1=$(
        awk '
            $2 == 1 {
                n++
            }

            END {
                print n + 0
            }
        ' "$phenotype_values"
    )

    n_class2=$(
        awk '
            $2 == 2 {
                n++
            }

            END {
                print n + 0
            }
        ' "$phenotype_values"
    )

    n_total=$((n_class1 + n_class2))

    if [[ "$phenotype_id" == "28" ]]; then
        class1_label="B1"
        class2_label="B2"
    else
        class1_label="resistant_or_minus"
        class2_label="susceptible_or_plus"
    fi

    {
        printf "phenotype\t%s\n" "$phenotype_id"
        printf "analysis\tall\n"
        printf "class_1_label\t%s\n" "$class1_label"
        printf "class_2_label\t%s\n" "$class2_label"
        printf "input_class_1\t%s\n" "$n_class1"
        printf "input_class_2\t%s\n" "$n_class2"
        printf "input_total\t%s\n" "$n_total"
        printf "main_mac_step2\t%s\n" "$MAC"
        printf "main_geno_step2\t%s\n" "$GENO"
        printf "main_mind\t%s\n" "$MIND"
        printf "ld_window\t%s\n" "$LD_WINDOW"
        printf "ld_step\t%s\n" "$LD_STEP"
        printf "ld_r2\t%s\n" "$LD_R2"
        printf "pca_covariates\tNONE\n"
    } > "${workdir}/sample_counts.tsv"

    echo "Phenotype ${phenotype_id}, all"
    echo "  ${class1_label}: ${n_class1}"
    echo "  ${class2_label}: ${n_class2}"
    echo "  total: ${n_total}"

    ###########################################################################
    # Skip analyses with insufficient input class sizes
    ###########################################################################

    if (( n_class1 < MIN_CLASS_SIZE ||
          n_class2 < MIN_CLASS_SIZE )); then

        echo "  SKIPPED: fewer than ${MIN_CLASS_SIZE} isolates in one class."

        echo "SKIPPED" > "${workdir}/analysis_status.txt"

        {
            printf "status\tSKIPPED\n"
            printf "reason\tinput class size below %s\n" "$MIN_CLASS_SIZE"
            printf "class_1\t%s\n" "$n_class1"
            printf "class_2\t%s\n" "$n_class2"
        } > "${workdir}/SKIPPED.txt"

        if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
            echo
            echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
            break
        fi

        continue
    fi

    ###########################################################################
    # Create REGENIE phenotype file
    #
    # Binary coding:
    #   0 = class 1 / resistant / B1
    #   1 = class 2 / susceptible / B2
    ###########################################################################

    {
        printf "FID IID PHENO\n"

        awk '
            BEGIN {
                FS = OFS = " "
            }

            $2 == 1 {
                print $1, $1, 0
            }

            $2 == 2 {
                print $1, $1, 1
            }
        ' "$phenotype_values"

    } > "${workdir}/phenotype.regenie.tsv"

    ###########################################################################
    # Create PLINK --keep file without a header
    ###########################################################################

    awk '
        BEGIN {
            FS = OFS = "\t"
        }

        {
            print $1, $1
        }
    ' "$phenotype_values" \
        > "${workdir}/keep_samples.txt"

    ###########################################################################
    # Apply sample-set-specific QC
    #
    # This QC dataset is used for Step 2 association testing.
    ###########################################################################

    echo "  Applying sample and marker QC for Step 2 test set..."

    plink2 \
        --pfile "${OUTDIR}/master_raw" \
        --allow-extra-chr \
        --keep "${workdir}/keep_samples.txt" \
        --mind "$MIND" \
        --geno "$GENO" \
        --mac "$MAC" \
        --sort-vars \
        --threads "$THREADS" \
        --make-pgen \
        --out "${workdir}/qc"

    ###########################################################################
    # Count post-QC samples and variants
    ###########################################################################

    n_post_qc_samples=$(
        awk '
            NR > 1 {
                n++
            }

            END {
                print n + 0
            }
        ' "${workdir}/qc.psam"
    )

    n_post_qc_variants=$(
        awk '
            !/^#/ {
                n++
            }

            END {
                print n + 0
            }
        ' "${workdir}/qc.pvar"
    )

    ###########################################################################
    # Count post-QC phenotype classes
    ###########################################################################

    n_post_qc_class1=$(
        awk '
            NR == FNR {
                pheno[$1] = $2
                next
            }

            FNR > 1 && ($2 in pheno) && pheno[$2] == 1 {
                n++
            }

            END {
                print n + 0
            }
        ' "$phenotype_values" \
          "${workdir}/qc.psam"
    )

    n_post_qc_class2=$(
        awk '
            NR == FNR {
                pheno[$1] = $2
                next
            }

            FNR > 1 && ($2 in pheno) && pheno[$2] == 2 {
                n++
            }

            END {
                print n + 0
            }
        ' "$phenotype_values" \
          "${workdir}/qc.psam"
    )

    {
        printf "post_qc_class_1\t%s\n" "$n_post_qc_class1"
        printf "post_qc_class_2\t%s\n" "$n_post_qc_class2"
        printf "post_qc_total\t%s\n" "$n_post_qc_samples"
        printf "post_qc_variants_step2_test_set\t%s\n" "$n_post_qc_variants"
    } >> "${workdir}/sample_counts.tsv"

    echo "  Post-QC ${class1_label}: ${n_post_qc_class1}"
    echo "  Post-QC ${class2_label}: ${n_post_qc_class2}"
    echo "  Post-QC samples: ${n_post_qc_samples}"
    echo "  Post-QC Step 2 variants: ${n_post_qc_variants}"

    ###########################################################################
    # Stop if QC leaves insufficient class sizes
    ###########################################################################

    if (( n_post_qc_class1 < MIN_CLASS_SIZE ||
          n_post_qc_class2 < MIN_CLASS_SIZE )); then

        echo "  SKIPPED: post-QC class size below ${MIN_CLASS_SIZE}."

        echo "SKIPPED" > "${workdir}/analysis_status.txt"

        {
            printf "status\tSKIPPED\n"
            printf "reason\tpost-QC class size below %s\n" "$MIN_CLASS_SIZE"
            printf "post_qc_class_1\t%s\n" "$n_post_qc_class1"
            printf "post_qc_class_2\t%s\n" "$n_post_qc_class2"
        } > "${workdir}/SKIPPED.txt"

        if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
            echo
            echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
            break
        fi

        continue
    fi

    if (( n_post_qc_variants == 0 )); then

        echo "  SKIPPED: no variants passed QC."

        echo "SKIPPED" > "${workdir}/analysis_status.txt"

        {
            printf "status\tSKIPPED\n"
            printf "reason\tno variants passed QC\n"
        } > "${workdir}/SKIPPED.txt"

        if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
            echo
            echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
            break
        fi

        continue
    fi

    ###########################################################################
    # Assign primary/exploratory status
    ###########################################################################

    if (( n_post_qc_class1 < PRIMARY_CLASS_SIZE ||
          n_post_qc_class2 < PRIMARY_CLASS_SIZE )); then
        echo "EXPLORATORY" > "${workdir}/analysis_status.txt"
    else
        echo "PRIMARY" > "${workdir}/analysis_status.txt"
    fi

    ###########################################################################
    # LD pruning for REGENIE Step 1
    ###########################################################################

    echo "  Performing LD pruning for REGENIE Step 1..."

    plink2 \
        --pfile "${workdir}/qc" \
        --allow-extra-chr \
        --indep-pairwise "$LD_WINDOW" "$LD_STEP" "$LD_R2" \
        --threads "$THREADS" \
        --out "${workdir}/ld"

    n_pruned_variants=$(
        awk '
            NF > 0 {
                n++
            }

            END {
                print n + 0
            }
        ' "${workdir}/ld.prune.in"
    )

    printf "ld_pruned_variants_initial\t%s\n" "$n_pruned_variants" \
        >> "${workdir}/sample_counts.tsv"

    echo "  LD-pruned variants available: ${n_pruned_variants}"

    if (( n_pruned_variants == 0 )); then

        echo "  SKIPPED: no LD-pruned variants are available."

        echo "SKIPPED" > "${workdir}/analysis_status.txt"

        {
            printf "status\tSKIPPED\n"
            printf "reason\tno LD-pruned variants available\n"
        } > "${workdir}/SKIPPED.txt"

        if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
            echo
            echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
            break
        fi

        continue
    fi

    ###########################################################################
    # Create stricter REGENIE Step 1 predictor variant list
    # This list is used only for Step 1.
    # Step 2 still tests all variants in qc.pgen.
    ###########################################################################

    if (( n_post_qc_samples < STEP1_N_TINY )); then
        step1_mac="$STEP1_MAC_TINY"
    elif (( n_post_qc_samples < STEP1_N_SMALL )); then
        step1_mac="$STEP1_MAC_SMALL"
    else
        step1_mac="$STEP1_MAC_LARGE"
    fi

    echo "  Creating Step 1 predictor SNP list..."
    echo "    Step 1 MAC: ${step1_mac}"
    echo "    Step 1 GENO: ${STEP1_GENO}"

    plink2 \
        --pfile "${workdir}/qc" \
        --allow-extra-chr \
        --extract "${workdir}/ld.prune.in" \
        --mac "$step1_mac" \
        --geno "$STEP1_GENO" \
        --write-snplist \
        --threads "$THREADS" \
        --out "${workdir}/regenie_step1_variants"

    step1_extract="${workdir}/regenie_step1_variants.snplist"

    n_step1_variants=$(
        awk '
            NF > 0 {
                n++
            }

            END {
                print n + 0
            }
        ' "$step1_extract"
    )

    {
        printf "regenie_step1_mac\t%s\n" "$step1_mac"
        printf "regenie_step1_geno\t%s\n" "$STEP1_GENO"
        printf "regenie_step1_variants\t%s\n" "$n_step1_variants"
    } >> "${workdir}/sample_counts.tsv"

    echo "  Step 1 predictor variants: ${n_step1_variants}"

    if (( n_step1_variants == 0 )); then

        echo "  SKIPPED: no variants available for REGENIE Step 1."

        echo "SKIPPED" > "${workdir}/analysis_status.txt"

        {
            printf "status\tSKIPPED\n"
            printf "reason\tno variants available for REGENIE Step 1\n"
        } > "${workdir}/SKIPPED.txt"

        if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
            echo
            echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
            break
        fi

        continue
    fi

    ###########################################################################
    # REGENIE binary-trait GWAS
    ###########################################################################

    echo "  Running REGENIE binary-trait GWAS..."

    mkdir -p \
        "${regenie_dir}/tmp" \
        "${regenie_dir}/logs"

    ###########################################################################
    # REGENIE Step 1
    ###########################################################################

    echo "    REGENIE Step 1: whole-genome prediction..."

    step1_failed=0

    if ! regenie \
        --step 1 \
        --pgen "${workdir}/qc" \
        --extract "$step1_extract" \
        --phenoFile "${workdir}/phenotype.regenie.tsv" \
        --phenoCol PHENO \
        --bt \
        --bsize "$REGENIE_STEP1_BSIZE" \
        --lowmem \
        --lowmem-prefix "${regenie_dir}/tmp/step1" \
        --threads "$THREADS" \
        --out "${regenie_dir}/step1" \
        2>&1 | tee "${regenie_dir}/logs/step1.log"; then

        step1_failed=1
    fi

    if (( step1_failed == 1 )); then
        echo "  SKIPPED: REGENIE Step 1 failed."

        echo "SKIPPED" > "${workdir}/analysis_status.txt"

        {
            printf "regenie_status\tSKIPPED\n"
            printf "regenie_reason\tstep1 failed\n"

            if grep -q "low variance" "${regenie_dir}/logs/step1.log"; then
                printf "regenie_error_type\tlow_variance_snp\n"
                grep "low variance" "${regenie_dir}/logs/step1.log" \
                    | tail -n 1 \
                    | sed 's/^/regenie_error_message\t/'
            elif grep -q "ERROR" "${regenie_dir}/logs/step1.log"; then
                printf "regenie_error_type\tother_regenie_error\n"
                grep "ERROR" "${regenie_dir}/logs/step1.log" \
                    | tail -n 1 \
                    | sed 's/^/regenie_error_message\t/'
            fi
        } >> "${workdir}/sample_counts.tsv"

        {
            printf "status\tSKIPPED\n"
            printf "reason\tREGENIE Step 1 failed\n"

            if grep -q "low variance" "${regenie_dir}/logs/step1.log"; then
                printf "error_type\tlow_variance_snp\n"
                grep "low variance" "${regenie_dir}/logs/step1.log" \
                    | tail -n 1 \
                    | sed 's/^/error_message\t/'
            elif grep -q "ERROR" "${regenie_dir}/logs/step1.log"; then
                printf "error_type\tother_regenie_error\n"
                grep "ERROR" "${regenie_dir}/logs/step1.log" \
                    | tail -n 1 \
                    | sed 's/^/error_message\t/'
            fi
        } > "${workdir}/SKIPPED.txt"

        if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
            echo
            echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
            break
        fi

        continue
    fi

    pred_file="${regenie_dir}/step1_pred.list"

    if [[ ! -s "$pred_file" ]]; then
        echo "  SKIPPED: REGENIE Step 1 prediction file not found."

        echo "SKIPPED" > "${workdir}/analysis_status.txt"

        {
            printf "regenie_status\tSKIPPED\n"
            printf "regenie_reason\tstep1 prediction file not found\n"
        } >> "${workdir}/sample_counts.tsv"

        {
            printf "status\tSKIPPED\n"
            printf "reason\tREGENIE Step 1 prediction file not found\n"
        } > "${workdir}/SKIPPED.txt"

        if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
            echo
            echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
            break
        fi

        continue
    fi

    ###########################################################################
    # REGENIE Step 2
    ###########################################################################

    echo "    REGENIE Step 2: association testing..."

    step2_failed=0

    if ! regenie \
        --step 2 \
        --pgen "${workdir}/qc" \
        --phenoFile "${workdir}/phenotype.regenie.tsv" \
        --phenoCol PHENO \
        --bt \
        --pred "$pred_file" \
        --firth \
        --approx \
        --pThresh "$REGENIE_FIRTH_PTHRESH" \
        --bsize "$REGENIE_STEP2_BSIZE" \
        --threads "$THREADS" \
        --out "${regenie_dir}/gwas" \
        2>&1 | tee "${regenie_dir}/logs/step2.log"; then

        step2_failed=1
    fi

    if (( step2_failed == 1 )); then
        echo "  SKIPPED: REGENIE Step 2 failed."

        echo "SKIPPED" > "${workdir}/analysis_status.txt"

        {
            printf "regenie_status\tSKIPPED\n"
            printf "regenie_reason\tstep2 failed\n"

            if grep -q "ERROR" "${regenie_dir}/logs/step2.log"; then
                printf "regenie_error_type\tstep2_regenie_error\n"
                grep "ERROR" "${regenie_dir}/logs/step2.log" \
                    | tail -n 1 \
                    | sed 's/^/regenie_error_message\t/'
            fi
        } >> "${workdir}/sample_counts.tsv"

        {
            printf "status\tSKIPPED\n"
            printf "reason\tREGENIE Step 2 failed\n"

            if grep -q "ERROR" "${regenie_dir}/logs/step2.log"; then
                printf "error_type\tstep2_regenie_error\n"
                grep "ERROR" "${regenie_dir}/logs/step2.log" \
                    | tail -n 1 \
                    | sed 's/^/error_message\t/'
            fi
        } > "${workdir}/SKIPPED.txt"

        if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
            echo
            echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
            break
        fi

        continue
    fi

    {
        printf "regenie_status\tCOMPLETED\n"
        printf "regenie_step1_pred\t%s\n" "$pred_file"
        printf "regenie_output_prefix\t%s\n" "${regenie_dir}/gwas"
    } >> "${workdir}/sample_counts.tsv"

    echo "  Completed phenotype ${phenotype_id}, all."

    if [[ -n "$END_PHENOTYPE" && "$phenotype_id" == "$END_PHENOTYPE" ]]; then
        echo
        echo "Reached END_PHENOTYPE=${END_PHENOTYPE}; stopping early."
        break
    fi

done

echo
echo "All requested REGENIE GWAS analyses are complete."
```
