#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# USER SETTINGS
###############################################################################

PFILE="nuclear.raw.biallelic.filtered.unpruned"

OUTDIR="ld_decay_balanced"
LONGDIR="${OUTDIR}/long_range"

NREP=100
NSAMP=50

MAF=0.05

# Long-range analysis
MAX_KB=5000
FOCAL_SPACING_BP=100000
BIN_SIZE_BP=50000

THREADS=24

COMMON_SNPS="${OUTDIR}/shared_snps/common_maf${MAF}.snps"

mkdir -p "${LONGDIR}"/{shared_snps,ld,summary,logs}

###############################################################################
# 1. CHECK REQUIRED FILES
###############################################################################

if [[ ! -s "${COMMON_SNPS}" ]]; then
    echo "ERROR: Shared SNP panel not found:"
    echo "${COMMON_SNPS}"
    exit 1
fi

###############################################################################
# 2. GENERATE LONG-RANGE FOCAL SNP SET
#
# Approximately one shared SNP every 100 kb.
###############################################################################

echo "Selecting long-range focal SNPs..."

python3 - \
    "${PFILE}.pvar" \
    "${COMMON_SNPS}" \
    "${LONGDIR}/shared_snps/focal_snps_100kb.txt" \
    "${FOCAL_SPACING_BP}" <<'PY'

import sys

pvar_file = sys.argv[1]
shared_file = sys.argv[2]
out_file = sys.argv[3]
spacing = int(sys.argv[4])

with open(shared_file) as f:
    shared = {
        line.strip()
        for line in f
        if line.strip()
    }

selected = []
last_pos = {}

with open(pvar_file) as f:
    for line in f:
        if line.startswith("#"):
            continue

        fields = line.rstrip().split()

        chrom = fields[0]
        pos = int(fields[1])
        vid = fields[2]

        if vid not in shared:
            continue

        if chrom not in last_pos or pos - last_pos[chrom] >= spacing:
            selected.append(vid)
            last_pos[chrom] = pos

with open(out_file, "w") as out:
    for vid in selected:
        out.write(vid + "\n")

print(f"Selected {len(selected):,} long-range focal SNPs")

PY

NFOCAL=$(wc -l < "${LONGDIR}/shared_snps/focal_snps_100kb.txt")

echo "Long-range focal SNPs: ${NFOCAL}"

###############################################################################
# 3. RUN LONG-RANGE LD
#
# Reuses the existing balanced sample lists from the 0–500 kb analysis.
###############################################################################

for rep in $(seq 1 "${NREP}"); do

    REP=$(printf "%03d" "${rep}")

    for REGION in USA EU; do

        echo
        echo "========================================"
        echo "Long-range replicate ${REP}: ${REGION}"
        echo "========================================"

        KEEP="${OUTDIR}/samples/rep${REP}_${REGION}.txt"

        PREFIX="${LONGDIR}/ld/rep${REP}_${REGION}"

        SUMMARY="${LONGDIR}/summary/rep${REP}_${REGION}.tsv"

        LOG="${LONGDIR}/logs/rep${REP}_${REGION}.log"

        #######################################################################
        # Check sample file
        #######################################################################

        if [[ ! -s "${KEEP}" ]]; then
            echo "ERROR: Missing sample file:"
            echo "${KEEP}"
            exit 1
        fi

        #######################################################################
        # Restartability
        #######################################################################

        if [[ -s "${SUMMARY}" ]]; then
            echo "Summary exists; skipping."
            continue
        fi

        #######################################################################
        # Calculate long-range LD
        #######################################################################

        plink2 \
            --pfile "${PFILE}" \
            --keep "${KEEP}" \
            --extract "${COMMON_SNPS}" \
            --ld-snp-list "${LONGDIR}/shared_snps/focal_snps_100kb.txt" \
            --r2-unphased \
            --ld-window-kb "${MAX_KB}" \
            --ld-window-r2 0 \
            --threads "${THREADS}" \
            --out "${PREFIX}" \
            > "${LOG}" 2>&1

        #######################################################################
        # Check output
        #######################################################################

        if [[ ! -s "${PREFIX}.vcor" ]]; then
            echo "ERROR: Missing LD output:"
            echo "${PREFIX}.vcor"
            exit 1
        fi

        #######################################################################
        # Bin immediately
        #
        # Uses the same bin_ld_decay.py script from the 0–500 kb analysis.
        #######################################################################

        echo "Binning long-range LD..."

        python3 bin_ld_decay.py \
            --input "${PREFIX}.vcor" \
            --output "${SUMMARY}" \
            --bin-size "${BIN_SIZE_BP}" \
            --max-distance "$((MAX_KB * 1000))"

        #######################################################################
        # Validate before deleting
        #######################################################################

        if [[ ! -s "${SUMMARY}" ]]; then
            echo "ERROR: Summary was not created."
            exit 1
        fi

        RAW_SIZE=$(du -h "${PREFIX}.vcor" | cut -f1)

        echo "Removing raw LD file (${RAW_SIZE})..."

        rm -f "${PREFIX}.vcor"

        echo "Done: rep${REP}_${REGION}"

    done

done

echo
echo "========================================"
echo "Long-range LD analysis completed."
echo "========================================"
