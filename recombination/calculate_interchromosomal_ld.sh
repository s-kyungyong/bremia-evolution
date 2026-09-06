#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# SETTINGS
###############################################################################

PFILE="nuclear.raw.biallelic.filtered.unpruned"

OUTDIR="ld_decay_balanced"
INTERDIR="${OUTDIR}/interchromosomal"

COMMON_SNPS="${OUTDIR}/shared_snps/common_maf0.05.snps"

NREP=100

# Fixed SNP panel for interchromosomal LD
N_SNPS=5000

# Random chromosome-different pairs per replicate
N_PAIRS=2000000

mkdir -p "${INTERDIR}"/{snps,raw,summary,logs}

###############################################################################
# 1. SELECT FIXED SPATIALLY DISTRIBUTED SNP PANEL
#
# Choose approximately N_SNPS shared SNPs spread across the genome.
###############################################################################

python3 - \
    "${PFILE}.pvar" \
    "${COMMON_SNPS}" \
    "${INTERDIR}/snps/interchromosomal_snps.txt" \
    "${N_SNPS}" <<'PY'

import sys
from collections import defaultdict

pvar_file = sys.argv[1]
shared_file = sys.argv[2]
out_file = sys.argv[3]
target = int(sys.argv[4])

with open(shared_file) as f:
    shared = {
        line.strip()
        for line in f
        if line.strip()
    }

by_chr = defaultdict(list)

with open(pvar_file) as f:

    for line in f:

        if line.startswith("#"):
            continue

        fields = line.rstrip().split()

        chrom = fields[0]
        pos = int(fields[1])
        vid = fields[2]

        if vid in shared:
            by_chr[chrom].append((pos, vid))


total = sum(len(x) for x in by_chr.values())

selected = []

for chrom, vals in by_chr.items():

    vals.sort()

    # proportional allocation by chromosome
    n_chr = max(
        1,
        round(target * len(vals) / total)
    )

    if n_chr >= len(vals):
        selected.extend(v for _, v in vals)
        continue

    step = len(vals) / n_chr

    for i in range(n_chr):
        idx = int(i * step)
        selected.append(vals[idx][1])


# Trim if rounding gave slightly too many
selected = selected[:target]

with open(out_file, "w") as out:
    for vid in selected:
        out.write(vid + "\n")

print(f"Selected {len(selected):,} SNPs")

PY

###############################################################################
# 2. RUN BALANCED REPLICATES
###############################################################################

for rep in $(seq 1 "${NREP}"); do

    REP=$(printf "%03d" "${rep}")

    for REGION in USA EU; do

        echo
        echo "======================================"
        echo "Interchromosomal ${REP}: ${REGION}"
        echo "======================================"

        KEEP="${OUTDIR}/samples/rep${REP}_${REGION}.txt"

        PREFIX="${INTERDIR}/raw/rep${REP}_${REGION}"

        SUMMARY="${INTERDIR}/summary/rep${REP}_${REGION}.tsv"

        LOG="${INTERDIR}/logs/rep${REP}_${REGION}.log"

        #######################################################################
        # Restartability
        #######################################################################

        if [[ -s "${SUMMARY}" ]]; then
            echo "Summary exists; skipping."
            continue
        fi

        #######################################################################
        # Export additive genotype matrix
        #######################################################################

        plink2 \
            --pfile "${PFILE}" \
            --keep "${KEEP}" \
            --extract "${INTERDIR}/snps/interchromosomal_snps.txt" \
            --export A \
            --out "${PREFIX}" \
            > "${LOG}" 2>&1

        #######################################################################
        # Calculate interchromosomal background LD
        #######################################################################

        python3 interchromosomal_ld.py \
            --raw "${PREFIX}.raw" \
            --pvar "${PFILE}.pvar" \
            --npairs "${N_PAIRS}" \
            --seed "$((20260819 + rep))" \
            --output "${SUMMARY}"

        #######################################################################
        # Remove temporary genotype matrix
        #######################################################################

        rm -f "${PREFIX}.raw"

        echo "Done: ${REP}_${REGION}"

    done

done

echo
echo "Interchromosomal LD analysis complete."
