#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# USER SETTINGS
###############################################################################

PFILE="nuclear.raw.biallelic.filtered.unpruned"

USA_KEEP="USA_all.txt"
EU_KEEP="EU_all.txt"

OUTDIR="ld_decay_balanced"

NREP=100
NSAMP=50

MAF=0.05
MAX_KB=500

FOCAL_SPACING_BP=20000

BIN_SIZE_BP=1000

THREADS=24

mkdir -p "${OUTDIR}"/{shared_snps,samples,ld,summary,logs}

###############################################################################
# 1. BUILD FIXED SHARED SNP PANEL
###############################################################################

echo "Identifying USA MAF-qualified SNPs..."

plink2 \
    --pfile "${PFILE}" \
    --keep "${USA_KEEP}" \
    --maf "${MAF}" \
    --write-snplist \
    --out "${OUTDIR}/shared_snps/USA"

echo "Identifying EU MAF-qualified SNPs..."

plink2 \
    --pfile "${PFILE}" \
    --keep "${EU_KEEP}" \
    --maf "${MAF}" \
    --write-snplist \
    --out "${OUTDIR}/shared_snps/EU"

sort -u \
    "${OUTDIR}/shared_snps/USA.snplist" \
    > "${OUTDIR}/shared_snps/USA.sorted"

sort -u \
    "${OUTDIR}/shared_snps/EU.snplist" \
    > "${OUTDIR}/shared_snps/EU.sorted"

comm -12 \
    "${OUTDIR}/shared_snps/USA.sorted" \
    "${OUTDIR}/shared_snps/EU.sorted" \
    > "${OUTDIR}/shared_snps/common_maf${MAF}.snps"

NSNP=$(wc -l < \
    "${OUTDIR}/shared_snps/common_maf${MAF}.snps")

echo "Shared SNPs: ${NSNP}"

###############################################################################
# 2. SELECT SPATIALLY DISTRIBUTED FOCAL SNPS
###############################################################################

python3 - \
    "${PFILE}.pvar" \
    "${OUTDIR}/shared_snps/common_maf${MAF}.snps" \
    "${OUTDIR}/shared_snps/focal_snps.txt" \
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

        if (
            chrom not in last_pos
            or pos - last_pos[chrom] >= spacing
        ):
            selected.append(vid)
            last_pos[chrom] = pos


with open(out_file, "w") as out:

    for vid in selected:
        out.write(vid + "\n")


print(f"Selected {len(selected):,} focal SNPs")

PY

NFOCAL=$(wc -l < \
    "${OUTDIR}/shared_snps/focal_snps.txt")

echo "Focal SNPs: ${NFOCAL}"

###############################################################################
# 3. GENERATE REPRODUCIBLE BALANCED SAMPLE SETS
###############################################################################

python3 - \
    "${USA_KEEP}" \
    "${EU_KEEP}" \
    "${OUTDIR}/samples" \
    "${NREP}" \
    "${NSAMP}" <<'PY'

import sys
import random
from pathlib import Path

usa_file = sys.argv[1]
eu_file = sys.argv[2]
outdir = Path(sys.argv[3])

nrep = int(sys.argv[4])
nsamp = int(sys.argv[5])

seed = 20260819
rng = random.Random(seed)


def read_samples(path):

    with open(path) as f:
        return [
            line.rstrip("\n")
            for line in f
            if line.strip()
        ]


usa = read_samples(usa_file)
eu = read_samples(eu_file)

if len(usa) < nsamp:
    raise ValueError(
        f"USA has only {len(usa)} samples"
    )

if len(eu) < nsamp:
    raise ValueError(
        f"EU has only {len(eu)} samples"
    )


for rep in range(1, nrep + 1):

    repstr = f"{rep:03d}"

    usa_sub = rng.sample(
        usa,
        nsamp
    )

    eu_sub = rng.sample(
        eu,
        nsamp
    )

    with open(
        outdir / f"rep{repstr}_USA.txt",
        "w"
    ) as f:

        f.write(
            "\n".join(usa_sub) + "\n"
        )

    with open(
        outdir / f"rep{repstr}_EU.txt",
        "w"
    ) as f:

        f.write(
            "\n".join(eu_sub) + "\n"
        )

PY

###############################################################################
# 4. RUN LD, BIN IMMEDIATELY, DELETE RAW OUTPUT
###############################################################################

for rep in $(seq 1 "${NREP}"); do

    REP=$(printf "%03d" "${rep}")

    for REGION in USA EU; do

        echo
        echo "========================================"
        echo "Replicate ${REP}: ${REGION}"
        echo "========================================"

        KEEP="${OUTDIR}/samples/rep${REP}_${REGION}.txt"

        PREFIX="${OUTDIR}/ld/rep${REP}_${REGION}"

        SUMMARY="${OUTDIR}/summary/rep${REP}_${REGION}.tsv"

        LOG="${OUTDIR}/logs/rep${REP}_${REGION}.log"

        #######################################################################
        # Skip completed replicate
        #######################################################################

        if [[ -s "${SUMMARY}" ]]; then

            echo "Summary already exists:"
            echo "${SUMMARY}"
            echo "Skipping."

            continue

        fi

        #######################################################################
        # Run PLINK LD
        #######################################################################

        plink2 \
            --pfile "${PFILE}" \
            --keep "${KEEP}" \
            --extract "${OUTDIR}/shared_snps/common_maf${MAF}.snps" \
            --ld-snp-list "${OUTDIR}/shared_snps/focal_snps.txt" \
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
        # Bin LD decay
        #######################################################################

        echo "Binning LD output..."

        python3 bin_ld_decay.py \
            --input "${PREFIX}.vcor" \
            --output "${SUMMARY}" \
            --bin-size "${BIN_SIZE_BP}" \
            --max-distance "$((MAX_KB * 1000))"

        #######################################################################
        # Validate summary before deleting raw LD
        #######################################################################

        if [[ ! -s "${SUMMARY}" ]]; then

            echo "ERROR: Summary was not created."
            exit 1

        fi

        echo "Summary written:"
        echo "${SUMMARY}"

        #######################################################################
        # Delete raw pairwise LD table
        #######################################################################

        RAW_SIZE=$(du -h "${PREFIX}.vcor" | cut -f1)

        echo "Removing raw LD file (${RAW_SIZE})..."

        rm -f "${PREFIX}.vcor"

        echo "Done: rep${REP}_${REGION}"

    done

done

echo
echo "========================================"
echo "All LD-decay calculations completed."
echo "========================================"
