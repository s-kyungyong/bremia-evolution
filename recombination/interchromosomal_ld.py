#!/usr/bin/env python3

import argparse
import random
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()

parser.add_argument("--raw", required=True,
                    help="PLINK .raw genotype file")
parser.add_argument("--pvar", required=True,
                    help="PLINK .pvar file")
parser.add_argument("--output", required=True)

parser.add_argument("--npairs", type=int, default=2_000_000)
parser.add_argument("--seed", type=int, default=1)

args = parser.parse_args()

rng = random.Random(args.seed)

###############################################################################
# Read variant metadata
###############################################################################

variants = {}

with open(args.pvar) as f:

    for line in f:

        if line.startswith("#"):
            continue

        fields = line.rstrip().split()

        chrom = fields[0]
        vid = fields[2]

        variants[vid] = chrom

###############################################################################
# Read PLINK additive genotype matrix
#
# .raw columns:
# FID IID PAT MAT SEX PHENOTYPE SNP1 SNP2 ...
###############################################################################

df = pd.read_csv(args.raw, sep=r"\s+")

meta_cols = {
    "FID",
    "IID",
    "PAT",
    "MAT",
    "SEX",
    "PHENOTYPE"
}

geno_cols = [
    c for c in df.columns
    if c not in meta_cols
]

###############################################################################
# PLINK --recode A usually appends allele suffixes to SNP names.
#
# Convert:
# chr1:123:A:G_G
#
# back to:
# chr1:123:A:G
###############################################################################

def recover_variant_id(col):

    if col in variants:
        return col

    parts = col.rsplit("_", 1)

    if len(parts) == 2 and parts[0] in variants:
        return parts[0]

    return None


usable = []

for col in geno_cols:

    vid = recover_variant_id(col)

    if vid is None:
        continue

    usable.append(
        (col, vid, variants[vid])
    )

print(f"Usable SNPs: {len(usable):,}")

###############################################################################
# Genotype arrays
###############################################################################

col_names = [x[0] for x in usable]
chroms = [x[2] for x in usable]

G = df[col_names].to_numpy(dtype=float)

n_variants = G.shape[1]

###############################################################################
# Sample interchromosomal pairs
###############################################################################

n_valid = 0
sum_r2 = 0.0
sum_sq = 0.0

values = []

while n_valid < args.npairs:

    i = rng.randrange(n_variants)
    j = rng.randrange(n_variants)

    if i == j:
        continue

    if chroms[i] == chroms[j]:
        continue

    x = G[:, i]
    y = G[:, j]

    mask = np.isfinite(x) & np.isfinite(y)

    if mask.sum() < 10:
        continue

    xx = x[mask]
    yy = y[mask]

    sx = xx.std()
    sy = yy.std()

    if sx == 0 or sy == 0:
        continue

    r = np.corrcoef(xx, yy)[0, 1]

    if not np.isfinite(r):
        continue

    r2 = r * r

    values.append(r2)

    sum_r2 += r2
    sum_sq += r2 * r2

    n_valid += 1

###############################################################################
# Summary
###############################################################################

values = np.asarray(values)

mean_r2 = values.mean()
median_r2 = np.median(values)
sd_r2 = values.std(ddof=1)

q025 = np.quantile(values, 0.025)
q975 = np.quantile(values, 0.975)

with open(args.output, "w") as out:

    out.write(
        "n_pairs\tmean_r2\tmedian_r2\tsd_r2\tq025_r2\tq975_r2\n"
    )

    out.write(
        f"{n_valid}\t"
        f"{mean_r2}\t"
        f"{median_r2}\t"
        f"{sd_r2}\t"
        f"{q025}\t"
        f"{q975}\n"
    )

print(
    f"N={n_valid:,} "
    f"mean_r2={mean_r2:.6f} "
    f"median_r2={median_r2:.6f}"
)
