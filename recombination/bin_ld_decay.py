#!/usr/bin/env python3

import argparse
import csv
import math

parser = argparse.ArgumentParser()
parser.add_argument("--input", required=True)
parser.add_argument("--output", required=True)
parser.add_argument("--bin-size", type=int, default=1000)
parser.add_argument("--max-distance", type=int, default=500000)
args = parser.parse_args()

nbins = math.ceil(args.max_distance / args.bin_size)

count = [0] * nbins
sum_r2 = [0.0] * nbins
sum_sq = [0.0] * nbins

with open(args.input) as f:
    header = f.readline().strip().split()

    def find_col(candidates):
        for x in candidates:
            if x in header:
                return header.index(x)
        raise ValueError(
            f"Could not find any of {candidates} in header:\n"
            + " ".join(header)
        )

    pos_a_i = find_col(["POS_A", "BP_A"])
    pos_b_i = find_col(["POS_B", "BP_B"])
    r2_i = find_col(["UNPHASED_R2", "R2"])

    for line in f:
        if not line.strip():
            continue

        fields = line.split()

        try:
            pos_a = int(fields[pos_a_i])
            pos_b = int(fields[pos_b_i])
            r2 = float(fields[r2_i])
        except (ValueError, IndexError):
            continue

        if not math.isfinite(r2):
            continue

        distance = abs(pos_b - pos_a)

        if distance >= args.max_distance:
            continue

        b = distance // args.bin_size

        count[b] += 1
        sum_r2[b] += r2
        sum_sq[b] += r2 * r2


with open(args.output, "w", newline="") as out:
    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "bin_start_bp",
        "bin_end_bp",
        "bin_mid_bp",
        "n_pairs",
        "mean_r2",
        "sd_r2"
    ])

    for b in range(nbins):

        start = b * args.bin_size
        end = start + args.bin_size
        midpoint = start + args.bin_size / 2

        n = count[b]

        if n == 0:
            mean = "NA"
            sd = "NA"

        else:
            mean_value = sum_r2[b] / n
            mean = mean_value

            if n > 1:
                variance = (
                    sum_sq[b]
                    - n * mean_value * mean_value
                ) / (n - 1)

                sd = math.sqrt(max(variance, 0.0))
            else:
                sd = "NA"

        writer.writerow([
            start,
            end,
            midpoint,
            n,
            mean,
            sd
        ])
