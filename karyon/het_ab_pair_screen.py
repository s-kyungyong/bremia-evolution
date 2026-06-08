#!/usr/bin/env python3
"""
hk_ab_pair_screen.py

Screen all homokaryon pairs for allele-balance consistency with a target
heterokaryon using a random subset of target-heterozygous sites.

Input is a wide bcftools-query table with CHROM, POS, then one field per sample.
Each sample field should contain GT and AD, for example:

    0/1:12,14
    0/1:12,14:26
    0/1:12,14:26:...

The script assumes biallelic SNPs and computes allele balance as:

    AB = ALT_DEPTH / (REF_DEPTH + ALT_DEPTH)

For each heterokaryon target and each homokaryon pair A+B:

    merged_AB_50 = 0.5 * AB_A + 0.5 * AB_B
    diff_50 = AB_target - merged_AB_50

It also estimates the best mixture weight w for candidate_A by least squares:

    AB_target ~= w * AB_A + (1 - w) * AB_B

where w is clipped to [0, 1].

The analysis is done on a random reservoir sample of target-heterozygous sites.
Use multiple replicates/seeds to assess stability.
"""

import argparse
import gzip
import math
import os
import random
import sys
from collections import Counter
from itertools import combinations

import numpy as np


MISSING_GT = {".", "./.", ".|.", "NA", "NaN", "nan", ""}

GT_MISSING = -1
GT_HOM_REF = 0
GT_HET = 1
GT_HOM_ALT = 2
GT_OTHER = 3


def open_maybe_gzip(path, mode="rt"):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def parse_gt_ad(cell):
    """
    Parse GT:AD-like sample field.

    Returns
    -------
    gt_code : int
        -1 missing, 0 hom-ref, 1 het, 2 hom-alt, 3 other/non-biallelic.
    ab : float
        ALT / (REF + ALT). NaN if unavailable.
    depth : int
        REF + ALT depth. 0 if unavailable.
    """
    if cell is None:
        return GT_MISSING, np.nan, 0

    cell = str(cell).strip()
    if cell in MISSING_GT:
        return GT_MISSING, np.nan, 0

    parts = cell.split(":")
    gt = parts[0]

    if gt in MISSING_GT:
        return GT_MISSING, np.nan, 0

    # genotype code
    sep = "/" if "/" in gt else "|" if "|" in gt else None
    if sep is None:
        gt_code = GT_OTHER
    else:
        alleles = gt.split(sep)
        if len(alleles) != 2 or any(a in {".", ""} for a in alleles):
            gt_code = GT_MISSING
        elif set(alleles) == {"0"}:
            gt_code = GT_HOM_REF
        elif set(alleles) == {"1"}:
            gt_code = GT_HOM_ALT
        elif set(alleles) == {"0", "1"}:
            gt_code = GT_HET
        else:
            gt_code = GT_OTHER

    # AD parsing: this script assumes the second colon field is AD.
    # This matches bcftools query fields like [%GT:%AD].
    ab = np.nan
    depth = 0
    if len(parts) >= 2:
        ad = parts[1]
        if "," in ad:
            try:
                nums = ad.split(",")
                if len(nums) >= 2:
                    ref = int(float(nums[0]))
                    alt = int(float(nums[1]))
                    depth = ref + alt
                    if depth > 0:
                        ab = alt / depth
            except Exception:
                pass

    return gt_code, ab, depth


def load_samples(path):
    samples = []
    with open_maybe_gzip(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            samples.append(line.split()[0])
    if not samples:
        raise ValueError(f"No samples found in {path}")
    dupes = [s for s, n in Counter(samples).items() if n > 1]
    if dupes:
        raise ValueError(f"Duplicate samples in --samples: {dupes[:10]}")
    return samples


def load_metadata(path):
    sample_to_type = {}
    sample_counts = Counter()

    with open_maybe_gzip(path) as f:
        header = f.readline().strip().split()
        if not header:
            raise ValueError("Metadata file is empty")
        header_lc = [h.lower() for h in header]
        if "sample" not in header_lc or "type" not in header_lc:
            raise ValueError("Metadata must contain columns named: sample and type")
        si = header_lc.index("sample")
        ti = header_lc.index("type")

        for line in f:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split()
            if len(fields) <= max(si, ti):
                raise ValueError(f"Malformed metadata line: {line.rstrip()}")
            sample = fields[si]
            typ = fields[ti].lower()
            if typ not in {"homokaryon", "heterokaryon"}:
                raise ValueError(
                    f"Invalid type for sample {sample}: {typ}; expected homokaryon or heterokaryon"
                )
            sample_counts[sample] += 1
            sample_to_type[sample] = typ

    dupes = sorted([s for s, n in sample_counts.items() if n > 1])
    if dupes:
        raise ValueError(f"Duplicate sample IDs in metadata: {dupes[:10]}")

    return sample_to_type


def infer_samples_from_header(first_line):
    header = first_line.rstrip("\n").split("\t")
    if len(header) < 3:
        raise ValueError("Headered table must have CHROM, POS, and sample columns")
    return header[2:]


def compatible_with_target_het(code_a, code_b):
    """
    Genotype-union compatibility for target 0/1.

    Compatible:
        0/0 + 1/1
        0/0 + 0/1
        1/1 + 0/1
        0/1 + 0/1
    Not compatible:
        0/0 + 0/0
        1/1 + 1/1
        missing/other
    """
    valid = (
        ((code_a == GT_HOM_REF) | (code_a == GT_HET) | (code_a == GT_HOM_ALT))
        & ((code_b == GT_HOM_REF) | (code_b == GT_HET) | (code_b == GT_HOM_ALT))
    )
    has_ref = (code_a == GT_HOM_REF) | (code_a == GT_HET) | (code_b == GT_HOM_REF) | (code_b == GT_HET)
    has_alt = (code_a == GT_HOM_ALT) | (code_a == GT_HET) | (code_b == GT_HOM_ALT) | (code_b == GT_HET)
    return valid & has_ref & has_alt


def update_reservoir(reservoir, item, seen_count, sample_size, rng):
    """Reservoir sampling: seen_count is 1-based count after seeing this item."""
    if len(reservoir) < sample_size:
        reservoir.append(item)
    else:
        j = rng.randrange(seen_count)
        if j < sample_size:
            reservoir[j] = item


def collect_target_sites(
    table_path,
    samples,
    target_sample,
    hom_samples,
    sample_to_col,
    n_sites,
    seed,
    no_header,
    min_target_depth,
    target_ab_min,
    target_ab_max,
    progress_every,
):
    rng = random.Random(seed)
    target_col = sample_to_col[target_sample]
    hom_cols = [sample_to_col[s] for s in hom_samples]

    reservoir = []
    seen_target_het = 0
    line_count = 0

    with open_maybe_gzip(table_path) as f:
        if not no_header:
            next(f)

        for line in f:
            if not line.strip():
                continue
            line_count += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(samples) + 2:
                # fallback to whitespace splitting if input is not truly tab-separated
                fields = line.strip().split()
            if len(fields) < len(samples) + 2:
                raise ValueError(
                    f"Line has {len(fields)} columns but expected at least {len(samples) + 2}: {line[:100]}"
                )

            chrom = fields[0]
            pos = fields[1]

            t_gt, t_ab, t_dp = parse_gt_ad(fields[target_col])
            if t_gt != GT_HET:
                continue
            if not np.isfinite(t_ab) or t_dp < min_target_depth:
                continue
            if t_ab < target_ab_min or t_ab > target_ab_max:
                continue

            hom_gt = np.empty(len(hom_cols), dtype=np.int8)
            hom_ab = np.empty(len(hom_cols), dtype=np.float32)
            hom_dp = np.empty(len(hom_cols), dtype=np.int16)

            for i, c in enumerate(hom_cols):
                gt, ab, dp = parse_gt_ad(fields[c])
                hom_gt[i] = gt
                hom_ab[i] = ab if np.isfinite(ab) else np.nan
                hom_dp[i] = min(dp, 32767)

            seen_target_het += 1
            item = (chrom, pos, float(t_ab), int(t_dp), hom_gt, hom_ab, hom_dp)
            update_reservoir(reservoir, item, seen_target_het, n_sites, rng)

            if progress_every and line_count % progress_every == 0:
                print(
                    f"[{target_sample}] scanned {line_count:,} rows; target het candidates {seen_target_het:,}; reservoir {len(reservoir):,}",
                    file=sys.stderr,
                    flush=True,
                )

    if not reservoir:
        raise ValueError(f"No target-heterozygous sites collected for {target_sample}")

    return reservoir, seen_target_het


def reservoir_to_arrays(reservoir, n_hom):
    chroms = []
    poss = []
    target_ab = np.empty(len(reservoir), dtype=np.float32)
    target_dp = np.empty(len(reservoir), dtype=np.int16)
    hom_gt = np.empty((len(reservoir), n_hom), dtype=np.int8)
    hom_ab = np.empty((len(reservoir), n_hom), dtype=np.float32)
    hom_dp = np.empty((len(reservoir), n_hom), dtype=np.int16)

    for i, (chrom, pos, t_ab, t_dp, hgt, hab, hdp) in enumerate(reservoir):
        chroms.append(chrom)
        poss.append(pos)
        target_ab[i] = t_ab
        target_dp[i] = min(t_dp, 32767)
        hom_gt[i, :] = hgt
        hom_ab[i, :] = hab
        hom_dp[i, :] = hdp

    return chroms, poss, target_ab, target_dp, hom_gt, hom_ab, hom_dp


def safe_corr(x, y):
    if x.size < 3:
        return np.nan
    sx = np.std(x)
    sy = np.std(y)
    if sx == 0 or sy == 0:
        return np.nan
    return float(np.corrcoef(x, y)[0, 1])


def compute_pair_metrics(
    target_sample,
    hom_samples,
    target_ab,
    hom_gt,
    hom_ab,
    hom_dp,
    min_hom_depth,
    min_usable_sites,
):
    n_sites, n_hom = hom_gt.shape
    rows = []

    for i, j in combinations(range(n_hom), 2):
        gt_i = hom_gt[:, i]
        gt_j = hom_gt[:, j]

        comp = compatible_with_target_het(gt_i, gt_j)
        valid_ab = (
            np.isfinite(hom_ab[:, i])
            & np.isfinite(hom_ab[:, j])
            & (hom_dp[:, i] >= min_hom_depth)
            & (hom_dp[:, j] >= min_hom_depth)
        )
        mask = comp & valid_ab
        n = int(mask.sum())
        if n < min_usable_sites:
            continue

        H = target_ab[mask].astype(np.float64)
        A = hom_ab[mask, i].astype(np.float64)
        B = hom_ab[mask, j].astype(np.float64)

        merged50 = 0.5 * (A + B)
        diff50 = H - merged50
        abs50 = np.abs(diff50)
        sq50 = diff50 * diff50

        # Least-squares mixture: H ~= B + w * (A-B)
        X = A - B
        Y = H - B
        denom = float(np.dot(X, X))
        if denom > 0:
            w = float(np.dot(X, Y) / denom)
            if w < 0.0:
                w = 0.0
            elif w > 1.0:
                w = 1.0
        else:
            w = 0.5

        mergedw = w * A + (1.0 - w) * B
        diffw = H - mergedw
        absw = np.abs(diffw)
        sqw = diffw * diffw

        # Optional simple site-level SE for w, not LD-corrected. Useful only as a rough diagnostic.
        if n > 2 and denom > 0:
            rss = float(np.dot(diffw, diffw))
            sigma2 = rss / max(n - 1, 1)
            se_w = math.sqrt(sigma2 / denom)
        else:
            se_w = np.nan

        n_compatible = int(comp.sum())
        n_valid_ab = int(valid_ab.sum())

        # Genotype direction counts among usable sites.
        mi = gt_i[mask]
        mj = gt_j[mask]
        n_00_11 = int(((mi == GT_HOM_REF) & (mj == GT_HOM_ALT)).sum())
        n_11_00 = int(((mi == GT_HOM_ALT) & (mj == GT_HOM_REF)).sum())
        n_het_in_pair = int(((mi == GT_HET) | (mj == GT_HET)).sum())

        rows.append({
            "target_heterokaryon": target_sample,
            "candidate_A": hom_samples[i],
            "candidate_B": hom_samples[j],
            "sampled_target_het_sites": int(n_sites),
            "compatible_sites": n_compatible,
            "valid_ab_sites": n_valid_ab,
            "usable_sites": n,
            "usable_fraction_of_sampled_target_het": n / n_sites if n_sites else 0.0,
            "A00_B11_usable_sites": n_00_11,
            "A11_B00_usable_sites": n_11_00,
            "pair_has_het_usable_sites": n_het_in_pair,
            "mean_AB_diff_50_50": float(np.mean(diff50)),
            "median_AB_diff_50_50": float(np.median(diff50)),
            "mean_abs_AB_diff_50_50": float(np.mean(abs50)),
            "median_abs_AB_diff_50_50": float(np.median(abs50)),
            "rmse_AB_diff_50_50": float(math.sqrt(np.mean(sq50))),
            "corr_H_vs_merged_AB_50_50": safe_corr(H, merged50),
            "best_w_for_A": w,
            "best_w_for_B": 1.0 - w,
            "abs_best_w_minus_0.5": abs(w - 0.5),
            "se_w_naive_site_level": se_w,
            "mean_AB_diff_best_w": float(np.mean(diffw)),
            "median_AB_diff_best_w": float(np.median(diffw)),
            "mean_abs_AB_diff_best_w": float(np.mean(absw)),
            "median_abs_AB_diff_best_w": float(np.median(absw)),
            "rmse_AB_diff_best_w": float(math.sqrt(np.mean(sqw))),
            "corr_H_vs_merged_AB_best_w": safe_corr(H, mergedw),
            "delta_mean_abs_diff_50_minus_best": float(np.mean(abs50) - np.mean(absw)),
            "delta_rmse_50_minus_best": float(math.sqrt(np.mean(sq50)) - math.sqrt(np.mean(sqw))),
        })

    return rows


def write_rows(rows, out_path, append=False):
    if not rows:
        return
    mode = "a" if append else "w"
    header = list(rows[0].keys())
    exists = os.path.exists(out_path) and os.path.getsize(out_path) > 0
    with open(out_path, mode) as out:
        if not append or not exists:
            out.write("\t".join(header) + "\n")
        for r in rows:
            vals = []
            for h in header:
                v = r[h]
                if isinstance(v, float):
                    if np.isnan(v):
                        vals.append("nan")
                    else:
                        vals.append(f"{v:.8g}")
                else:
                    vals.append(str(v))
            out.write("\t".join(vals) + "\n")


def main():
    p = argparse.ArgumentParser(
        description="Random-site allele-balance screen for all homokaryon pairs against heterokaryon targets."
    )
    p.add_argument("--gt-ad-table", required=True,
                   help="Wide table: CHROM POS sample1 sample2 ...; each sample field is GT:AD from bcftools query.")
    p.add_argument("--samples", default=None,
                   help="Sample list matching columns after CHROM/POS. Required with --no-header.")
    p.add_argument("--no-header", action="store_true",
                   help="Use when --gt-ad-table has no header line.")
    p.add_argument("--metadata", required=True,
                   help="Metadata with columns: sample and type; type = homokaryon or heterokaryon.")
    p.add_argument("--target", default=None,
                   help="One heterokaryon target to process. If omitted with --all-targets, processes all heterokaryons by rescanning the table per target.")
    p.add_argument("--all-targets", action="store_true",
                   help="Process all heterokaryons in metadata. This rescans the input once per target; parallel target-wise jobs are usually better.")
    p.add_argument("--out", required=True,
                   help="Output TSV path.")
    p.add_argument("--n-sites", type=int, default=50000,
                   help="Reservoir sample size of target-heterozygous sites per replicate. Default: 50000.")
    p.add_argument("--replicates", type=int, default=1,
                   help="Number of random site-sampling replicates per target. Default: 1.")
    p.add_argument("--seed", type=int, default=1,
                   help="Base random seed. Replicate r uses seed + r + target_index*1000003.")
    p.add_argument("--min-target-depth", type=int, default=10)
    p.add_argument("--min-hom-depth", type=int, default=5)
    p.add_argument("--target-ab-min", type=float, default=0.2)
    p.add_argument("--target-ab-max", type=float, default=0.8)
    p.add_argument("--min-usable-sites", type=int, default=1000,
                   help="Do not output pair metrics with fewer usable sites. Default: 1000.")
    p.add_argument("--progress-every", type=int, default=0,
                   help="Print progress every N scanned variant rows. 0 disables.")
    args = p.parse_args()

    meta = load_metadata(args.metadata)

    # samples / header
    if args.no_header:
        if args.samples is None:
            raise ValueError("--samples is required with --no-header")
        samples = load_samples(args.samples)
    else:
        with open_maybe_gzip(args.gt_ad_table) as f:
            first = f.readline()
        samples = infer_samples_from_header(first)
        if args.samples is not None:
            provided = load_samples(args.samples)
            if provided != samples:
                raise ValueError("--samples does not match table header order")

    sample_to_col = {s: i + 2 for i, s in enumerate(samples)}

    hom_samples = [s for s in samples if meta.get(s) == "homokaryon"]
    het_samples = [s for s in samples if meta.get(s) == "heterokaryon"]

    if not hom_samples:
        raise ValueError("No homokaryons found in metadata/table overlap")
    if not het_samples:
        raise ValueError("No heterokaryons found in metadata/table overlap")

    if args.target:
        if args.target not in het_samples:
            raise ValueError(f"--target {args.target} is not a heterokaryon sample present in the table/metadata")
        targets = [args.target]
    elif args.all_targets:
        targets = het_samples
    else:
        raise ValueError("Specify --target SAMPLE or --all-targets")

    print(f"Samples in table: {len(samples)}", file=sys.stderr)
    print(f"Homokaryons: {len(hom_samples)}", file=sys.stderr)
    print(f"Heterokaryon targets to process: {len(targets)}", file=sys.stderr)
    print(f"Homokaryon pairs per target: {len(hom_samples) * (len(hom_samples)-1) // 2}", file=sys.stderr)

    # overwrite output at start
    if os.path.exists(args.out):
        os.remove(args.out)

    append = False
    for target_index, target in enumerate(targets):
        for rep in range(1, args.replicates + 1):
            seed = args.seed + rep + target_index * 1000003
            print(f"Processing target={target} replicate={rep} seed={seed}", file=sys.stderr, flush=True)

            reservoir, total_candidate_sites = collect_target_sites(
                table_path=args.gt_ad_table,
                samples=samples,
                target_sample=target,
                hom_samples=hom_samples,
                sample_to_col=sample_to_col,
                n_sites=args.n_sites,
                seed=seed,
                no_header=args.no_header,
                min_target_depth=args.min_target_depth,
                target_ab_min=args.target_ab_min,
                target_ab_max=args.target_ab_max,
                progress_every=args.progress_every,
            )

            _, _, target_ab, _, hom_gt, hom_ab, hom_dp = reservoir_to_arrays(reservoir, len(hom_samples))

            rows = compute_pair_metrics(
                target_sample=target,
                hom_samples=hom_samples,
                target_ab=target_ab,
                hom_gt=hom_gt,
                hom_ab=hom_ab,
                hom_dp=hom_dp,
                min_hom_depth=args.min_hom_depth,
                min_usable_sites=args.min_usable_sites,
            )

            for r in rows:
                r["replicate"] = rep
                r["seed"] = seed
                r["total_target_het_sites_seen_for_sampling"] = total_candidate_sites

            # Move replicate/seed/total columns near front by reconstructing rows
            if rows:
                reordered = []
                front = [
                    "target_heterokaryon", "replicate", "seed",
                    "candidate_A", "candidate_B",
                    "total_target_het_sites_seen_for_sampling",
                ]
                for r in rows:
                    nr = {k: r[k] for k in front}
                    for k, v in r.items():
                        if k not in nr:
                            nr[k] = v
                    reordered.append(nr)
                rows = reordered

            write_rows(rows, args.out, append=append)
            append = True
            print(f"Wrote {len(rows):,} pair rows for target={target} rep={rep}", file=sys.stderr, flush=True)

    print(f"Done. Output: {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
