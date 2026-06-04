#!/usr/bin/env python3

import gzip
import argparse
from pathlib import Path
import statistics
import math


def open_maybe_gzip(path):
    """Open plain text or gzipped file."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def get_sample_name(path):
    """Infer sample name from mosdepth regions filename."""
    name = Path(path).name
    name = name.replace(".regions.bed.gz", "")
    name = name.replace(".regions.bed", "")
    name = name.replace(".mosdepth", "")
    return name


def is_mitochondria_contig(chrom):
    """Return True if contig name appears mitochondrial."""
    chrom_lower = chrom.lower()

    mito_keywords = [
        "mitochondria",
        "mitochondrion",
        "mitochondrial",
        "mito",
        "chrmt",
        "chrm",
    ]

    # Avoid excluding random contigs containing only "mt" inside longer words
    if chrom_lower in {"mt", "m"}:
        return True

    return any(k in chrom_lower for k in mito_keywords)


def read_mosdepth_regions(path):
    """
    Read mosdepth *.regions.bed.gz file.

    Expected columns:
    chrom    start    end    depth
    """
    windows = []

    with open_maybe_gzip(path) as f:
        for line in f:
            if line.strip() == "":
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 4:
                continue

            chrom = fields[0]

            if is_mitochondria_contig(chrom):
                continue

            try:
                start = int(fields[1])
                end = int(fields[2])
                depth = float(fields[3])
            except ValueError:
                continue

            windows.append((chrom, start, end, depth))

    return windows


def safe_median(values):
    if len(values) == 0:
        return float("nan")
    return statistics.median(values)


def safe_mean(values):
    if len(values) == 0:
        return float("nan")
    return statistics.mean(values)


def format_float(x, digits=4):
    if x is None or math.isnan(x):
        return "NA"
    return f"{x:.{digits}f}"


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Define per-sample confident nuclear depth windows from mosdepth "
            "regions output and summarize retained-window coverage."
        )
    )

    parser.add_argument(
        "-i", "--input_dir",
        default="mosdepth_5kb",
        help="Directory containing *.regions.bed.gz files"
    )

    parser.add_argument(
        "-o", "--output_dir",
        default="confident_windows",
        help="Output directory for per-sample confident BED files"
    )

    parser.add_argument(
        "-s", "--summary",
        default="mosdepth_5kb_confident_summary.tsv",
        help="Summary output TSV"
    )

    parser.add_argument(
        "--lower_fraction",
        type=float,
        default=0.7,
        help="Lower cutoff as fraction of median nuclear window depth"
    )

    parser.add_argument(
        "--upper_fraction",
        type=float,
        default=1.3,
        help="Upper cutoff as fraction of median nuclear window depth"
    )

    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    region_files = sorted(input_dir.glob("*.regions.bed.gz"))

    if len(region_files) == 0:
        raise FileNotFoundError(f"No *.regions.bed.gz files found in {input_dir}")

    with open(args.summary, "w") as summary:
        summary.write(
            "sample\t"
            "median_nuclear_depth\t"
            "mean_nuclear_depth\t"
            "lower_cutoff\t"
            "upper_cutoff\t"
            "median_confident_depth\t"
            "mean_confident_depth\t"
            "confident_windows\t"
            "confident_bp\t"
            "input_nuclear_windows\t"
            "input_nuclear_bp\t"
            "fraction_confident_bp\n"
        )

        for region_file in region_files:
            sample = get_sample_name(region_file)
            windows = read_mosdepth_regions(region_file)

            if len(windows) == 0:
                print(f"WARNING: {sample} has no non-mitochondrial windows. Skipping.")
                continue

            depths = [w[3] for w in windows]
            median_depth = safe_median(depths)
            mean_depth = safe_mean(depths)

            lower_cutoff = median_depth * args.lower_fraction
            upper_cutoff = median_depth * args.upper_fraction

            out_bed = output_dir / (
                f"{sample}.nuclear.median_"
                f"{args.lower_fraction}_{args.upper_fraction}x.bed"
            )

            confident_windows = 0
            confident_bp = 0
            input_bp = 0
            confident_depths = []

            with open(out_bed, "w") as out:
                for chrom, start, end, depth in windows:
                    window_bp = end - start
                    input_bp += window_bp

                    if lower_cutoff <= depth <= upper_cutoff:
                        out.write(f"{chrom}\t{start}\t{end}\t{depth:.4f}\n")
                        confident_windows += 1
                        confident_bp += window_bp
                        confident_depths.append(depth)

            median_confident_depth = safe_median(confident_depths)
            mean_confident_depth = safe_mean(confident_depths)

            if input_bp > 0:
                fraction_confident_bp = confident_bp / input_bp
            else:
                fraction_confident_bp = float("nan")

            summary.write(
                f"{sample}\t"
                f"{format_float(median_depth)}\t"
                f"{format_float(mean_depth)}\t"
                f"{format_float(lower_cutoff)}\t"
                f"{format_float(upper_cutoff)}\t"
                f"{format_float(median_confident_depth)}\t"
                f"{format_float(mean_confident_depth)}\t"
                f"{confident_windows}\t"
                f"{confident_bp}\t"
                f"{len(windows)}\t"
                f"{input_bp}\t"
                f"{format_float(fraction_confident_bp)}\n"
            )

            print(
                f"{sample}: "
                f"nuclear median={median_depth:.2f}, "
                f"nuclear mean={mean_depth:.2f}, "
                f"confident median={median_confident_depth:.2f}, "
                f"confident mean={mean_confident_depth:.2f}, "
                f"cutoff={lower_cutoff:.2f}-{upper_cutoff:.2f}, "
                f"confident_bp={confident_bp}, "
                f"fraction_confident_bp={fraction_confident_bp:.3f}"
            )


if __name__ == "__main__":
    main()
