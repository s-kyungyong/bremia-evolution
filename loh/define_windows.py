"""
Classify mosdepth 1-kb windows as strict, soft, or hard for downstream
allele-balance analysis.

Expected mosdepth command:
    mosdepth -n --by 1000 --thresholds 1,5,10 PREFIX INPUT.bam

Normalization and default classification:
    1. Compute a provisional median from all non-mitochondrial 1-kb windows.
    2. Exclude windows with depth <0.1x the provisional median.
    3. Recompute the median once from the remaining windows; this is the
       refined normalization median. The refinement is not iterated.
    4. Normalize and classify all original windows using the refined median.

    strict: 0.8-1.2x refined median and >=50% bases at >=10X
    soft:   0.7-1.3x refined median and >=50% bases at >=10X, but not strict
    hard:   outside 0.7-1.3x or <50% bases at >=10X

Per-sample output:
    SAMPLE.window_classes_1kb.bed

This is the only file make_directional_bins.py reads from this stage
(via --window-class-dir / --window-class-pattern); it performs its own
aggregation into summary bins (--summary-bin-bp) directly from these
per-atomic-1kb-bin classifications. An earlier version of this script also
produced merged "confident interval" files and multi-scale sliding
"scannable window" files (3kb and 5kb); neither make_directional_bins.py
nor anything downstream ever read them, so that machinery has been removed
rather than left as unused dead weight. If a future consumer needs
window-level or region-level aggregation at a different scale, it can be
computed directly from window_classes_1kb.bed.

The BED-like output is headerless. A combined sample summary is also written.
"""

import argparse
import gzip
import math
import statistics
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def open_maybe_gzip(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def get_sample_name(path: Path) -> str:
    name = path.name
    for suffix in (
        ".mosdepth.regions.bed.gz",
        ".mosdepth.regions.bed",
        ".regions.bed.gz",
        ".regions.bed",
    ):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def is_mitochondria_contig(chrom: str) -> bool:
    chrom_lower = chrom.lower()
    mito_keywords = [
        "mitochondria",
        "mitochondrion",
        "mitochondrial",
        "mito",
        "chrmt",
        "chrm",
    ]
    if chrom_lower in {"mt", "m"}:
        return True
    return any(keyword in chrom_lower for keyword in mito_keywords)


def safe_median(values: List[float]) -> float:
    return statistics.median(values) if values else float("nan")


def safe_mean(values: List[float]) -> float:
    return statistics.mean(values) if values else float("nan")


def format_float(value: float, digits: int = 4) -> str:
    if value is None or math.isnan(value):
        return "NA"
    return f"{value:.{digits}f}"


def read_mosdepth_regions(path: Path) -> List[dict]:
    windows = []

    with open_maybe_gzip(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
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

            if end <= start:
                raise ValueError(
                    f"{path}:{line_number}: end must be greater than start"
                )

            windows.append(
                {
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "window_bp": end - start,
                    "depth": depth,
                }
            )

    return windows


def normalize_threshold_name(text: str) -> str:
    return text.strip().lower().removesuffix("x")


def read_threshold_counts(
    path: Path,
    requested_threshold: str,
) -> Dict[Tuple[str, int, int], int]:
    requested = normalize_threshold_name(requested_threshold)
    counts: Dict[Tuple[str, int, int], int] = {}
    threshold_column: Optional[int] = None

    with open_maybe_gzip(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if fields[0].startswith("#"):
                header = [field.lstrip("#") for field in fields]
                normalized = [
                    normalize_threshold_name(field)
                    for field in header
                ]
                candidates = [
                    index
                    for index, value in enumerate(normalized)
                    if value == requested
                ]

                if not candidates:
                    raise ValueError(
                        f"Could not find threshold {requested_threshold!r} "
                        f"in header of {path}: {header}"
                    )

                threshold_column = candidates[0]
                continue

            if len(fields) < 5:
                continue

            chrom = fields[0]
            if is_mitochondria_contig(chrom):
                continue

            if threshold_column is None:
                if requested == "10":
                    threshold_column = len(fields) - 1
                else:
                    raise ValueError(
                        f"{path} has no header. Cannot safely identify "
                        f"threshold {requested_threshold!r}."
                    )

            if threshold_column >= len(fields):
                raise ValueError(
                    f"{path}:{line_number}: threshold column is missing"
                )

            try:
                start = int(fields[1])
                end = int(fields[2])
                bases = int(fields[threshold_column])
            except ValueError:
                continue

            if end <= start:
                raise ValueError(
                    f"{path}:{line_number}: end must be greater than start"
                )

            window_bp = end - start
            if bases < 0 or bases > window_bp:
                raise ValueError(
                    f"{path}:{line_number}: threshold count {bases} is "
                    f"outside 0-{window_bp}"
                )

            key = (chrom, start, end)
            if key in counts:
                raise ValueError(
                    f"Duplicate threshold interval in {path}: {key}"
                )

            counts[key] = bases

    if not counts:
        raise ValueError(f"No usable threshold records found in {path}")

    return counts


def find_threshold_file(
    input_dir: Path,
    sample: str,
    threshold_suffix: str,
) -> Path:
    candidates = [input_dir / f"{sample}{threshold_suffix}"]

    if threshold_suffix.endswith(".gz"):
        candidates.append(input_dir / f"{sample}{threshold_suffix[:-3]}")
    else:
        candidates.append(input_dir / f"{sample}{threshold_suffix}.gz")

    for candidate in candidates:
        if candidate.exists():
            return candidate

    raise FileNotFoundError(
        f"No threshold file found for {sample}. Tried: "
        + ", ".join(str(path) for path in candidates)
    )


def classify_window(
    normalized_depth: float,
    fraction_10x: float,
    strict_lower: float,
    strict_upper: float,
    soft_lower: float,
    soft_upper: float,
    min_fraction_10x: float,
) -> str:
    if fraction_10x < min_fraction_10x:
        return "hard"

    if strict_lower <= normalized_depth <= strict_upper:
        return "strict"

    if soft_lower <= normalized_depth <= soft_upper:
        return "soft"

    return "hard"


def write_window_classes(path: Path, windows: List[dict]) -> None:
    with open(path, "w") as handle:
        for row in sorted(
            windows,
            key=lambda value: (value["chrom"], value["start"]),
        ):
            handle.write(
                f"{row['chrom']}\t"
                f"{row['start']}\t"
                f"{row['end']}\t"
                f"{row['class']}\t"
                f"{row['depth']:.4f}\t"
                f"{row['normalized_depth']:.4f}\t"
                f"{row['bases_ge_10x']}\t"
                f"{row['fraction_10x']:.4f}\n"
            )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Classify 1-kb mosdepth windows as strict/soft/hard for "
            "downstream allele-balance analysis."
        )
    )

    parser.add_argument(
        "-i",
        "--input_dir",
        default="mosdepth_1kb",
    )
    parser.add_argument(
        "-o",
        "--output_dir",
        default="confident_windows_1kb",
    )
    parser.add_argument(
        "-s",
        "--summary",
        default="mosdepth_1kb_confident_summary.tsv",
    )
    parser.add_argument(
        "--regions_glob",
        default="*.mosdepth.regions.bed.gz",
    )
    parser.add_argument(
        "--threshold_suffix",
        default=".mosdepth.thresholds.bed.gz",
    )
    parser.add_argument(
        "--threshold_label",
        default="10X",
    )
    parser.add_argument(
        "--strict_lower_fraction",
        type=float,
        default=0.8,
    )
    parser.add_argument(
        "--strict_upper_fraction",
        type=float,
        default=1.2,
    )
    parser.add_argument(
        "--soft_lower_fraction",
        type=float,
        default=0.7,
    )
    parser.add_argument(
        "--soft_upper_fraction",
        type=float,
        default=1.3,
    )
    parser.add_argument(
        "--min_fraction_10x",
        type=float,
        default=0.5,
    )
    parser.add_argument(
        "--normalization_min_fraction",
        type=float,
        default=0.1,
        help=(
            "Exclude windows below this fraction of the provisional "
            "median when estimating the refined normalization median "
            "[default: 0.1]. The refinement is performed once."
        ),
    )
    parser.add_argument(
        "--atomic_window_bp",
        type=int,
        default=1000,
    )

    args = parser.parse_args()

    if not (
        0
        <= args.soft_lower_fraction
        <= args.strict_lower_fraction
        <= args.strict_upper_fraction
        <= args.soft_upper_fraction
    ):
        parser.error(
            "Require soft_lower <= strict_lower <= "
            "strict_upper <= soft_upper"
        )

    if not 0 <= args.min_fraction_10x <= 1:
        parser.error(
            "--min_fraction_10x must be between 0 and 1"
        )

    if not 0 <= args.normalization_min_fraction < 1:
        parser.error(
            "--normalization_min_fraction must be >=0 and <1"
        )

    if args.atomic_window_bp < 1:
        parser.error("--atomic_window_bp must be positive")

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    region_files = sorted(input_dir.glob(args.regions_glob))

    if not region_files:
        raise FileNotFoundError(
            f"No regions files matching {args.regions_glob!r} "
            f"in {input_dir}"
        )

    summary_columns = [
        "sample",
        "provisional_median_nuclear_depth",
        "refined_median_nuclear_depth",
        "mean_nuclear_depth",
        "normalization_min_fraction",
        "normalization_excluded_windows",
        "normalization_excluded_bp",
        "normalization_excluded_fraction_bp",
        "provisional_windows_0.9_1.1",
        "provisional_bp_0.9_1.1",
        "provisional_fraction_bp_0.9_1.1",
        "refined_windows_0.9_1.1",
        "refined_bp_0.9_1.1",
        "refined_fraction_bp_0.9_1.1",
        "change_windows_0.9_1.1",
        "fold_change_windows_0.9_1.1",
        "strict_lower_depth",
        "strict_upper_depth",
        "soft_lower_depth",
        "soft_upper_depth",
        "min_fraction_10x",
        "input_nuclear_windows",
        "input_nuclear_bp",
        "strict_windows",
        "strict_bp",
        "strict_fraction_bp",
        "soft_windows",
        "soft_bp",
        "soft_fraction_bp",
        "hard_windows",
        "hard_bp",
        "hard_fraction_bp",
    ]

    with open(args.summary, "w") as summary:
        summary.write("\t".join(summary_columns) + "\n")

        for region_file in region_files:
            sample = get_sample_name(region_file)
            threshold_file = find_threshold_file(
                input_dir,
                sample,
                args.threshold_suffix,
            )

            windows = read_mosdepth_regions(region_file)
            threshold_counts = read_threshold_counts(
                threshold_file,
                args.threshold_label,
            )

            if not windows:
                print(
                    f"WARNING: {sample} has no nuclear windows; skipping."
                )
                continue

            missing_thresholds = [
                (row["chrom"], row["start"], row["end"])
                for row in windows
                if (row["chrom"], row["start"], row["end"])
                not in threshold_counts
            ]

            if missing_thresholds:
                preview = ", ".join(
                    f"{chrom}:{start}-{end}"
                    for chrom, start, end
                    in missing_thresholds[:5]
                )
                raise ValueError(
                    f"{sample}: {len(missing_thresholds)} regions lack "
                    f"matching threshold records. Examples: {preview}"
                )

            depths = [row["depth"] for row in windows]
            provisional_median_depth = safe_median(depths)
            mean_depth = safe_mean(depths)

            if (
                not math.isfinite(provisional_median_depth)
                or provisional_median_depth <= 0
            ):
                raise ValueError(
                    f"{sample}: non-positive provisional nuclear median "
                    f"depth ({provisional_median_depth})"
                )

            # One-pass refinement: remove only extremely low-depth windows
            # relative to the provisional median, then recompute once. Do not
            # iterate, because repeated trimming can progressively bias the
            # normalization denominator upward.
            normalization_cutoff = (
                provisional_median_depth
                * args.normalization_min_fraction
            )
            normalization_windows = [
                row for row in windows
                if row["depth"] >= normalization_cutoff
            ]
            excluded_windows = [
                row for row in windows
                if row["depth"] < normalization_cutoff
            ]

            if not normalization_windows:
                raise ValueError(
                    f"{sample}: all windows were excluded from normalization "
                    f"using cutoff {normalization_cutoff:.4f}x depth"
                )

            refined_median_depth = safe_median(
                [row["depth"] for row in normalization_windows]
            )
            if (
                not math.isfinite(refined_median_depth)
                or refined_median_depth <= 0
            ):
                raise ValueError(
                    f"{sample}: non-positive refined nuclear median depth "
                    f"({refined_median_depth})"
                )

            input_bp = sum(row["window_bp"] for row in windows)
            excluded_bp = sum(row["window_bp"] for row in excluded_windows)

            def centered_stats(median_depth: float) -> Tuple[int, int]:
                lower = 0.9 * median_depth
                upper = 1.1 * median_depth
                centered = [
                    row for row in windows
                    if lower <= row["depth"] <= upper
                ]
                return (
                    len(centered),
                    sum(row["window_bp"] for row in centered),
                )

            provisional_centered_windows, provisional_centered_bp = (
                centered_stats(provisional_median_depth)
            )
            refined_centered_windows, refined_centered_bp = (
                centered_stats(refined_median_depth)
            )

            strict_lower_depth = (
                refined_median_depth * args.strict_lower_fraction
            )
            strict_upper_depth = (
                refined_median_depth * args.strict_upper_fraction
            )
            soft_lower_depth = (
                refined_median_depth * args.soft_lower_fraction
            )
            soft_upper_depth = (
                refined_median_depth * args.soft_upper_fraction
            )

            for row in windows:
                key = (
                    row["chrom"],
                    row["start"],
                    row["end"],
                )
                bases_ge_10x = threshold_counts[key]
                fraction_10x = (
                    bases_ge_10x / row["window_bp"]
                )
                normalized_depth = (
                    row["depth"] / refined_median_depth
                )
                label = classify_window(
                    normalized_depth=normalized_depth,
                    fraction_10x=fraction_10x,
                    strict_lower=args.strict_lower_fraction,
                    strict_upper=args.strict_upper_fraction,
                    soft_lower=args.soft_lower_fraction,
                    soft_upper=args.soft_upper_fraction,
                    min_fraction_10x=args.min_fraction_10x,
                )

                row.update(
                    {
                        "normalized_depth": normalized_depth,
                        "bases_ge_10x": bases_ge_10x,
                        "fraction_10x": fraction_10x,
                        "class": label,
                    }
                )

            class_counts = {
                label: sum(
                    row["class"] == label
                    for row in windows
                )
                for label in ("strict", "soft", "hard")
            }

            class_bp = {
                label: sum(
                    row["window_bp"]
                    for row in windows
                    if row["class"] == label
                )
                for label in ("strict", "soft", "hard")
            }

            class_path = (
                output_dir
                / f"{sample}.window_classes_1kb.bed"
            )

            write_window_classes(class_path, windows)

            change_centered_windows = (
                refined_centered_windows - provisional_centered_windows
            )
            fold_change_centered_windows = (
                refined_centered_windows / provisional_centered_windows
                if provisional_centered_windows > 0
                else float("nan")
            )

            summary_values = [
                sample,
                format_float(provisional_median_depth),
                format_float(refined_median_depth),
                format_float(mean_depth),
                format_float(args.normalization_min_fraction),
                str(len(excluded_windows)),
                str(excluded_bp),
                format_float(
                    excluded_bp / input_bp
                    if input_bp
                    else float("nan")
                ),
                str(provisional_centered_windows),
                str(provisional_centered_bp),
                format_float(
                    provisional_centered_bp / input_bp
                    if input_bp
                    else float("nan")
                ),
                str(refined_centered_windows),
                str(refined_centered_bp),
                format_float(
                    refined_centered_bp / input_bp
                    if input_bp
                    else float("nan")
                ),
                str(change_centered_windows),
                format_float(fold_change_centered_windows),
                format_float(strict_lower_depth),
                format_float(strict_upper_depth),
                format_float(soft_lower_depth),
                format_float(soft_upper_depth),
                format_float(args.min_fraction_10x),
                str(len(windows)),
                str(input_bp),
                str(class_counts["strict"]),
                str(class_bp["strict"]),
                format_float(
                    class_bp["strict"] / input_bp
                    if input_bp
                    else float("nan")
                ),
                str(class_counts["soft"]),
                str(class_bp["soft"]),
                format_float(
                    class_bp["soft"] / input_bp
                    if input_bp
                    else float("nan")
                ),
                str(class_counts["hard"]),
                str(class_bp["hard"]),
                format_float(
                    class_bp["hard"] / input_bp
                    if input_bp
                    else float("nan")
                ),
            ]

            summary.write(
                "\t".join(summary_values) + "\n"
            )

            print(
                f"{sample}: "
                f"provisional_median={provisional_median_depth:.2f}; "
                f"refined_median={refined_median_depth:.2f}; "
                f"normalization_excluded={excluded_bp:,} bp "
                f"({excluded_bp / input_bp:.3f}); "
                f"centered_0.9_1.1={provisional_centered_windows:,}->"
                f"{refined_centered_windows:,} windows; "
                f"strict={class_bp['strict']:,} bp "
                f"({class_bp['strict'] / input_bp:.3f}); "
                f"soft={class_bp['soft']:,} bp "
                f"({class_bp['soft'] / input_bp:.3f}); "
                f"hard={class_bp['hard']:,} bp "
                f"({class_bp['hard'] / input_bp:.3f})"
            )


if __name__ == "__main__":
    main()
