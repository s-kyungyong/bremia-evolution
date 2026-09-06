#!/usr/bin/env python3
"""
Build focal-isolate LOH consensus intervals from pairwise HMM track tables,
then intersect the two focal consensuses to define shared LOH core intervals.

A focal interval is retained where at least N distinct within-LDG comparators
support the focal isolate as `more_homozygous_sample`.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

Interval = Tuple[int, int]


def read_samples(path: Path) -> List[str]:
    samples: List[str] = []
    with path.open() as handle:
        for line in handle:
            value = line.strip().split()[0] if line.strip() else ""
            if value and not value.startswith("#"):
                samples.append(value)
    if not samples:
        raise ValueError(f"No samples found in {path}")
    if len(samples) != len(set(samples)):
        raise ValueError(f"Duplicate sample identifiers in {path}")
    return samples


def merge_intervals(intervals: Iterable[Interval], gap_bp: int = 0) -> List[Interval]:
    ordered = sorted((min(a, b), max(a, b)) for a, b in intervals if b > a)
    if not ordered:
        return []
    merged: List[List[int]] = [[ordered[0][0], ordered[0][1]]]
    for start, end in ordered[1:]:
        current = merged[-1]
        if start <= current[1] + gap_bp:
            current[1] = max(current[1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


def interval_overlap(a: Interval, b: Interval) -> Interval | None:
    start = max(a[0], b[0])
    end = min(a[1], b[1])
    return (start, end) if end > start else None


def read_focal_tracks(
    tracks_dir: Path,
    group_samples: Sequence[str],
    focal: str,
    chrom: str,
    glob_pattern: str,
) -> Dict[str, List[Interval]]:
    group = set(group_samples)
    if focal not in group:
        raise ValueError(f"Focal sample {focal!r} is not present in its group sample file")

    by_comparator: Dict[str, List[Interval]] = defaultdict(list)
    files = sorted(tracks_dir.rglob(glob_pattern))
    if not files:
        raise FileNotFoundError(
            f"No files matching {glob_pattern!r} found recursively under {tracks_dir}"
        )

    for path in files:
        with path.open() as handle:
            first = handle.readline()
            if not first.strip():
                continue
            header = first.rstrip("\n").split("\t")
            required = {
                "sample_a", "sample_b", "chrom", "start", "end",
                "more_homozygous_sample",
            }
            if not required.issubset(header):
                continue
            reader = csv.DictReader(handle, fieldnames=header, delimiter="\t")
            for row in reader:
                sample_a = str(row["sample_a"])
                sample_b = str(row["sample_b"])
                if focal not in {sample_a, sample_b}:
                    continue
                comparator = sample_b if sample_a == focal else sample_a
                if comparator not in group or comparator == focal:
                    continue
                if str(row["chrom"]) != chrom:
                    continue
                if str(row["more_homozygous_sample"]) != focal:
                    continue
                try:
                    start = int(float(row["start"]))
                    end = int(float(row["end"]))
                except (TypeError, ValueError):
                    continue
                if end > start:
                    by_comparator[comparator].append((start, end))

    return {
        comparator: merge_intervals(intervals)
        for comparator, intervals in by_comparator.items()
        if intervals
    }


def support_consensus(
    by_comparator: Dict[str, List[Interval]],
    min_support: int,
    merge_gap_bp: int,
) -> List[Tuple[int, int, int, str]]:
    if min_support < 1:
        raise ValueError("Minimum comparator support must be at least 1")
    boundaries = set()
    for intervals in by_comparator.values():
        for start, end in intervals:
            boundaries.add(start)
            boundaries.add(end)
    ordered = sorted(boundaries)
    if len(ordered) < 2:
        return []

    atomic: List[Tuple[int, int, int, str]] = []
    for left, right in zip(ordered[:-1], ordered[1:]):
        if right <= left:
            continue
        midpoint = (left + right) // 2
        supporters = sorted(
            comparator
            for comparator, intervals in by_comparator.items()
            if any(start <= midpoint < end for start, end in intervals)
        )
        if len(supporters) >= min_support:
            atomic.append((left, right, len(supporters), ",".join(supporters)))

    if not atomic:
        return []

    merged: List[List[object]] = []
    for start, end, n_support, supporters in atomic:
        supporter_set = set(supporters.split(",")) if supporters else set()
        if merged and start <= int(merged[-1][1]) + merge_gap_bp:
            merged[-1][1] = max(int(merged[-1][1]), end)
            merged[-1][3].update(supporter_set)
            merged[-1][2] = len(merged[-1][3])
        else:
            merged.append([start, end, len(supporter_set), supporter_set])

    return [
        (int(start), int(end), int(n_support), ",".join(sorted(supporters)))
        for start, end, n_support, supporters in merged
    ]


def intersect_consensuses(
    a: Sequence[Tuple[int, int, int, str]],
    b: Sequence[Tuple[int, int, int, str]],
    merge_gap_bp: int,
) -> List[Tuple[int, int, int, int, str, str]]:
    raw: List[Tuple[int, int, int, int, str, str]] = []
    for a_start, a_end, a_n, a_supporters in a:
        for b_start, b_end, b_n, b_supporters in b:
            overlap = interval_overlap((a_start, a_end), (b_start, b_end))
            if overlap:
                raw.append(
                    (
                        overlap[0], overlap[1], a_n, b_n,
                        a_supporters, b_supporters,
                    )
                )
    if not raw:
        return []

    raw.sort()
    merged: List[List[object]] = []
    for start, end, a_n, b_n, a_s, b_s in raw:
        a_set = set(a_s.split(",")) if a_s else set()
        b_set = set(b_s.split(",")) if b_s else set()
        if merged and start <= int(merged[-1][1]) + merge_gap_bp:
            merged[-1][1] = max(int(merged[-1][1]), end)
            merged[-1][4].update(a_set)
            merged[-1][5].update(b_set)
            merged[-1][2] = len(merged[-1][4])
            merged[-1][3] = len(merged[-1][5])
        else:
            merged.append([start, end, len(a_set), len(b_set), a_set, b_set])

    return [
        (
            int(start), int(end), int(a_n), int(b_n),
            ",".join(sorted(a_set)), ",".join(sorted(b_set)),
        )
        for start, end, a_n, b_n, a_set, b_set in merged
    ]


def write_consensus(
    path: Path,
    chrom: str,
    focal: str,
    rows: Sequence[Tuple[int, int, int, str]],
) -> None:
    with path.open("w") as handle:
        handle.write(
            "chrom\tstart\tend\tfocal\tn_comparator_support\tcomparators\n"
        )
        for start, end, n_support, supporters in rows:
            handle.write(
                f"{chrom}\t{start}\t{end}\t{focal}\t{n_support}\t{supporters}\n"
            )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tracks-dir-a", required=True, type=Path)
    parser.add_argument("--tracks-dir-b", required=True, type=Path)
    parser.add_argument("--group-a", required=True, type=Path)
    parser.add_argument("--group-b", required=True, type=Path)
    parser.add_argument("--focal-a", required=True)
    parser.add_argument("--focal-b", required=True)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--tracks-glob", default="*.hmm_tracks.tsv")
    parser.add_argument("--min-comparator-support-a", type=int, default=1)
    parser.add_argument("--min-comparator-support-b", type=int, default=1)
    parser.add_argument("--merge-gap-bp", type=int, default=5000)
    parser.add_argument("--output-prefix", required=True, type=Path)
    args = parser.parse_args()

    group_a = read_samples(args.group_a)
    group_b = read_samples(args.group_b)

    tracks_a = read_focal_tracks(
        args.tracks_dir_a, group_a, args.focal_a, args.chrom, args.tracks_glob
    )
    tracks_b = read_focal_tracks(
        args.tracks_dir_b, group_b, args.focal_b, args.chrom, args.tracks_glob
    )

    consensus_a = support_consensus(
        tracks_a, args.min_comparator_support_a, args.merge_gap_bp
    )
    consensus_b = support_consensus(
        tracks_b, args.min_comparator_support_b, args.merge_gap_bp
    )
    shared = intersect_consensuses(consensus_a, consensus_b, args.merge_gap_bp)

    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    a_path = Path(f"{args.output_prefix}.{args.focal_a}.consensus.tsv")
    b_path = Path(f"{args.output_prefix}.{args.focal_b}.consensus.tsv")
    shared_tsv = Path(f"{args.output_prefix}.shared_core.tsv")
    shared_bed = Path(f"{args.output_prefix}.shared_core.bed")

    write_consensus(a_path, args.chrom, args.focal_a, consensus_a)
    write_consensus(b_path, args.chrom, args.focal_b, consensus_b)

    with shared_tsv.open("w") as handle:
        handle.write(
            "chrom\tstart\tend\tfocal_a\tfocal_b\t"
            "n_support_a\tn_support_b\tcomparators_a\tcomparators_b\n"
        )
        for start, end, a_n, b_n, a_s, b_s in shared:
            handle.write(
                f"{args.chrom}\t{start}\t{end}\t{args.focal_a}\t{args.focal_b}\t"
                f"{a_n}\t{b_n}\t{a_s}\t{b_s}\n"
            )

    with shared_bed.open("w") as handle:
        for start, end, *_ in shared:
            handle.write(f"{args.chrom}\t{start}\t{end}\n")

    print(f"{args.focal_a}: {len(consensus_a)} consensus interval(s)")
    print(f"{args.focal_b}: {len(consensus_b)} consensus interval(s)")
    print(f"Shared core: {len(shared)} interval(s)")
    print(f"Wrote: {shared_bed}")
    if not shared:
        raise SystemExit(
            "No shared core intervals were found. Inspect the two consensus TSV files "
            "or lower the comparator-support threshold."
        )


if __name__ == "__main__":
    main()
