#!/usr/bin/env python3
"""
Pairwise LOH genotype-category comparison, with explicit coverage-class
tracking and matched-class restriction.

This revises the earlier version by making each sample's coverage
classification (e.g. "strict" / "soft") a tracked, reportable property of
every site, rather than only using it as an opaque pass/fail mask:

1. Ascertainment happens ONCE, upstream, per pair, from the full/large panel
   VCF (`bcftools view -v snps -m2 -M2 -s sampleA,sampleB -r <region>`).
   No allele-count trimming (`-c 1`) is applied, so sites where both focal
   isolates are homozygous-reference are retained and correctly classified
   as `same_homozygous_ref` rather than silently dropped.

2. Genotype inclusion is decided per pair, per site: a site contributes to
   the tally only if BOTH focal isolates individually pass genotype-quality
   filtering (min depth, homozygous-allele-fraction, heterozygous-allele-
   depth) AND fall within an accepted coverage class (--coverage-classes).

3. Each sample's coverage class at every site (e.g. "strict", "soft", or
   "none" if outside any classified interval) is recorded and reported:
       - the per-site TSV gains <sampleA>_class / <sampleB>_class columns
       - a class-pair-stratified summary table is always written
         (region x class_a x class_b x genotype-category counts), so you
         can directly inspect whether divergence concentrates in soft-tier
         or mismatched-tier sites
       - `--matched-class-only` restricts the headline summary.tsv tally to
         sites where class_a == class_b (e.g. both strict, or both soft),
         avoiding comparisons between a confidently-called site in one
         isolate and a marginal one in the other

4. Region sets (one per requested carrier, plus the pairwise overlap when
   exactly two carriers are given) are built directly from a canonical
   LOH-events table via --loh-track / --carrier, as before.

Example
-------
    python3 calculate_windowed_ibs.py \\
        --vcf nuclear.raw.vcf.gz \\
        --region Chr12 \\
        --loh-track ../karyogram/homokaryon.canonical_events.tsv \\
        --carrier 115,12174 \\
        --pair 115:12165 \\
        --pair 115:12174 \\
        --window-class-dir ../confident_windows_1kb \\
        --coverage-classes strict,soft \\
        --matched-class-only \\
        --min-genotype-depth 15 \\
        --min-hom-allele-fraction 0.90 \\
        --min-het-allele-depth 2 \\
        --write-site-level \\
        --output-prefix results/loh_pairwise
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import shutil
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

Interval = Tuple[int, int]  # 0-based, half-open


# --------------------------------------------------------------------------
# Generic helpers
# --------------------------------------------------------------------------

def run_checked(command: Sequence[str], **kwargs) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(command, check=True, **kwargs)
    except subprocess.CalledProcessError as error:
        stderr = getattr(error, "stderr", None)
        message = "Command failed:\n  " + " ".join(map(str, command))
        if stderr:
            if isinstance(stderr, bytes):
                stderr = stderr.decode(errors="replace")
            message += "\n\n" + stderr
        raise RuntimeError(message) from error


def merge_intervals(intervals: Iterable[Interval]) -> List[Interval]:
    ordered = sorted((min(a, b), max(a, b)) for a, b in intervals if b > a)
    if not ordered:
        return []
    merged: List[List[int]] = [[ordered[0][0], ordered[0][1]]]
    for start, end in ordered[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


def intersect_intervals(a: Sequence[Interval], b: Sequence[Interval]) -> List[Interval]:
    a = merge_intervals(a)
    b = merge_intervals(b)
    result: List[Interval] = []
    i = j = 0
    while i < len(a) and j < len(b):
        start = max(a[i][0], b[j][0])
        end = min(a[i][1], b[j][1])
        if start < end:
            result.append((start, end))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return result


def write_bed(intervals: Sequence[Interval], chrom: str, path: Path) -> None:
    with path.open("w") as handle:
        for start, end in intervals:
            handle.write(f"{chrom}\t{start}\t{end}\n")


def position_in_intervals(pos1: int, intervals: Sequence[Interval]) -> bool:
    if not intervals:
        return False
    pos0 = pos1 - 1
    starts = [s for s, _ in intervals]
    index = bisect.bisect_right(starts, pos0) - 1
    return index >= 0 and pos0 < intervals[index][1]


# --------------------------------------------------------------------------
# Region sets from the canonical LOH-events table
# --------------------------------------------------------------------------

def load_carrier_regions(
    events_path: Path,
    chrom: str,
    carriers: Sequence[str],
    delimiter: str,
) -> Dict[str, List[Interval]]:
    carrier_set = set(carriers)
    hits: Dict[str, List[Interval]] = defaultdict(list)

    with events_path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"LDG", "chrom", "start", "end", "n_carriers", "carriers"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"Events table missing expected columns: {sorted(missing)}")
        for row in reader:
            if row["chrom"] != chrom:
                continue
            row_carriers = [c.strip() for c in row["carriers"].split(delimiter) if c.strip()]
            start, end = int(row["start"]), int(row["end"])
            for carrier_id in row_carriers:
                if carrier_id in carrier_set:
                    hits[carrier_id].append((start, end))

    regions: Dict[str, List[Interval]] = {}
    for carrier_id in carriers:
        merged = merge_intervals(hits.get(carrier_id, []))
        regions[f"tract_{carrier_id}"] = merged
        bp = sum(e - s for s, e in merged)
        if merged:
            print(f"  carrier {carrier_id}: {len(merged)} interval(s), {bp:,} bp on {chrom}")
        else:
            print(f"  carrier {carrier_id}: NOT a carrier on {chrom} (0 bp) — treated as valid, empty region")

    if len(carriers) == 2:
        c1, c2 = carriers
        overlap = intersect_intervals(regions[f"tract_{c1}"], regions[f"tract_{c2}"])
        regions[f"overlap_{c1}_{c2}"] = overlap
        bp = sum(e - s for s, e in overlap)
        print(f"  overlap {c1} & {c2}: {len(overlap)} interval(s), {bp:,} bp")
    elif len(carriers) > 2:
        print(
            f"  Note: {len(carriers)} carriers requested; pairwise overlaps are only "
            "auto-computed for exactly 2 carriers."
        )

    return regions


# --------------------------------------------------------------------------
# Per-sample coverage classification (all classes retained, not just
# whichever are "accepted" for pass/fail purposes)
# --------------------------------------------------------------------------

@dataclass
class SampleCoverageClasses:
    starts: List[int]
    ends: List[int]
    labels: List[str]  # lower-cased class label for each merged, non-overlapping interval
    accepted: set  # set of accepted (lower-cased) class labels, for pass/fail

    def class_of(self, pos1: int) -> str:
        pos0 = pos1 - 1
        index = bisect.bisect_right(self.starts, pos0) - 1
        if index >= 0 and pos0 < self.ends[index]:
            return self.labels[index]
        return "none"

    def passes(self, pos1: int) -> bool:
        return self.class_of(pos1) in self.accepted


def read_coverage_file(path: Path, chrom: str, accepted_classes: set[str]) -> SampleCoverageClasses:
    """Load ALL classes present in the BED (not just accepted ones), so the
    per-site class can be reported even for sites that fail the accepted-class
    filter. Assumes classes in the BED do not overlap at the same position
    (standard for a tiled confident-windows BED); if they do, the
    lexicographically last-loaded interval at a given position wins.
    """
    by_class: Dict[str, List[Interval]] = defaultdict(list)
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4 or fields[0] != chrom:
                continue
            label = fields[3].strip().lower()
            start, end = int(fields[1]), int(fields[2])
            if end > start:
                by_class[label].append((start, end))

    if not by_class:
        raise ValueError(f"No {chrom} intervals of any class found in {path}")

    # Merge within each class, then flatten into one sorted, non-overlapping
    # list of (start, end, label) for lookup.
    flattened: List[Tuple[int, int, str]] = []
    for label, intervals in by_class.items():
        for start, end in merge_intervals(intervals):
            flattened.append((start, end, label))
    flattened.sort(key=lambda triple: triple[0])

    starts = [s for s, _, _ in flattened]
    ends = [e for _, e, _ in flattened]
    labels = [label for _, _, label in flattened]

    return SampleCoverageClasses(
        starts=starts, ends=ends, labels=labels, accepted=accepted_classes
    )


def load_coverage_masks(
    samples: Sequence[str],
    directory: Path,
    pattern: str,
    chrom: str,
    accepted_classes: set[str],
) -> Dict[str, SampleCoverageClasses]:
    masks: Dict[str, SampleCoverageClasses] = {}
    for sample in samples:
        path = directory / pattern.format(sample=sample)
        if not path.exists():
            raise FileNotFoundError(f"Coverage BED not found: {path}")
        masks[sample] = read_coverage_file(path, chrom, accepted_classes)
    return masks


# --------------------------------------------------------------------------
# Genotype parsing / quality filtering (per sample, independent of pairing)
# --------------------------------------------------------------------------

def parse_int_field(value: str) -> Optional[int]:
    if value in {"", "."}:
        return None
    try:
        return int(float(value))
    except ValueError:
        return None


def parse_biallelic_ad(value: str) -> Optional[Tuple[int, int]]:
    if value in {"", "."}:
        return None
    fields = value.split(",")
    if len(fields) < 2:
        return None
    ref_depth = parse_int_field(fields[0])
    alt_depth = parse_int_field(fields[1])
    if ref_depth is None or alt_depth is None:
        return None
    return ref_depth, alt_depth


def parse_dosage(gt: str) -> Optional[int]:
    if gt in {"", ".", "./.", ".|."}:
        return None
    alleles = gt.replace("|", "/").split("/")
    if len(alleles) != 2 or any(allele not in {"0", "1"} for allele in alleles):
        return None
    return int(alleles[0]) + int(alleles[1])


def genotype_passes_filters(
    sample_field: str,
    format_keys: Sequence[str],
    min_genotype_depth: int,
    min_hom_allele_fraction: float,
    min_het_allele_depth: int,
) -> Tuple[bool, Optional[int]]:
    pieces = sample_field.split(":")
    values = {
        key: pieces[index] if index < len(pieces) else "."
        for index, key in enumerate(format_keys)
    }

    dosage = parse_dosage(values.get("GT", "."))
    if dosage is None:
        return False, None

    ad = parse_biallelic_ad(values.get("AD", "."))
    dp = parse_int_field(values.get("DP", "."))
    genotype_depth = sum(ad) if ad is not None else dp
    if genotype_depth is None or genotype_depth < min_genotype_depth:
        return False, None

    if ad is not None:
        ref_depth, alt_depth = ad
        total_ad = ref_depth + alt_depth
        if total_ad <= 0:
            return False, None
        if dosage in {0, 2} and min_hom_allele_fraction > 0:
            called_depth = ref_depth if dosage == 0 else alt_depth
            if called_depth / total_ad < min_hom_allele_fraction:
                return False, None
        elif dosage == 1 and min_het_allele_depth > 0:
            if min(ref_depth, alt_depth) < min_het_allele_depth:
                return False, None

    return True, dosage


# --------------------------------------------------------------------------
# Genotype-relationship categories
# --------------------------------------------------------------------------

CATEGORY_FIELDS = [
    "same_homozygous_ref",
    "same_homozygous_alt",
    "opposite_homozygous",
    "a_homozygous_b_heterozygous",
    "a_heterozygous_b_homozygous",
    "both_heterozygous",
    "not_callable",
]


def classify_pair(dosage_a: Optional[int], dosage_b: Optional[int]) -> str:
    if dosage_a is None or dosage_b is None:
        return "not_callable"
    if dosage_a == dosage_b:
        if dosage_a == 0:
            return "same_homozygous_ref"
        if dosage_a == 2:
            return "same_homozygous_alt"
        return "both_heterozygous"
    if dosage_a in {0, 2} and dosage_b in {0, 2}:
        return "opposite_homozygous"
    if dosage_a in {0, 2} and dosage_b == 1:
        return "a_homozygous_b_heterozygous"
    return "a_heterozygous_b_homozygous"


# --------------------------------------------------------------------------
# Core extraction: stream a biallelic-SNP VCF region, evaluate one pair
# --------------------------------------------------------------------------

@dataclass
class SiteCall:
    pos1: int
    dosage_a: Optional[int]
    dosage_b: Optional[int]
    class_a: str
    class_b: str


def extract_pair_calls(
    vcf: Path,
    region: str,
    sample_a: str,
    sample_b: str,
    coverage_masks: Optional[Dict[str, SampleCoverageClasses]],
    min_genotype_depth: int,
    min_hom_allele_fraction: float,
    min_het_allele_depth: int,
    bcftools: str,
) -> List[SiteCall]:
    result = run_checked(
        [
            bcftools, "view",
            "-s", f"{sample_a},{sample_b}",
            "-r", region,
            "-v", "snps",
            "-m2", "-M2",
            str(vcf),
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    calls: List[SiteCall] = []
    header_samples: List[str] = []
    for line in result.stdout.splitlines():
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            header_samples = line.rstrip("\n").split("\t")[9:]
            missing = {sample_a, sample_b} - set(header_samples)
            if missing:
                raise ValueError(
                    "Requested samples missing from VCF: " + ", ".join(sorted(missing))
                )
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) < 10:
            continue
        pos1 = int(fields[1])
        format_keys = fields[8].split(":")
        if "GT" not in format_keys:
            continue

        col_a = 9 + header_samples.index(sample_a)
        col_b = 9 + header_samples.index(sample_b)

        dosages: Dict[str, Optional[int]] = {}
        classes: Dict[str, str] = {}
        for sample, column in ((sample_a, col_a), (sample_b, col_b)):
            if coverage_masks is not None:
                mask = coverage_masks[sample]
                classes[sample] = mask.class_of(pos1)
                covered_and_accepted = mask.passes(pos1)
            else:
                classes[sample] = "not_tracked"
                covered_and_accepted = True

            if not covered_and_accepted:
                dosages[sample] = None
                continue
            passes, dosage = genotype_passes_filters(
                fields[column], format_keys,
                min_genotype_depth, min_hom_allele_fraction, min_het_allele_depth,
            )
            dosages[sample] = dosage if passes else None

        calls.append(
            SiteCall(
                pos1=pos1,
                dosage_a=dosages[sample_a],
                dosage_b=dosages[sample_b],
                class_a=classes[sample_a],
                class_b=classes[sample_b],
            )
        )

    return calls


# --------------------------------------------------------------------------
# Tallying and output
# --------------------------------------------------------------------------

def tally_region(
    calls: Sequence[SiteCall],
    intervals: Sequence[Interval],
    matched_class_only: bool,
) -> Dict[str, int]:
    counts: Dict[str, int] = defaultdict(int)
    for call in calls:
        if not position_in_intervals(call.pos1, intervals):
            continue
        if matched_class_only and call.class_a != call.class_b:
            continue
        counts[classify_pair(call.dosage_a, call.dosage_b)] += 1
    return counts


def tally_region_by_class_pair(
    calls: Sequence[SiteCall],
    intervals: Sequence[Interval],
) -> Dict[Tuple[str, str], Dict[str, int]]:
    """Class-pair key is a sorted tuple, e.g. ('soft','strict') so that
    (strict,soft) and (soft,strict) are not double-counted separately."""
    by_class: Dict[Tuple[str, str], Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for call in calls:
        if not position_in_intervals(call.pos1, intervals):
            continue
        key = tuple(sorted((call.class_a, call.class_b)))
        by_class[key][classify_pair(call.dosage_a, call.dosage_b)] += 1
    return by_class


def write_site_level_tsv(
    calls: Sequence[SiteCall],
    regions: Dict[str, Sequence[Interval]],
    chrom: str,
    sample_a: str,
    sample_b: str,
    path: Path,
) -> None:
    with gzip.open(path, "wt") as handle:
        region_names = list(regions.keys())
        handle.write(
            "chrom\tpos\t"
            f"{sample_a}_dosage\t{sample_b}_dosage\t"
            f"{sample_a}_class\t{sample_b}_class\tcategory\t"
            + "\t".join(f"in_{name}" for name in region_names)
            + "\n"
        )
        for call in calls:
            category = classify_pair(call.dosage_a, call.dosage_b)
            flags = [
                "1" if position_in_intervals(call.pos1, regions[name]) else "0"
                for name in region_names
            ]
            handle.write(
                f"{chrom}\t{call.pos1}\t"
                f"{call.dosage_a if call.dosage_a is not None else 'NA'}\t"
                f"{call.dosage_b if call.dosage_b is not None else 'NA'}\t"
                f"{call.class_a}\t{call.class_b}\t{category}\t"
                + "\t".join(flags)
                + "\n"
            )


def summarize_counts(counts: Dict[str, int]) -> Dict[str, float]:
    jointly_callable = sum(
        counts.get(field, 0) for field in CATEGORY_FIELDS if field != "not_callable"
    )
    same_homozygous = counts.get("same_homozygous_ref", 0) + counts.get("same_homozygous_alt", 0)
    opposite_homozygous = counts.get("opposite_homozygous", 0)
    jointly_homozygous = same_homozygous + opposite_homozygous

    def safe_div(numerator: int, denominator: int) -> float:
        return numerator / denominator if denominator else float("nan")

    return {
        "jointly_callable": jointly_callable,
        "jointly_homozygous": jointly_homozygous,
        "fraction_same_genotype": safe_div(
            same_homozygous + counts.get("both_heterozygous", 0), jointly_callable
        ),
        "fraction_same_homozygous_of_jointly_homozygous": safe_div(
            same_homozygous, jointly_homozygous
        ),
        "fraction_opposite_homozygous_of_jointly_homozygous": safe_div(
            opposite_homozygous, jointly_homozygous
        ),
    }


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Pairwise genotype-category comparison with explicit per-sample "
            "coverage-class tracking (strict/soft/etc.) and optional "
            "matched-class restriction."
        )
    )
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--region", required=True,
                         help="CHROM or CHROM:START-END (1-based inclusive).")
    parser.add_argument("--loh-track", required=True, type=Path)
    parser.add_argument("--carrier", required=True,
                         help="Comma-separated carrier ID(s), e.g. 115,12174.")
    parser.add_argument("--carrier-delimiter", default=",")
    parser.add_argument("--pair", action="append", required=True, dest="pairs",
                         metavar="SAMPLE_A:SAMPLE_B")
    parser.add_argument("--window-class-dir", type=Path,
                         help="Directory with per-sample coverage BEDs "
                              "(4-column: chrom, start, end, class).")
    parser.add_argument("--window-class-pattern",
                         default="{sample}.window_classes_1kb.bed")
    parser.add_argument("--coverage-classes", default="strict,soft",
                         help="Classes accepted for pass/fail filtering "
                              "[strict,soft]. All classes present in the BED "
                              "are still tracked and reported regardless.")
    parser.add_argument("--matched-class-only", action="store_true",
                         help="Restrict the headline summary.tsv tally to "
                              "sites where both samples share the same "
                              "coverage class (e.g. both strict, or both "
                              "soft). The class-pair-stratified table is "
                              "always written regardless of this flag.")
    parser.add_argument("--ignore-coverage-mask", action="store_true")
    parser.add_argument("--min-genotype-depth", type=int, default=10)
    parser.add_argument("--min-hom-allele-fraction", type=float, default=0.90)
    parser.add_argument("--min-het-allele-depth", type=int, default=2)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--output-prefix", required=True, type=Path)
    parser.add_argument("--write-site-level", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    if shutil.which(args.bcftools) is None:
        raise SystemExit(f"bcftools not found: {args.bcftools}")
    if not args.vcf.exists():
        raise SystemExit(f"VCF not found: {args.vcf}")
    if not args.loh_track.exists():
        raise SystemExit(f"LOH events table not found: {args.loh_track}")
    if not 0 <= args.min_hom_allele_fraction <= 1:
        raise SystemExit("--min-hom-allele-fraction must be between 0 and 1")
    if args.matched_class_only and args.ignore_coverage_mask:
        raise SystemExit("--matched-class-only requires coverage classification "
                          "(cannot be combined with --ignore-coverage-mask)")

    scan_region = args.region
    chrom = scan_region.split(":", 1)[0]

    carriers = [c.strip() for c in args.carrier.split(",") if c.strip()]
    if not carriers:
        raise SystemExit("--carrier must list at least one carrier ID")

    print(f"Building region sets from {args.loh_track} for chrom={chrom} ...")
    regions = load_carrier_regions(args.loh_track, chrom, carriers, args.carrier_delimiter)

    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    for name, intervals in regions.items():
        write_bed(intervals, chrom, Path(f"{args.output_prefix}.{name}.bed"))

    pairs: List[Tuple[str, str]] = []
    for raw in args.pairs:
        if ":" not in raw:
            raise SystemExit(f"--pair must be SAMPLE_A:SAMPLE_B, got {raw!r}")
        sample_a, sample_b = raw.split(":", 1)
        pairs.append((sample_a, sample_b))

    coverage_masks: Optional[Dict[str, SampleCoverageClasses]] = None
    if not args.ignore_coverage_mask:
        if args.window_class_dir is None:
            raise SystemExit(
                "--window-class-dir is required unless --ignore-coverage-mask is used"
            )
        accepted_classes = {
            value.strip().lower()
            for value in args.coverage_classes.split(",")
            if value.strip()
        }
        all_samples = sorted({s for pair in pairs for s in pair})
        coverage_masks = load_coverage_masks(
            all_samples, args.window_class_dir, args.window_class_pattern,
            chrom, accepted_classes,
        )

    summary_rows: List[dict] = []
    class_pair_rows: List[dict] = []

    for sample_a, sample_b in pairs:
        print(f"\n=== Pair: {sample_a} vs {sample_b} ===")
        calls = extract_pair_calls(
            vcf=args.vcf, region=scan_region,
            sample_a=sample_a, sample_b=sample_b,
            coverage_masks=coverage_masks,
            min_genotype_depth=args.min_genotype_depth,
            min_hom_allele_fraction=args.min_hom_allele_fraction,
            min_het_allele_depth=args.min_het_allele_depth,
            bcftools=args.bcftools,
        )
        print(f"  Ascertained biallelic SNP records in region: {len(calls):,}")

        for region_name, intervals in regions.items():
            counts = tally_region(calls, intervals, args.matched_class_only)
            derived = summarize_counts(counts)
            row = {
                "sample_a": sample_a,
                "sample_b": sample_b,
                "region": region_name,
                "region_bp": sum(e - s for s, e in intervals),
                "matched_class_only": args.matched_class_only,
                **{field: counts.get(field, 0) for field in CATEGORY_FIELDS},
                **derived,
            }
            summary_rows.append(row)
            print(
                f"  [{region_name}] jointly_callable={derived['jointly_callable']:,} "
                f"same_hom={counts.get('same_homozygous_ref', 0) + counts.get('same_homozygous_alt', 0):,} "
                f"opposite_hom={counts.get('opposite_homozygous', 0):,} "
                f"opposite_frac_of_hom={derived['fraction_opposite_homozygous_of_jointly_homozygous']:.4f}"
            )

            by_class = tally_region_by_class_pair(calls, intervals)
            for class_pair, class_counts in by_class.items():
                class_derived = summarize_counts(class_counts)
                class_pair_rows.append(
                    {
                        "sample_a": sample_a,
                        "sample_b": sample_b,
                        "region": region_name,
                        "class_pair": "/".join(class_pair),
                        **{field: class_counts.get(field, 0) for field in CATEGORY_FIELDS},
                        **class_derived,
                    }
                )

        if args.write_site_level:
            site_path = Path(f"{args.output_prefix}.{sample_a}_vs_{sample_b}.sites.tsv.gz")
            write_site_level_tsv(calls, regions, chrom, sample_a, sample_b, site_path)
            print(f"  Wrote: {site_path}")

    field_order = (
        ["sample_a", "sample_b", "region", "region_bp", "matched_class_only"]
        + CATEGORY_FIELDS
        + [
            "jointly_callable", "jointly_homozygous", "fraction_same_genotype",
            "fraction_same_homozygous_of_jointly_homozygous",
            "fraction_opposite_homozygous_of_jointly_homozygous",
        ]
    )
    summary_path = Path(f"{args.output_prefix}.summary.tsv")
    with summary_path.open("w") as handle:
        handle.write("\t".join(field_order) + "\n")
        for row in summary_rows:
            handle.write(
                "\t".join(
                    f"{row[field]:.8f}" if isinstance(row[field], float) else str(row[field])
                    for field in field_order
                )
                + "\n"
            )
    print(f"\nWrote: {summary_path}")

    class_field_order = (
        ["sample_a", "sample_b", "region", "class_pair"]
        + CATEGORY_FIELDS
        + [
            "jointly_callable", "jointly_homozygous", "fraction_same_genotype",
            "fraction_same_homozygous_of_jointly_homozygous",
            "fraction_opposite_homozygous_of_jointly_homozygous",
        ]
    )
    class_pair_path = Path(f"{args.output_prefix}.summary_by_class_pair.tsv")
    with class_pair_path.open("w") as handle:
        handle.write("\t".join(class_field_order) + "\n")
        for row in class_pair_rows:
            handle.write(
                "\t".join(
                    f"{row[field]:.8f}" if isinstance(row[field], float) else str(row[field])
                    for field in class_field_order
                )
                + "\n"
            )
    print(f"Wrote: {class_pair_path}")


if __name__ == "__main__":
    main()
