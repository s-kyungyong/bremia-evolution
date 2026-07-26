import argparse
import array
import gzip
import itertools
import math
import os
import re
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

BinKey = Tuple[str, int, int]
CLASS_HARD = np.uint8(0)
CLASS_SOFT = np.uint8(1)
CLASS_STRICT = np.uint8(2)
CLASS_TO_CODE = {"hard": CLASS_HARD, "soft": CLASS_SOFT, "strict": CLASS_STRICT}
CODE_TO_CLASS = {int(CLASS_HARD): "hard", int(CLASS_SOFT): "soft", int(CLASS_STRICT): "strict"}
def safe_name(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text))

def format_float(value, digits: int = 6) -> str:
    if value is None:
        return "NA"
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return "NA"
    if not math.isfinite(numeric):
        return "NA"
    return f"{numeric:.{digits}f}"

def parse_ad(text: str) -> Tuple[int, int]:
    if text in {"", ".", "./."}:
        return -1, -1
    fields = text.split(",")
    if len(fields) != 2:
        return -1, -1
    try:
        ref_depth = int(fields[0])
        alt_depth = int(fields[1])
    except ValueError:
        return -1, -1
    if ref_depth < 0 or alt_depth < 0:
        return -1, -1
    return ref_depth, alt_depth

def read_metadata(
    path: Path,
    sample_column: str,
    lineage_column: str,
    excluded_labels: Sequence[str],
) -> List[dict]:
    with open(path, "r") as handle:
        header_line = handle.readline()
        if not header_line:
            raise ValueError(f"Metadata is empty: {path}")

        header = header_line.rstrip("\n").split("\t")
        try:
            sample_index = header.index(sample_column)
            lineage_index = header.index(lineage_column)
        except ValueError as exc:
            raise ValueError(
                f"Metadata must contain {sample_column!r} and "
                f"{lineage_column!r}. Found: {header}"
            ) from exc

        excluded = {value.strip().lower() for value in excluded_labels}
        rows = []
        seen = set()

        for line_number, line in enumerate(handle, start=2):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if max(sample_index, lineage_index) >= len(fields):
                continue

            sample = fields[sample_index].strip()
            lineage = fields[lineage_index].strip()

            if not sample or not lineage:
                continue
            if lineage.lower() in excluded:
                continue
            if sample in seen:
                raise ValueError(
                    f"Sample {sample!r} occurs more than once in metadata"
                )

            seen.add(sample)
            rows.append({"sample": sample, "lineage": lineage})

    return rows

def get_vcf_samples(vcf: Path, bcftools: str) -> List[str]:
    result = subprocess.run(
        [bcftools, "query", "-l", str(vcf)],
        text=True,
        capture_output=True,
        check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(
            "Could not read VCF sample names:\n" + result.stderr
        )
    return [line.strip() for line in result.stdout.splitlines() if line.strip()]

def read_window_classes(
    path: Path,
    atomic_window_bp: int,
) -> Dict[BinKey, dict]:
    bins = {}

    with open(path, "r") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                raise ValueError(
                    f"{path}:{line_number}: expected at least 8 columns"
                )

            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            label = fields[3].lower()

            if label not in CLASS_TO_CODE:
                raise ValueError(
                    f"{path}:{line_number}: unknown class {label!r}"
                )
            if end - start != atomic_window_bp:
                continue

            key = (chrom, start, end)
            bins[key] = {
                "class_code": CLASS_TO_CODE[label],
                "normalized_depth": float(fields[5]),
                "fraction_10x": float(fields[7]),
            }

    if not bins:
        raise ValueError(f"No full atomic windows found in {path}")

    return bins

def build_common_bin_matrices(
    samples: Sequence[str],
    class_cache: Dict[str, Dict[BinKey, dict]],
):
    common_keys = None

    for sample in samples:
        keys = set(class_cache[sample])
        common_keys = keys if common_keys is None else common_keys.intersection(keys)

    if not common_keys:
        raise ValueError("No common full coverage bins among lineage samples")

    bin_keys = sorted(common_keys)
    n_bins = len(bin_keys)
    n_samples = len(samples)

    class_matrix = np.empty((n_bins, n_samples), dtype=np.uint8)
    normalized_depth = np.empty((n_bins, n_samples), dtype=np.float32)
    fraction_10x = np.empty((n_bins, n_samples), dtype=np.float32)

    for sample_index, sample in enumerate(samples):
        sample_bins = class_cache[sample]
        for bin_index, key in enumerate(bin_keys):
            row = sample_bins[key]
            class_matrix[bin_index, sample_index] = row["class_code"]
            normalized_depth[bin_index, sample_index] = row["normalized_depth"]
            fraction_10x[bin_index, sample_index] = row["fraction_10x"]

    key_to_index = {key: index for index, key in enumerate(bin_keys)}

    by_chrom = defaultdict(list)
    for index, (chrom, start, end) in enumerate(bin_keys):
        by_chrom[chrom].append(index)

    for chrom in by_chrom:
        by_chrom[chrom].sort(key=lambda index: bin_keys[index][1])

    return (
        bin_keys,
        key_to_index,
        by_chrom,
        class_matrix,
        normalized_depth,
        fraction_10x,
    )

def cache_is_compatible(
    cache_path: Path,
    samples: Sequence[str],
    vcf: Path,
    include_expression: Optional[str],
    keep_lineage_monomorphic_sites: bool,
) -> bool:
    if not cache_path.exists():
        return False

    try:
        with np.load(cache_path, allow_pickle=False) as data:
            cached_samples = [str(value) for value in data["samples"]]
            cached_vcf = str(data["source_vcf"][0])
            cached_mtime = float(data["source_vcf_mtime"][0])
            cached_expression = str(data["bcftools_include_expression"][0])
            cached_keep_monomorphic = bool(
                int(data["keep_lineage_monomorphic_sites"][0])
            )
    except Exception:
        return False

    try:
        current_mtime = vcf.stat().st_mtime
    except OSError:
        return False

    return (
        cached_samples == list(samples)
        and cached_vcf == str(vcf.resolve())
        and abs(cached_mtime - current_mtime) < 1e-6
        and cached_expression == (include_expression or "")
        and cached_keep_monomorphic == keep_lineage_monomorphic_sites
    )

def extract_lineage_ad_cache(
    lineage: str,
    samples: Sequence[str],
    vcf: Path,
    bcftools: str,
    bcftools_threads: int,
    cache_path: Optional[Path],
    include_expression: Optional[str],
    keep_lineage_monomorphic_sites: bool,
):
    print(
        f"  Extracting biallelic SNP AD once for {len(samples)} samples..."
    )

    subset_command = [
        bcftools,
        "view",
        "--threads",
        str(bcftools_threads),
        "-s",
        ",".join(samples),
        "-a",
        str(vcf),
        "-Ou",
    ]
    if include_expression:
        subset_command[2:2] = ["-i", include_expression]

    variant_command = [
        bcftools,
        "view",
        "--threads",
        str(bcftools_threads),
        "-m2",
        "-M2",
        "-v",
        "snps",
    ]
    if not keep_lineage_monomorphic_sites:
        variant_command.extend(["-c", "1:nref"])
    variant_command.append("-Ou")

    query_command = [
        bcftools,
        "query",
        "-f",
        r"%CHROM\t%POS[\t%AD]\n",
    ]

    subset_process = subprocess.Popen(
        subset_command,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    variant_process = subprocess.Popen(
        variant_command,
        stdin=subset_process.stdout,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    if subset_process.stdout is not None:
        subset_process.stdout.close()

    query_process = subprocess.Popen(
        query_command,
        stdin=variant_process.stdout,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1024 * 1024,
    )
    if variant_process.stdout is not None:
        variant_process.stdout.close()

    chrom_to_code = {}
    chrom_names = []
    chrom_codes = array.array("I")
    positions = array.array("I")
    ref_lists = [array.array("i") for _ in samples]
    alt_lists = [array.array("i") for _ in samples]

    try:
        assert query_process.stdout is not None

        for line_number, line in enumerate(query_process.stdout, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 2 + len(samples):
                raise ValueError(
                    f"Unexpected bcftools query column count at line "
                    f"{line_number}: expected {2 + len(samples)}, "
                    f"observed {len(fields)}"
                )

            chrom = fields[0]
            if chrom not in chrom_to_code:
                chrom_to_code[chrom] = len(chrom_names)
                chrom_names.append(chrom)

            chrom_codes.append(chrom_to_code[chrom])
            positions.append(int(fields[1]))

            for sample_index, ad_text in enumerate(fields[2:]):
                ref_depth, alt_depth = parse_ad(ad_text)
                ref_lists[sample_index].append(ref_depth)
                alt_lists[sample_index].append(alt_depth)

        query_stderr = query_process.stderr.read() if query_process.stderr else ""
        query_returncode = query_process.wait()

        variant_stderr_bytes = (
            variant_process.stderr.read()
            if variant_process.stderr
            else b""
        )
        variant_returncode = variant_process.wait()
        variant_stderr = variant_stderr_bytes.decode(errors="replace")

        subset_stderr_bytes = (
            subset_process.stderr.read()
            if subset_process.stderr
            else b""
        )
        subset_returncode = subset_process.wait()
        subset_stderr = subset_stderr_bytes.decode(errors="replace")

        if query_returncode != 0:
            raise RuntimeError(
                f"bcftools query failed for lineage {lineage}:\n"
                f"{query_stderr}"
            )
        if variant_returncode != 0:
            raise RuntimeError(
                f"bcftools variant filtering failed for lineage {lineage}:\n"
                f"{variant_stderr}"
            )
        if subset_returncode != 0:
            raise RuntimeError(
                f"bcftools sample subsetting failed for lineage {lineage}:\n"
                f"{subset_stderr}"
            )

    finally:
        if query_process.stdout is not None:
            query_process.stdout.close()

    n_sites = len(positions)
    if n_sites == 0:
        raise ValueError(
            f"No biallelic SNP records remained for lineage {lineage}. "
            "Check the VCF filter expression and sample names."
        )

    ref_ad = np.empty((n_sites, len(samples)), dtype=np.int32)
    alt_ad = np.empty((n_sites, len(samples)), dtype=np.int32)

    for sample_index in range(len(samples)):
        ref_ad[:, sample_index] = np.frombuffer(
            ref_lists[sample_index],
            dtype=np.int32,
        )
        alt_ad[:, sample_index] = np.frombuffer(
            alt_lists[sample_index],
            dtype=np.int32,
        )

    arrays = {
        "chrom_code": np.frombuffer(chrom_codes, dtype=np.uint32).copy(),
        "position": np.frombuffer(positions, dtype=np.uint32).copy(),
        "ref_ad": ref_ad,
        "alt_ad": alt_ad,
        "samples": np.asarray(samples, dtype=str),
        "chrom_names": np.asarray(chrom_names, dtype=str),
        "source_vcf": np.asarray([str(vcf.resolve())], dtype=str),
        "source_vcf_mtime": np.asarray([vcf.stat().st_mtime], dtype=np.float64),
        "bcftools_include_expression": np.asarray(
            [include_expression or ""],
            dtype=str,
        ),
        "keep_lineage_monomorphic_sites": np.asarray(
            [int(keep_lineage_monomorphic_sites)],
            dtype=np.uint8,
        ),
    }

    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(cache_path, **arrays)
        print(f"  Saved AD cache: {cache_path}")

    print(f"  Extracted {n_sites:,} biallelic SNP records")
    return arrays

def load_or_extract_lineage_ad(
    lineage: str,
    samples: Sequence[str],
    vcf: Path,
    bcftools: str,
    bcftools_threads: int,
    cache_path: Optional[Path],
    rebuild_cache: bool,
    include_expression: Optional[str],
    keep_lineage_monomorphic_sites: bool,
):
    if (
        cache_path is not None
        and not rebuild_cache
        and cache_is_compatible(
            cache_path,
            samples,
            vcf,
            include_expression,
            keep_lineage_monomorphic_sites,
        )
    ):
        print(f"  Loading AD cache: {cache_path}")
        with np.load(cache_path, allow_pickle=False) as data:
            return {key: data[key].copy() for key in data.files}

    return extract_lineage_ad_cache(
        lineage=lineage,
        samples=samples,
        vcf=vcf,
        bcftools=bcftools,
        bcftools_threads=bcftools_threads,
        cache_path=cache_path,
        include_expression=include_expression,
        keep_lineage_monomorphic_sites=(
            keep_lineage_monomorphic_sites
        ),
    )

def map_sites_to_common_bins(
    chrom_code: np.ndarray,
    position: np.ndarray,
    chrom_names: Sequence[str],
    key_to_index: Dict[BinKey, int],
    atomic_window_bp: int,
) -> np.ndarray:
    result = np.full(position.shape[0], -1, dtype=np.int32)

    start_maps = defaultdict(dict)
    for (chrom, start, end), index in key_to_index.items():
        start_maps[chrom][start] = index

    for code, chrom in enumerate(chrom_names):
        site_indices = np.flatnonzero(chrom_code == code)
        if site_indices.size == 0:
            continue

        starts = (
            ((position[site_indices].astype(np.int64) - 1)
             // atomic_window_bp)
            * atomic_window_bp
        )
        chrom_map = start_maps.get(str(chrom), {})
        result[site_indices] = np.fromiter(
            (chrom_map.get(int(start), -1) for start in starts),
            dtype=np.int32,
            count=site_indices.size,
        )

    return result

def make_pair_class_codes(
    class_a: np.ndarray,
    class_b: np.ndarray,
) -> np.ndarray:
    pair_class = np.zeros(class_a.shape[0], dtype=np.uint8)

    strict = (
        (class_a == CLASS_STRICT)
        & (class_b == CLASS_STRICT)
    )
    nonhard = (
        (class_a != CLASS_HARD)
        & (class_b != CLASS_HARD)
    )

    pair_class[nonhard] = CLASS_SOFT
    pair_class[strict] = CLASS_STRICT
    return pair_class

class GroupedPairValues:
    def __init__(
        self,
        bin_indices: np.ndarray,
        raw_values: np.ndarray,
        z_values: np.ndarray,
        delta_mab_values: np.ndarray,
        mab_a_values: np.ndarray,
        mab_b_values: np.ndarray,
    ):
        if bin_indices.size == 0:
            self.raw = np.empty(0, dtype=np.float32)
            self.z = np.empty(0, dtype=np.float32)
            self.delta_mab = np.empty(0, dtype=np.float32)
            self.mab_a = np.empty(0, dtype=np.float32)
            self.mab_b = np.empty(0, dtype=np.float32)
            self.offsets = {}
            return

        order = np.argsort(bin_indices, kind="stable")
        sorted_bins = bin_indices[order]

        self.raw = raw_values[order].astype(np.float32, copy=False)
        self.z = z_values[order].astype(np.float32, copy=False)
        self.delta_mab = delta_mab_values[order].astype(
            np.float32,
            copy=False,
        )
        self.mab_a = mab_a_values[order].astype(np.float32, copy=False)
        self.mab_b = mab_b_values[order].astype(np.float32, copy=False)

        unique_bins, starts, counts = np.unique(
            sorted_bins,
            return_index=True,
            return_counts=True,
        )
        self.offsets = {
            int(bin_index): (int(start), int(start + count))
            for bin_index, start, count
            in zip(unique_bins, starts, counts)
        }

    @staticmethod
    def _empty():
        empty = np.empty(0, dtype=np.float32)
        return empty, empty, empty, empty, empty

    def for_bin(self, bin_index: int):
        offset = self.offsets.get(int(bin_index))
        if offset is None:
            return self._empty()

        start, end = offset
        return (
            self.raw[start:end],
            self.z[start:end],
            self.delta_mab[start:end],
            self.mab_a[start:end],
            self.mab_b[start:end],
        )

    def for_bins(self, bin_indices: Iterable[int]):
        raw_parts = []
        z_parts = []
        delta_mab_parts = []
        mab_a_parts = []
        mab_b_parts = []

        for bin_index in bin_indices:
            offset = self.offsets.get(int(bin_index))
            if offset is None:
                continue

            start, end = offset
            raw_parts.append(self.raw[start:end])
            z_parts.append(self.z[start:end])
            delta_mab_parts.append(self.delta_mab[start:end])
            mab_a_parts.append(self.mab_a[start:end])
            mab_b_parts.append(self.mab_b[start:end])

        if not raw_parts:
            return self._empty()

        if len(raw_parts) == 1:
            return (
                raw_parts[0],
                z_parts[0],
                delta_mab_parts[0],
                mab_a_parts[0],
                mab_b_parts[0],
            )

        return (
            np.concatenate(raw_parts),
            np.concatenate(z_parts),
            np.concatenate(delta_mab_parts),
            np.concatenate(mab_a_parts),
            np.concatenate(mab_b_parts),
        )

def compute_pair_site_data(
    sample_index_a: int,
    sample_index_b: int,
    ref_ad: np.ndarray,
    alt_ad: np.ndarray,
    site_bin_index: np.ndarray,
    pair_class_by_bin: np.ndarray,
    n_bins: int,
    min_depth: int,
    max_depth: Optional[int],
    min_pooled_allele_depth: int,
    min_pooled_minor_fraction: float,
):
    valid_bin = site_bin_index >= 0

    site_class = np.zeros(site_bin_index.shape[0], dtype=np.uint8)
    site_class[valid_bin] = pair_class_by_bin[
        site_bin_index[valid_bin]
    ]

    nonhard = valid_bin & (site_class != CLASS_HARD)
    strict_site = valid_bin & (site_class == CLASS_STRICT)

    ref_a = ref_ad[:, sample_index_a].astype(np.float64, copy=False)
    alt_a = alt_ad[:, sample_index_a].astype(np.float64, copy=False)
    ref_b = ref_ad[:, sample_index_b].astype(np.float64, copy=False)
    alt_b = alt_ad[:, sample_index_b].astype(np.float64, copy=False)

    depth_a = ref_a + alt_a
    depth_b = ref_b + alt_b

    callable_mask = (
        nonhard
        & (ref_a >= 0)
        & (alt_a >= 0)
        & (ref_b >= 0)
        & (alt_b >= 0)
        & (depth_a >= min_depth)
        & (depth_b >= min_depth)
    )
    if max_depth is not None:
        callable_mask &= (depth_a <= max_depth) & (depth_b <= max_depth)

    pooled_ref = ref_a + ref_b
    pooled_alt = alt_a + alt_b
    pooled_total = pooled_ref + pooled_alt

    informative = (
        callable_mask
        & (pooled_ref >= min_pooled_allele_depth)
        & (pooled_alt >= min_pooled_allele_depth)
        & (pooled_total > 0)
    )

    pooled_alt_fraction = np.zeros_like(pooled_total, dtype=np.float64)
    positive_total = pooled_total > 0
    pooled_alt_fraction[positive_total] = (
        pooled_alt[positive_total] / pooled_total[positive_total]
    )
    pooled_minor_fraction = np.minimum(
        pooled_alt_fraction,
        1.0 - pooled_alt_fraction,
    )
    informative &= pooled_minor_fraction >= min_pooled_minor_fraction

    informative_indices = np.flatnonzero(informative)
    info_bins = site_bin_index[informative_indices]

    ab_a = alt_a[informative_indices] / depth_a[informative_indices]
    ab_b = alt_b[informative_indices] / depth_b[informative_indices]
    delta = ab_b - ab_a
    raw = np.abs(delta)
    mab_a = np.minimum(ab_a, 1.0 - ab_a)
    mab_b = np.minimum(ab_b, 1.0 - ab_b)
    delta_mab = mab_b - mab_a

    pooled_p = pooled_alt_fraction[informative_indices]
    standard_error = np.sqrt(
        pooled_p
        * (1.0 - pooled_p)
        * (
            1.0 / depth_a[informative_indices]
            + 1.0 / depth_b[informative_indices]
        )
    )
    z = np.divide(
        raw,
        standard_error,
        out=np.zeros_like(raw),
        where=standard_error > 0,
    )

    n_vcf_sites = np.bincount(
        site_bin_index[nonhard],
        minlength=n_bins,
    ).astype(np.int32)
    n_callable_sites = np.bincount(
        site_bin_index[callable_mask],
        minlength=n_bins,
    ).astype(np.int32)
    n_informative_sites = np.bincount(
        info_bins,
        minlength=n_bins,
    ).astype(np.int32)

    grouped = GroupedPairValues(
        info_bins,
        raw,
        z,
        delta_mab,
        mab_a,
        mab_b,
    )

    return {
        "grouped": grouped,
        "informative_indices": informative_indices,
        "raw": raw,
        "z": z,
        "delta": delta,
        "mab_a": mab_a,
        "mab_b": mab_b,
        "delta_mab": delta_mab,
        "depth_a": depth_a[informative_indices].astype(np.int32),
        "depth_b": depth_b[informative_indices].astype(np.int32),
        "info_bins": info_bins,
        "strict_info_mask": (
            pair_class_by_bin[info_bins] == CLASS_STRICT
        ),
        "n_vcf_sites": n_vcf_sites,
        "n_callable_sites": n_callable_sites,
        "n_informative_sites": n_informative_sites,
    }

def parse_pair_filter(values: Optional[Sequence[str]]) -> Optional[set]:
    if not values:
        return None

    result = set()
    for text in values:
        fields = [value.strip() for value in text.split(",")]
        if len(fields) != 2 or not all(fields):
            raise ValueError(
                f"Invalid --pair {text!r}; expected SAMPLE_A,SAMPLE_B"
            )
        result.add(tuple(sorted(fields)))

    return result

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Discover permissive directional regional allele-balance shifts directly from a VCF."
    )
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--sample-column", default="Identifier")
    parser.add_argument("--lineage-column", default="Lineage")
    parser.add_argument("--exclude-lineage-label", action="append", default=["singleton"])
    parser.add_argument("--lineage", action="append", default=None)
    parser.add_argument("--pair", action="append", default=None, metavar="SAMPLE_A,SAMPLE_B")
    parser.add_argument("--window-class-dir", required=True)
    parser.add_argument("--window-class-pattern", default="{sample}.window_classes_1kb.bed")
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--bcftools-threads", type=int, default=2)
    parser.add_argument("--cache-dir", default=None)
    parser.add_argument("--rebuild-cache", action="store_true")
    parser.add_argument("--no-cache", action="store_true")
    parser.add_argument("--bcftools-include-expression", default=None)
    parser.add_argument("--keep-lineage-monomorphic-sites", action="store_true")

    parser.add_argument("--atomic-window-bp", type=int, default=1000)
    parser.add_argument("--summary-bin-bp", type=int, default=3000)
    parser.add_argument("--min-depth", type=int, default=15)
    parser.add_argument("--max-depth", type=int, default=None)
    parser.add_argument("--min-pooled-allele-depth", type=int, default=3)
    parser.add_argument("--min-pooled-minor-fraction", type=float, default=0.05)

    parser.add_argument("--min-informative-sites", type=int, default=10)
    parser.add_argument("--seed-min-abs-median-dmab", type=float, default=0.10)
    parser.add_argument("--seed-min-directional-consistency", type=float, default=0.75)
    parser.add_argument("--soft-min-abs-median-dmab", type=float, default=0.08)
    parser.add_argument("--soft-min-directional-consistency", type=float, default=0.65)
    parser.add_argument("--copy-neutral-lower", type=float, default=0.70)
    parser.add_argument("--copy-neutral-upper", type=float, default=1.30)
    parser.add_argument("--max-track-gap-bp", type=int, default=10000)
    parser.add_argument("--max-hard-run-bp", type=int, default=2000)
    parser.add_argument("--min-track-evidence-bp", type=int, default=3000)
    parser.add_argument("--min-track-strict-bins", type=int, default=1)

    args = parser.parse_args()
    if args.atomic_window_bp < 1 or args.summary_bin_bp < args.atomic_window_bp:
        parser.error("Window sizes must be positive and summary-bin-bp must be >= atomic-window-bp")
    if args.summary_bin_bp % args.atomic_window_bp != 0:
        parser.error("--summary-bin-bp must be an integer multiple of --atomic-window-bp")
    if args.min_informative_sites < 1:
        parser.error("--min-informative-sites must be positive")
    if not 0 < args.copy_neutral_lower < args.copy_neutral_upper:
        parser.error("Require 0 < copy-neutral-lower < copy-neutral-upper")
    return args


def weighted_median(values: np.ndarray, weights: Optional[np.ndarray] = None) -> float:
    """Return the median, optionally weighted by nonnegative weights.

    Weights of 1 for every element reproduce plain np.median exactly,
    including its convention of averaging the two middle values when the
    total weight lands exactly on the boundary between them (e.g. an even
    element count with equal weights). Without that boundary handling, a
    uniform-weight call would silently disagree with the unweighted call on
    ties -- it previously did (returning the lower of the two middle values
    instead of their average), which is why aggregate_pair_bins's per-bin
    median_delta_mab (unweighted) and classify_and_merge's per-track
    weighted_median_delta_mab (weighted) could report inconsistent
    conventions on the exact same kind of tie.
    """
    values = np.asarray(values, dtype=float)
    valid = np.isfinite(values)

    if weights is None:
        weights = np.ones_like(values)
    else:
        weights = np.asarray(weights, dtype=float)
        if values.shape != weights.shape:
            raise ValueError("values and weights must have the same shape")

    valid &= np.isfinite(weights) & (weights > 0)
    values = values[valid]
    weights = weights[valid]
    if values.size == 0:
        return math.nan

    order = np.argsort(values, kind="stable")
    values = values[order]
    weights = weights[order]
    cumulative = np.cumsum(weights)
    total = float(cumulative[-1])
    half = 0.5 * total

    index = int(np.searchsorted(cumulative, half, side="left"))
    index = min(index, values.size - 1)

    at_boundary = abs(cumulative[index] - half) <= 1e-9 * max(1.0, total)
    if at_boundary and index + 1 < values.size:
        return float((values[index] + values[index + 1]) / 2.0)
    return float(values[index])


def directional_consistency(delta_mab: np.ndarray) -> float:
    if delta_mab.size == 0:
        return math.nan
    nonzero = delta_mab[np.isfinite(delta_mab) & (delta_mab != 0)]
    if nonzero.size == 0:
        return 0.5
    positive = float(np.mean(nonzero > 0))
    return max(positive, 1.0 - positive)


def aggregate_pair_bins(
    lineage: str,
    sample_a: str,
    sample_b: str,
    bin_keys: List[BinKey],
    by_chrom: Dict[str, List[int]],
    pair_class: np.ndarray,
    class_a: np.ndarray,
    class_b: np.ndarray,
    normalized_depth_a: np.ndarray,
    normalized_depth_b: np.ndarray,
    fraction_10x_a: np.ndarray,
    fraction_10x_b: np.ndarray,
    pair_data: dict,
    summary_bin_bp: int,
    atomic_window_bp: int,
) -> List[dict]:
    rows = []
    grouped = pair_data["grouped"]
    for chrom, indices in by_chrom.items():
        ordered = sorted(indices, key=lambda i: bin_keys[i][1])
        if not ordered:
            continue
        chrom_end = max(bin_keys[i][2] for i in ordered)
        chunks = {}
        for i in ordered:
            start = bin_keys[i][1]
            chunk_start = (start // summary_bin_bp) * summary_bin_bp
            chunks.setdefault(chunk_start, []).append(i)
        for chunk_start in sorted(chunks):
            chunk_members = chunks[chunk_start]
            chunk_end = min(chunk_start + summary_bin_bp, chrom_end)

            # Coverage completeness is a property of the whole summary
            # window, not of any one class-subset row: a window that's
            # split into e.g. a strict row and a soft row still has full
            # atomic coverage overall, it's just heterogeneous. Only flag a
            # window whose *total* atomic-bin count (summed across all
            # classes) falls short of what its width implies -- that means
            # some atomic sub-windows are missing entirely from the common
            # bin set (e.g. failed the "full atomic window" check in
            # read_window_classes for at least one sample), not just
            # classified differently.
            n_atomic_bins_total = len(chunk_members)
            n_atomic_bins_expected = (chunk_end - chunk_start) // atomic_window_bp
            atomic_coverage_complete = n_atomic_bins_total >= n_atomic_bins_expected

            # Do not mix strict, soft, and hard atomic bins in one statistic.
            # A fixed display interval may therefore have more than one row.
            for class_code in (CLASS_STRICT, CLASS_SOFT, CLASS_HARD):
                members = [
                    i for i in chunk_members
                    if pair_class[i] == class_code
                ]
                if not members:
                    continue

                pair_label = CODE_TO_CLASS[int(class_code)]
                raw, z, dmab, mab_a, mab_b = grouped.for_bins(members)
                n_sites = int(sum(
                    pair_data["n_informative_sites"][i]
                    for i in members
                ))

                rows.append({
                    "lineage": lineage,
                    "sample_a": sample_a,
                    "sample_b": sample_b,
                    "chrom": chrom,
                    "chromosome_end": chrom_end,
                    "bin_start": chunk_start,
                    "bin_end": chunk_end,
                    "pair_class": pair_label,
                    "coverage_class_a": CODE_TO_CLASS[int(np.min(class_a[members]))],
                    "coverage_class_b": CODE_TO_CLASS[int(np.min(class_b[members]))],
                    "n_atomic_bins": len(members),
                    "n_atomic_bins_expected": int(n_atomic_bins_expected),
                    "n_atomic_bins_window_total": n_atomic_bins_total,
                    "atomic_coverage_complete": atomic_coverage_complete,
                    "n_informative_sites": n_sites,
                    "median_delta_mab": weighted_median(dmab),
                    "abs_median_delta_mab": abs(weighted_median(dmab)) if dmab.size else math.nan,
                    "median_mab_a": weighted_median(mab_a),
                    "median_mab_b": weighted_median(mab_b),
                    "directional_consistency": directional_consistency(dmab),
                    "median_abs_delta_ab": float(np.median(raw)) if raw.size else math.nan,
                    "normalized_depth_a_mean": float(np.nanmean(normalized_depth_a[members])),
                    "normalized_depth_b_mean": float(np.nanmean(normalized_depth_b[members])),
                    "fraction_10x_a_mean": float(np.nanmean(fraction_10x_a[members])),
                    "fraction_10x_b_mean": float(np.nanmean(fraction_10x_b[members])),
                })
    return rows


def longest_hard_run_bp(rows: List[dict]) -> int:
    """Longest uninterrupted stretch of genomic bp with no usable evidence
    at all (pair_class == "hard" and nothing else).

    aggregate_pair_bins can emit more than one row at the same
    (bin_start, bin_end) when a summary window's atomic sub-bins split
    across classes (e.g. part hard, part soft) -- see the comment in
    aggregate_pair_bins. Scanning those rows independently by insertion
    order is wrong: a window that also has a co-located soft/strict row
    is NOT a no-evidence gap, but its separate "hard" row would still get
    counted as one, and (depending on row order) that redundant hard span
    can chain into an unrelated adjacent hard run and overstate the true
    gap length. Dedupe to one entry per genomic interval first, and only
    count an interval as "hard" if no non-hard row exists for it.
    """
    intervals: Dict[Tuple[int, int], bool] = {}
    for row in rows:
        key = (row["bin_start"], row["bin_end"])
        is_hard = row["pair_class"] == "hard"
        intervals[key] = intervals.get(key, True) and is_hard

    longest = current = 0
    previous_end = None
    for (start, end), is_hard_interval in sorted(intervals.items()):
        contiguous = previous_end is not None and start == previous_end
        if is_hard_interval:
            span = end - start
            current = current + span if contiguous else span
            longest = max(longest, current)
        else:
            current = 0
        previous_end = end
    return longest



def interval_union_bp(intervals: List[Tuple[int, int]]) -> int:
    intervals = [
        (int(start), int(end))
        for start, end in intervals
        if start is not None and end is not None and int(end) > int(start)
    ]
    if not intervals:
        return 0
    intervals.sort()
    total = 0
    cur_start, cur_end = intervals[0]
    for start, end in intervals[1:]:
        if start <= cur_end:
            cur_end = max(cur_end, end)
        else:
            total += cur_end - cur_start
            cur_start, cur_end = start, end
    total += cur_end - cur_start
    return total

def classify_and_merge(rows: List[dict], args: argparse.Namespace) -> Tuple[List[dict], List[dict]]:
    for row in rows:
        row["copy_neutral"] = (
            args.copy_neutral_lower <= row["normalized_depth_a_mean"] <= args.copy_neutral_upper
            and args.copy_neutral_lower <= row["normalized_depth_b_mean"] <= args.copy_neutral_upper
        )
        row["direction_sign"] = int(np.sign(row["median_delta_mab"])) if math.isfinite(row["median_delta_mab"]) else 0
        strict_seed = (
            row["pair_class"] == "strict" and row["copy_neutral"]
            and row["n_informative_sites"] >= args.min_informative_sites
            and row["abs_median_delta_mab"] >= args.seed_min_abs_median_dmab
            and row["directional_consistency"] >= args.seed_min_directional_consistency
        )
        soft_support = (
            row["pair_class"] == "soft" and row["copy_neutral"]
            and row["n_informative_sites"] >= args.min_informative_sites
            and row["abs_median_delta_mab"] >= args.soft_min_abs_median_dmab
            and row["directional_consistency"] >= args.soft_min_directional_consistency
        )
        row["stage1_status"] = "strict_seed" if strict_seed else "soft_support" if soft_support else "background"
        row["directional_track_id"] = ""

    tracks = []
    grouped = defaultdict(list)
    for i, row in enumerate(rows):
        grouped[(row["lineage"], row["sample_a"], row["sample_b"], row["chrom"])].append((i, row))

    for key, indexed in grouped.items():
        indexed.sort(key=lambda x: x[1]["bin_start"])
        evidence = [(i, r) for i, r in indexed if r["stage1_status"] in {"strict_seed", "soft_support"}]
        if not evidence:
            continue
        groups = [[evidence[0]]]
        for item in evidence[1:]:
            prev_i, prev = groups[-1][-1]
            i, row = item
            gap = row["bin_start"] - prev["bin_end"]
            gap_rows = [r for _, r in indexed if r["bin_start"] >= prev["bin_end"] and r["bin_end"] <= row["bin_start"]]
            can_merge = (
                prev["direction_sign"] != 0 and prev["direction_sign"] == row["direction_sign"]
                and gap <= args.max_track_gap_bp
                and longest_hard_run_bp(gap_rows) <= args.max_hard_run_bp
            )
            if can_merge:
                groups[-1].append(item)
            else:
                groups.append([item])

        kept = 0
        for group in groups:
            evidence_rows = [r for _, r in group]
            n_strict = sum(r["stage1_status"] == "strict_seed" for r in evidence_rows)
            evidence_bp = interval_union_bp([(r["bin_start"], r["bin_end"]) for r in evidence_rows])
            if n_strict < args.min_track_strict_bins or evidence_bp < args.min_track_evidence_bp:
                continue
            kept += 1
            lineage, sample_a, sample_b, chrom = key
            track_id = f"{lineage}__{sample_a}__vs__{sample_b}__{chrom}__DS{kept}"
            for i, _ in group:
                rows[i]["directional_track_id"] = track_id
            dmab = np.array(
                [r["median_delta_mab"] for r in evidence_rows],
                dtype=float,
            )
            site_weights = np.array(
                [r["n_informative_sites"] for r in evidence_rows],
                dtype=float,
            )
            consistency = np.array(
                [r["directional_consistency"] for r in evidence_rows],
                dtype=float,
            )

            track_median = weighted_median(dmab)
            weighted_track_median = weighted_median(dmab, site_weights)
            total_informative_sites = int(np.sum(site_weights))
            start = min(r["bin_start"] for r in evidence_rows)
            end = max(r["bin_end"] for r in evidence_rows)
            span_bp = end - start
            gap_bp = max(0, span_bp - evidence_bp)
            evidence_fraction = (
                evidence_bp / span_bp if span_bp > 0 else math.nan
            )

            tracks.append({
                "lineage": lineage,
                "sample_a": sample_a,
                "sample_b": sample_b,
                "chrom": chrom,
                "directional_track_id": track_id,
                "start": start,
                "end": end,
                "span_bp": span_bp,
                "evidence_bp": evidence_bp,
                "gap_bp": gap_bp,
                "evidence_fraction": evidence_fraction,
                "n_evidence_bins": len(evidence_rows),
                "n_strict_seed_bins": n_strict,
                "n_soft_support_bins": sum(
                    r["stage1_status"] == "soft_support"
                    for r in evidence_rows
                ),
                "total_informative_sites": total_informative_sites,
                "median_delta_mab": track_median,
                "abs_median_delta_mab": abs(track_median),
                "weighted_median_delta_mab": weighted_track_median,
                "abs_weighted_median_delta_mab": abs(weighted_track_median),
                "minimum_bin_directional_consistency": float(
                    np.nanmin(consistency)
                ),
                "median_directional_consistency": float(
                    np.nanmedian(consistency)
                ),
                "more_homozygous_sample": (
                    sample_b if weighted_track_median < 0 else sample_a
                ),
                "annotation": "Directional regional allele-balance shift",
            })
    return rows, tracks


def write_tsv(path: Path, rows: List[dict], compress: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    fields = list(rows[0].keys())
    opener = gzip.open if compress else open
    with opener(path, "wt", newline="") as handle:
        handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(format_float(row.get(f)) if isinstance(row.get(f), float) else str(row.get(f, "NA")) for f in fields) + "\n")


def main() -> None:
    args = parse_args()
    if shutil.which(args.bcftools) is None:
        raise FileNotFoundError(f"Could not find bcftools executable: {args.bcftools}")

    vcf = Path(args.vcf)
    metadata_path = Path(args.metadata)
    class_dir = Path(args.window_class_dir)
    output_prefix = Path(args.output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    cache_dir = Path(args.cache_dir) if args.cache_dir else Path(f"{output_prefix}.ad_cache")
    if not args.no_cache:
        cache_dir.mkdir(parents=True, exist_ok=True)

    metadata = read_metadata(metadata_path, args.sample_column, args.lineage_column, args.exclude_lineage_label)
    vcf_samples = get_vcf_samples(vcf, args.bcftools)
    vcf_sample_set = set(vcf_samples)
    requested_lineages = set(args.lineage) if args.lineage else None
    requested_pairs = parse_pair_filter(args.pair)

    groups = defaultdict(list)
    for row in metadata:
        if requested_lineages is not None and row["lineage"] not in requested_lineages:
            continue
        if row["sample"] not in vcf_sample_set:
            print(f"WARNING: sample absent from VCF and excluded: {row['sample']}")
            continue
        groups[row["lineage"]].append(row["sample"])

    all_bins = []
    for lineage in sorted(groups):
        lineage_set = set(groups[lineage])
        samples = [s for s in vcf_samples if s in lineage_set]
        if len(samples) < 2:
            print(f"Skipping {lineage}: fewer than two samples in VCF")
            continue
        pairs = [p for p in itertools.combinations(samples, 2) if requested_pairs is None or tuple(sorted(p)) in requested_pairs]
        if not pairs:
            continue
        print(f"\nLineage {lineage}: {len(samples)} samples, {len(pairs)} pairs")

        class_cache = {}
        for sample in samples:
            path = class_dir / args.window_class_pattern.format(sample=sample)
            if not path.exists():
                raise FileNotFoundError(f"Window-class file not found for {sample}: {path}")
            class_cache[sample] = read_window_classes(path, args.atomic_window_bp)

        bin_keys, key_to_index, by_chrom, class_matrix, depth_matrix, frac10_matrix = build_common_bin_matrices(samples, class_cache)
        cache_path = None if args.no_cache else cache_dir / f"{safe_name(lineage)}.ad.npz"
        ad_data = load_or_extract_lineage_ad(
            lineage=lineage,
            samples=samples,
            vcf=vcf,
            bcftools=args.bcftools,
            bcftools_threads=args.bcftools_threads,
            cache_path=cache_path,
            rebuild_cache=args.rebuild_cache,
            include_expression=args.bcftools_include_expression,
            keep_lineage_monomorphic_sites=args.keep_lineage_monomorphic_sites,
        )
        chrom_names = [str(x) for x in ad_data["chrom_names"]]
        site_bin_index = map_sites_to_common_bins(ad_data["chrom_code"], ad_data["position"], chrom_names, key_to_index, args.atomic_window_bp)
        sample_to_index = {s: i for i, s in enumerate(samples)}

        for pair_number, (sample_a, sample_b) in enumerate(pairs, 1):
            print(f"  Pair {pair_number}/{len(pairs)}: {sample_a} vs {sample_b}")
            ia, ib = sample_to_index[sample_a], sample_to_index[sample_b]
            pair_class = make_pair_class_codes(class_matrix[:, ia], class_matrix[:, ib])
            pair_data = compute_pair_site_data(
                ia, ib, ad_data["ref_ad"], ad_data["alt_ad"], site_bin_index, pair_class,
                len(bin_keys), args.min_depth, args.max_depth,
                args.min_pooled_allele_depth, args.min_pooled_minor_fraction,
            )
            all_bins.extend(aggregate_pair_bins(
                lineage, sample_a, sample_b, bin_keys, by_chrom, pair_class,
                class_matrix[:, ia], class_matrix[:, ib], depth_matrix[:, ia], depth_matrix[:, ib],
                frac10_matrix[:, ia], frac10_matrix[:, ib], pair_data, args.summary_bin_bp,
                args.atomic_window_bp,
            ))

    pair_ab_bins = [dict(row) for row in all_bins]
    classified_bins, tracks = classify_and_merge(all_bins, args)
    pair_bins_path = Path(f"{output_prefix}.pair_ab_bins.tsv.gz")
    shift_bins_path = Path(f"{output_prefix}.directional_shift_bins.tsv.gz")
    tracks_path = Path(f"{output_prefix}.directional_shift_tracks.tsv")
    params_path = Path(f"{output_prefix}.directional_shift_parameters.tsv")
    write_tsv(pair_bins_path, pair_ab_bins, compress=True)
    write_tsv(shift_bins_path, classified_bins, compress=True)
    write_tsv(tracks_path, tracks, compress=False)
    with open(params_path, "wt") as handle:
        handle.write("parameter\tvalue\n")
        for key, value in vars(args).items():
            handle.write(f"{key}\t{value}\n")
    print(f"\nPair AB bins:       {pair_bins_path}")
    print(f"Directional bins:   {shift_bins_path}")
    print(f"Directional tracks: {tracks_path}")
    print(f"Tracks retained:    {len(tracks):,}")


if __name__ == "__main__":
    main()
