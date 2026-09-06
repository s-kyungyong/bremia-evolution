#!/usr/bin/env python3
"""Convert one or more single-sample Manta VCFs to a combined breakpoint table.

Each --input argument has the form SAMPLE_ID=VCF_PATH. For non-BND records,
both POS and END are emitted as separate breakpoint rows. For BND records, the
local POS is emitted; the mate record supplies the remote breakpoint when both
mates are present in the VCF.
"""

from __future__ import annotations

import argparse
import gzip
import math
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, TextIO, Tuple


OUTPUT_COLUMNS = [
    "sample",
    "vcf_sample",
    "chrom",
    "pos",
    "ci_start",
    "ci_end",
    "breakend",
    "svtype",
    "id",
    "mateid",
    "event",
    "filter",
    "precise",
    "qual",
    "gt",
    "ft",
    "gq",
    "pr_ref",
    "pr_alt",
    "sr_ref",
    "sr_alt",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Convert Manta diploidSV VCF files into a breakpoint TSV while "
            "retaining FILTER, precision intervals, and PR/SR evidence."
        )
    )
    parser.add_argument(
        "--input",
        action="append",
        required=True,
        metavar="SAMPLE=VCF",
        help="Sample label and Manta VCF path; may be supplied repeatedly.",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV path, or '-' for standard output.",
    )
    parser.add_argument(
        "--vcf-sample",
        action="append",
        default=[],
        metavar="SAMPLE=VCF_SAMPLE",
        help=(
            "Optional VCF sample-column override for a supplied SAMPLE label. "
            "By default, the first sample column is used."
        ),
    )
    return parser.parse_args()


def open_text(path: str) -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt", encoding="utf-8")


def parse_assignment(value: str, label: str) -> Tuple[str, str]:
    if "=" not in value:
        raise ValueError(f"{label} must have the form SAMPLE=VALUE: {value}")
    sample, assigned = value.split("=", 1)
    sample = sample.strip()
    assigned = assigned.strip()
    if not sample or not assigned:
        raise ValueError(f"{label} must have nonempty SAMPLE and VALUE: {value}")
    return sample, assigned


def parse_info(text: str) -> Dict[str, object]:
    info: Dict[str, object] = {}
    if text in ("", "."):
        return info
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = True
    return info


def parse_int(value: object, default: int = 0) -> int:
    if value in (None, "", "."):
        return default
    try:
        return int(str(value))
    except ValueError:
        try:
            return int(float(str(value)))
        except ValueError:
            return default


def parse_float_text(value: object) -> str:
    if value in (None, "", "."):
        return "."
    try:
        number = float(str(value))
    except ValueError:
        return "."
    if not math.isfinite(number):
        return "."
    return str(number)


def parse_ci(value: object) -> Tuple[int, int]:
    if value in (None, "", "."):
        return 0, 0
    parts = str(value).split(",")
    if len(parts) != 2:
        return 0, 0
    return parse_int(parts[0], 0), parse_int(parts[1], 0)


def parse_ref_alt(value: object) -> Tuple[int, int]:
    if value in (None, "", "."):
        return 0, 0
    parts = str(value).split(",")
    if len(parts) < 2:
        return 0, 0
    return parse_int(parts[0], 0), parse_int(parts[1], 0)


def confidence_interval(position: int, ci: Tuple[int, int]) -> Tuple[int, int]:
    left = max(0, position + ci[0])
    right = max(0, position + ci[1])
    return min(left, right), max(left, right)


def select_sample_column(
    header_samples: Sequence[str], requested: Optional[str], path: str
) -> Tuple[int, str]:
    if not header_samples:
        raise ValueError(f"No sample columns found in VCF: {path}")
    if requested is None:
        return 0, header_samples[0]
    try:
        index = list(header_samples).index(requested)
    except ValueError as exc:
        raise ValueError(
            f"Requested VCF sample '{requested}' is absent from {path}; "
            f"observed: {', '.join(header_samples)}"
        ) from exc
    return index, requested


def make_row(
    *,
    sample_label: str,
    vcf_sample: str,
    chrom: str,
    position: int,
    ci: Tuple[int, int],
    breakend: str,
    svtype: str,
    record_id: str,
    info: Dict[str, object],
    record_filter: str,
    precise: bool,
    qual: str,
    sample_fields: Dict[str, str],
) -> Dict[str, object]:
    ci_start, ci_end = confidence_interval(position, ci)
    pr_ref, pr_alt = parse_ref_alt(sample_fields.get("PR"))
    sr_ref, sr_alt = parse_ref_alt(sample_fields.get("SR"))
    return {
        "sample": sample_label,
        "vcf_sample": vcf_sample,
        "chrom": chrom,
        "pos": position,
        "ci_start": ci_start,
        "ci_end": ci_end,
        "breakend": breakend,
        "svtype": svtype,
        "id": record_id,
        "mateid": info.get("MATEID", "."),
        "event": info.get("EVENT", "."),
        "filter": record_filter,
        "precise": "TRUE" if precise else "FALSE",
        "qual": parse_float_text(qual),
        "gt": sample_fields.get("GT", "."),
        "ft": sample_fields.get("FT", "."),
        "gq": sample_fields.get("GQ", "."),
        "pr_ref": pr_ref,
        "pr_alt": pr_alt,
        "sr_ref": sr_ref,
        "sr_alt": sr_alt,
    }


def iter_breakpoints(
    sample_label: str,
    path: str,
    requested_vcf_sample: Optional[str],
) -> Iterable[Dict[str, object]]:
    header_samples: List[str] = []
    selected_index: Optional[int] = None
    selected_name: Optional[str] = None

    with open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                header_samples = header[9:]
                selected_index, selected_name = select_sample_column(
                    header_samples, requested_vcf_sample, path
                )
                continue
            if line.startswith("#") or not line.strip():
                continue
            if selected_index is None or selected_name is None:
                raise ValueError(f"VCF header was not found before data in {path}")

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                raise ValueError(
                    f"Expected a sample column in {path} line {line_number}"
                )
            chrom, pos_text, record_id, _ref, _alt, qual, record_filter, info_text = (
                fields[:8]
            )
            position = parse_int(pos_text, -1)
            if position < 0:
                continue
            info = parse_info(info_text)
            svtype = str(info.get("SVTYPE", "UNKNOWN"))
            precise = "IMPRECISE" not in info

            format_keys = fields[8].split(":")
            sample_values = fields[9 + selected_index].split(":")
            sample_fields = {
                key: sample_values[i] if i < len(sample_values) else "."
                for i, key in enumerate(format_keys)
            }

            yield make_row(
                sample_label=sample_label,
                vcf_sample=selected_name,
                chrom=chrom,
                position=position,
                ci=parse_ci(info.get("CIPOS")),
                breakend="POS",
                svtype=svtype,
                record_id=record_id,
                info=info,
                record_filter=record_filter,
                precise=precise,
                qual=qual,
                sample_fields=sample_fields,
            )

            # BND mate records carry their own local POS. For other SV types,
            # emit END as the second breakpoint when it differs from POS.
            if svtype != "BND" and "END" in info:
                end_position = parse_int(info.get("END"), position)
                if end_position != position:
                    yield make_row(
                        sample_label=sample_label,
                        vcf_sample=selected_name,
                        chrom=chrom,
                        position=end_position,
                        ci=parse_ci(info.get("CIEND")),
                        breakend="END",
                        svtype=svtype,
                        record_id=record_id,
                        info=info,
                        record_filter=record_filter,
                        precise=precise,
                        qual=qual,
                        sample_fields=sample_fields,
                    )


def write_rows(rows: Iterable[Dict[str, object]], output: str) -> int:
    handle: TextIO
    close_handle = False
    if output == "-":
        handle = sys.stdout
    else:
        output_path = Path(output)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        handle = open(output_path, "wt", encoding="utf-8")
        close_handle = True

    count = 0
    try:
        handle.write("\t".join(OUTPUT_COLUMNS) + "\n")
        for row in rows:
            handle.write(
                "\t".join(str(row.get(column, ".")) for column in OUTPUT_COLUMNS)
                + "\n"
            )
            count += 1
    finally:
        if close_handle:
            handle.close()
    return count


def main() -> None:
    args = parse_args()
    input_specs = [parse_assignment(value, "--input") for value in args.input]
    overrides = dict(
        parse_assignment(value, "--vcf-sample") for value in args.vcf_sample
    )

    for sample_label, path in input_specs:
        if not Path(path).is_file():
            raise FileNotFoundError(f"VCF not found: {path}")

    def all_rows() -> Iterable[Dict[str, object]]:
        for sample_label, path in input_specs:
            yield from iter_breakpoints(
                sample_label,
                path,
                overrides.get(sample_label),
            )

    count = write_rows(all_rows(), args.output)
    print(f"Wrote {count} breakpoint rows to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
