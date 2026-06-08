#!/usr/bin/env python3

import argparse
import gzip
import statistics
from collections import defaultdict


def open_text(path):
    """Open plain-text or gzip-compressed text files."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")

    return open(path, "r")


def parse_gt(gt):
    """
    Parse a diploid genotype.

    Returns:
        A list containing two allele strings, or None for missing/non-diploid
        genotypes.
    """
    if gt is None or gt in {".", "./.", ".|."}:
        return None

    gt = gt.replace("|", "/")
    alleles = gt.split("/")

    if len(alleles) != 2:
        return None

    if "." in alleles:
        return None

    return alleles


def is_het(gt):
    """Return True for diploid heterozygous genotypes."""
    alleles = parse_gt(gt)

    if alleles is None:
        return False

    return len(set(alleles)) == 2


def parse_sample_field(fmt, sample_field):
    """Convert FORMAT and sample fields into a dictionary."""
    keys = fmt.split(":")
    values = sample_field.split(":")

    call = {}

    for index, key in enumerate(keys):
        if index < len(values):
            call[key] = values[index]

    return call


def get_ab_and_depth_from_call(call):
    """
    Return ALT allele balance and the depth used to calculate it.

    Priority:
      1. FreeBayes RO/AO
      2. AD, interpreted as REF,ALT
      3. AB with DP as a fallback

    Returns:
        (allele_balance, usable_depth, depth_source)
    """

    # FreeBayes RO/AO.
    if (
        "RO" in call
        and "AO" in call
        and call["RO"] not in {".", ""}
        and call["AO"] not in {".", ""}
    ):
        try:
            ref_depth = int(call["RO"])
            alt_depth = int(call["AO"].split(",")[0])
            usable_depth = ref_depth + alt_depth

            if usable_depth > 0:
                return (
                    alt_depth / usable_depth,
                    usable_depth,
                    "RO_AO",
                )

        except (ValueError, TypeError):
            pass

    # AD = REF depth, ALT depth.
    if "AD" in call and call["AD"] not in {".", ""}:
        try:
            depths = call["AD"].split(",")

            if len(depths) >= 2:
                ref_depth = int(depths[0])
                alt_depth = int(depths[1])
                usable_depth = ref_depth + alt_depth

                if usable_depth > 0:
                    return (
                        alt_depth / usable_depth,
                        usable_depth,
                        "AD",
                    )

        except (ValueError, TypeError):
            pass

    # Precomputed AB with DP fallback.
    if "AB" in call and call["AB"] not in {".", ""}:
        try:
            allele_balance = float(call["AB"])
        except (ValueError, TypeError):
            return None, None, None

        usable_depth = None

        if "DP" in call and call["DP"] not in {".", ""}:
            try:
                usable_depth = int(call["DP"])
            except (ValueError, TypeError):
                usable_depth = None

        return allele_balance, usable_depth, "AB_DP"

    return None, None, None


def load_het_sites(
    vcf,
    sample_name=None,
    min_dp=0,
    min_ab=0.0,
    max_ab=1.0,
):
    """
    Load heterozygous biallelic SNPs from a VCF.

    Returns two dictionaries.

    records_by_key:
        Key:
            (chrom, pos, ref, alt)

        Value:
            {
                "chrom": chromosome,
                "pos": position,
                "ref": reference allele,
                "alt": alternate allele,
                "gt": genotype,
                "ab": ALT allele balance,
                "dp": usable depth,
                "depth_source": source used for AB/depth
            }

    keys_by_position:
        Key:
            (chrom, pos)

        Value:
            list of full variant keys at that position
    """
    sample_index = None

    records_by_key = {}
    keys_by_position = defaultdict(list)

    with open_text(vcf) as handle:
        for line in handle:
            if line.startswith("##"):
                continue

            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                sample_names = header[9:]

                if not sample_names:
                    raise RuntimeError(
                        f"No sample columns were found in {vcf}"
                    )

                if sample_name is None:
                    sample_index = 0
                else:
                    if sample_name not in sample_names:
                        available = ", ".join(sample_names[:10])

                        if len(sample_names) > 10:
                            available += ", ..."

                        raise RuntimeError(
                            f"Sample '{sample_name}' was not found in {vcf}. "
                            f"Available samples: {available}"
                        )

                    sample_index = sample_names.index(sample_name)

                continue

            if line.startswith("#"):
                continue

            if sample_index is None:
                raise RuntimeError(
                    f"No #CHROM header was found in {vcf}"
                )

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 10:
                continue

            chrom, pos_text, _variant_id, ref, alt = fields[:5]

            # Retain only simple biallelic SNPs.
            if "," in alt:
                continue

            if len(ref) != 1 or len(alt) != 1:
                continue

            try:
                pos = int(pos_text)
            except ValueError:
                continue

            sample_column = 9 + sample_index

            if sample_column >= len(fields):
                continue

            call = parse_sample_field(
                fields[8],
                fields[sample_column],
            )

            gt = call.get("GT")

            if not is_het(gt):
                continue

            ab, usable_depth, depth_source = (
                get_ab_and_depth_from_call(call)
            )

            if ab is None or usable_depth is None:
                continue

            if usable_depth < min_dp:
                continue

            if not min_ab <= ab <= max_ab:
                continue

            key = (chrom, pos, ref, alt)

            record = {
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "gt": gt,
                "ab": ab,
                "dp": usable_depth,
                "depth_source": depth_source,
            }

            records_by_key[key] = record
            keys_by_position[(chrom, pos)].append(key)

    return records_by_key, keys_by_position


def chromosome_sort_key(chrom):
    """
    Provide a natural-enough chromosome sort order.

    Examples:
        Chr1 before Chr2 before Chr10.
    """
    prefix = chrom.rstrip("0123456789")
    number_text = chrom[len(prefix):]

    if number_text:
        return prefix, int(number_text)

    return chrom, float("inf")


def position_sort_key(position):
    """Sort a (chromosome, position) tuple."""
    chrom, pos = position
    return chromosome_sort_key(chrom), pos


def percentile_index(values, percentile):
    """Return an index-based percentile from a sorted list."""
    if not values:
        return None

    index = int(percentile * (len(values) - 1))
    return values[index]


def format_alleles(keys):
    """Format all REF>ALT combinations at one genomic position."""
    allele_strings = sorted(
        f"{key[2]}>{key[3]}"
        for key in keys
    )

    return ",".join(allele_strings)


def classify_discordant_position(keys1, keys2):
    """
    Classify a shared position whose records could not be matched exactly or
    as reversed REF/ALT pairs.
    """
    refs1 = {key[2] for key in keys1}
    refs2 = {key[2] for key in keys2}

    alts1 = {key[3] for key in keys1}
    alts2 = {key[3] for key in keys2}

    allele_pairs1 = {
        frozenset((key[2], key[3]))
        for key in keys1
    }
    allele_pairs2 = {
        frozenset((key[2], key[3]))
        for key in keys2
    }

    if len(keys1) > 1 or len(keys2) > 1:
        return "multiple_records_at_position"

    if refs1 & refs2 and not alts1 & alts2:
        return "same_REF_different_ALT"

    if allele_pairs1 & allele_pairs2:
        return "same_allele_pair_unresolved"

    if refs1 != refs2:
        return "different_REF"

    return "different_alleles"


def write_comparison_row(
    out,
    record1,
    record2,
    label1,
    label2,
    match_type,
    ab2_oriented,
):
    """
    Write one compatible allele-balance comparison.

    ab2_oriented is the balance of the allele represented as ALT in VCF1.
    """
    ab1 = record1["ab"]

    signed_difference = ab1 - ab2_oriented
    absolute_difference = abs(signed_difference)

    row = [
        record1["chrom"],
        str(record1["pos"]),
        record1["ref"],
        record1["alt"],
        record2["ref"],
        record2["alt"],
        match_type,
        record1["gt"],
        str(record1["dp"]),
        record1["depth_source"],
        f"{record1['ab']:.6f}",
        record2["gt"],
        str(record2["dp"]),
        record2["depth_source"],
        f"{record2['ab']:.6f}",
        f"{ab2_oriented:.6f}",
        f"{signed_difference:.6f}",
        f"{absolute_difference:.6f}",
    ]

    out.write("\t".join(row) + "\n")

    return signed_difference, absolute_difference


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compare allele balance between two VCFs at shared heterozygous "
            "biallelic SNPs. Exact REF/ALT matches are compared directly, "
            "reversed REF/ALT pairs are reoriented, and incompatible alleles "
            "are reported separately."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--vcf1",
        required=True,
        help="First VCF or VCF.gz file",
    )
    parser.add_argument(
        "--vcf2",
        required=True,
        help="Second VCF or VCF.gz file",
    )

    parser.add_argument(
        "--sample1",
        default=None,
        help="Sample name in VCF1; default is the first sample",
    )
    parser.add_argument(
        "--sample2",
        default=None,
        help="Sample name in VCF2; default is the first sample",
    )

    parser.add_argument(
        "--label1",
        default="vcf1",
        help="Output-column label for VCF1",
    )
    parser.add_argument(
        "--label2",
        default="vcf2",
        help="Output-column label for VCF2",
    )

    parser.add_argument(
        "--min-dp",
        type=int,
        default=5,
        help="Minimum usable REF+ALT depth in both samples",
    )
    parser.add_argument(
        "--min-ab",
        type=float,
        default=0.0,
        help="Minimum allele balance retained in both samples",
    )
    parser.add_argument(
        "--max-ab",
        type=float,
        default=1.0,
        help="Maximum allele balance retained in both samples",
    )

    parser.add_argument(
        "--out",
        required=True,
        help="Output TSV containing compatible AB comparisons",
    )
    parser.add_argument(
        "--discordant-out",
        required=True,
        help=(
            "Output TSV containing shared positions with incompatible or "
            "ambiguous REF/ALT definitions"
        ),
    )

    args = parser.parse_args()

    if args.min_dp < 0:
        parser.error("--min-dp must be zero or greater")

    if not 0.0 <= args.min_ab <= 1.0:
        parser.error("--min-ab must be between 0 and 1")

    if not 0.0 <= args.max_ab <= 1.0:
        parser.error("--max-ab must be between 0 and 1")

    if args.min_ab > args.max_ab:
        parser.error("--min-ab cannot exceed --max-ab")

    print(f"[INFO] Loading heterozygous SNPs from {args.vcf1}")

    records1, positions1 = load_het_sites(
        args.vcf1,
        sample_name=args.sample1,
        min_dp=args.min_dp,
        min_ab=args.min_ab,
        max_ab=args.max_ab,
    )

    print(f"[INFO] Loading heterozygous SNPs from {args.vcf2}")

    records2, positions2 = load_het_sites(
        args.vcf2,
        sample_name=args.sample2,
        min_dp=args.min_dp,
        min_ab=args.min_ab,
        max_ab=args.max_ab,
    )

    shared_positions = sorted(
        set(positions1).intersection(positions2),
        key=position_sort_key,
    )

    print(f"[INFO] Heterozygous SNP records in VCF1: {len(records1):,}")
    print(f"[INFO] Heterozygous SNP records in VCF2: {len(records2):,}")
    print(f"[INFO] Shared heterozygous positions:       {len(shared_positions):,}")

    exact_matches = 0
    reversed_matches = 0
    discordant_positions = 0

    discordant_category_counts = defaultdict(int)

    signed_differences = []
    absolute_differences = []

    with (
        open(args.out, "w") as comparison_out,
        open(args.discordant_out, "w") as discordant_out,
    ):
        comparison_header = [
            "chrom",
            "pos",
            f"{args.label1}_REF",
            f"{args.label1}_ALT",
            f"{args.label2}_REF",
            f"{args.label2}_ALT",
            "allele_match_type",
            f"{args.label1}_GT",
            f"{args.label1}_DP",
            f"{args.label1}_depth_source",
            f"{args.label1}_AB",
            f"{args.label2}_GT",
            f"{args.label2}_DP",
            f"{args.label2}_depth_source",
            f"{args.label2}_raw_AB",
            f"{args.label2}_AB_oriented_to_{args.label1}_ALT",
            "AB_diff",
            "abs_AB_diff",
        ]

        comparison_out.write(
            "\t".join(comparison_header) + "\n"
        )

        discordant_header = [
            "chrom",
            "pos",
            "discordance_type",
            f"{args.label1}_alleles",
            f"{args.label2}_alleles",
            f"{args.label1}_record_count",
            f"{args.label2}_record_count",
        ]

        discordant_out.write(
            "\t".join(discordant_header) + "\n"
        )

        for position in shared_positions:
            keys1 = positions1[position]
            keys2 = positions2[position]

            unmatched1 = set(keys1)
            unmatched2 = set(keys2)

            # First, identify exact REF/ALT matches.
            for key1 in keys1:
                if key1 not in unmatched1:
                    continue

                matching_key2 = None

                for key2 in keys2:
                    if key2 not in unmatched2:
                        continue

                    if (
                        key1[2] == key2[2]
                        and key1[3] == key2[3]
                    ):
                        matching_key2 = key2
                        break

                if matching_key2 is None:
                    continue

                signed_diff, absolute_diff = write_comparison_row(
                    comparison_out,
                    records1[key1],
                    records2[matching_key2],
                    args.label1,
                    args.label2,
                    "exact_REF_ALT",
                    records2[matching_key2]["ab"],
                )

                signed_differences.append(signed_diff)
                absolute_differences.append(absolute_diff)

                exact_matches += 1
                unmatched1.remove(key1)
                unmatched2.remove(matching_key2)

            # Next, identify reversed REF/ALT representations.
            for key1 in list(unmatched1):
                matching_key2 = None

                for key2 in unmatched2:
                    if (
                        key1[2] == key2[3]
                        and key1[3] == key2[2]
                    ):
                        matching_key2 = key2
                        break

                if matching_key2 is None:
                    continue

                record2 = records2[matching_key2]

                # VCF2 ALT is VCF1 REF. Therefore, the balance of VCF1 ALT
                # in VCF2 is the complement of VCF2's raw ALT balance.
                ab2_oriented = 1.0 - record2["ab"]

                signed_diff, absolute_diff = write_comparison_row(
                    comparison_out,
                    records1[key1],
                    record2,
                    args.label1,
                    args.label2,
                    "reversed_REF_ALT",
                    ab2_oriented,
                )

                signed_differences.append(signed_diff)
                absolute_differences.append(absolute_diff)

                reversed_matches += 1
                unmatched1.remove(key1)
                unmatched2.remove(matching_key2)

            # Any records left at this shared position are incompatible or
            # ambiguous.
            if unmatched1 or unmatched2:
                remaining_keys1 = sorted(unmatched1)
                remaining_keys2 = sorted(unmatched2)

                category = classify_discordant_position(
                    remaining_keys1,
                    remaining_keys2,
                )

                discordant_positions += 1
                discordant_category_counts[category] += 1

                chrom, pos = position

                row = [
                    chrom,
                    str(pos),
                    category,
                    format_alleles(remaining_keys1),
                    format_alleles(remaining_keys2),
                    str(len(remaining_keys1)),
                    str(len(remaining_keys2)),
                ]

                discordant_out.write(
                    "\t".join(row) + "\n"
                )

    total_comparisons = exact_matches + reversed_matches

    print("[ALLELE COMPATIBILITY]")
    print(f"Exact REF/ALT matches:       {exact_matches:,}")
    print(f"Reversed REF/ALT matches:    {reversed_matches:,}")
    print(f"Total compatible comparisons:{total_comparisons:>12,}")
    print(f"Discordant shared positions: {discordant_positions:,}")

    if discordant_category_counts:
        print("[DISCORDANT CATEGORIES]")

        for category in sorted(discordant_category_counts):
            print(
                f"{category}: "
                f"{discordant_category_counts[category]:,}"
            )

    if absolute_differences:
        sorted_absolute = sorted(absolute_differences)

        print("[AB DIFFERENCE SUMMARY]")
        print(f"Compared SNPs:                  {len(absolute_differences):,}")
        print(
            f"Mean signed AB difference:      "
            f"{statistics.mean(signed_differences):.6f}"
        )
        print(
            f"Median signed AB difference:    "
            f"{statistics.median(signed_differences):.6f}"
        )
        print(
            f"Mean absolute AB difference:    "
            f"{statistics.mean(absolute_differences):.6f}"
        )
        print(
            f"Median absolute AB difference:  "
            f"{statistics.median(absolute_differences):.6f}"
        )
        print(
            f"90th percentile absolute diff:  "
            f"{percentile_index(sorted_absolute, 0.90):.6f}"
        )
        print(
            f"95th percentile absolute diff:  "
            f"{percentile_index(sorted_absolute, 0.95):.6f}"
        )

    else:
        print(
            "[WARNING] No allele-compatible shared heterozygous SNPs "
            "were found."
        )

    print(f"[INFO] Comparison output: {args.out}")
    print(f"[INFO] Discordant output: {args.discordant_out}")


if __name__ == "__main__":
    main()
