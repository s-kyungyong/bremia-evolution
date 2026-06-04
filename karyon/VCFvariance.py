#!/usr/bin/env python3

####
####
# This is re-implementation of VCFvariance in python
# The original script is from https://github.com/kfletcher88/VCFvariance
####
####

import argparse
import gzip
import os
import re
import statistics
from pathlib import Path


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def infer_coverage_from_filename(path):
    match = re.search(r"_0?([1-9][0-9]*)x", os.path.basename(path))
    if match:
        return float(match.group(1))
    return None


def perl_style_float_2(x):
    """
    Mimic Perl sprintf "%.2f" closely enough for this use case.
    """
    return float(f"{x:.2f}")


def perl_style_ratio_to_percent(size, total):
    """
    Mimic:
        $Perc = sprintf "%.3f",$size/$RA;
        $Perc = ($Perc*100);
    """
    if total == 0:
        return 0.0
    return float(f"{size / total:.3f}") * 100


def analyze_vcf_perl_compatible(input_vcf, cov, cdev=0.4, hflag=80.0, exclude_contigs=None):

    if exclude_contigs is None:
        exclude_contigs = set()

    lbo = float(f"{1 - cdev:.2f}")
    ubo = float(f"{1 + cdev:.2f}")

    array = []
    total = []

    # Direct port of the Perl regex.
    # Perl:
    # /[A|T|C|G]+\s+[A|C|T|G]+\s+(\d+\.?\d*)\s+\.\s+.*DP=(\d+).*MQM=(\d+.?\d*);MQMR=(\d+.?\d*);.*NUMALT=1.*TYPE=snp.*:(\d+),(\d+).*,.*,/
    pattern = re.compile(
        r"[A|T|C|G]+\s+"
        r"[A|C|T|G]+\s+"
        r"(\d+\.?\d*)\s+"
        r"\.\s+"
        r".*DP=(\d+)"
        r".*MQM=(\d+.?\d*);MQMR=(\d+.?\d*);"
        r".*NUMALT=1"
        r".*TYPE=snp"
        r".*:(\d+),(\d+).*,.*,"
    )

    with open_text(input_vcf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue

            line = line.rstrip("\n")
            chrom = line.split("\t", 1)[0]
            if chrom in exclude_contigs:
                continue

            m = pattern.search(line)

            if m:
                mq = float(m.group(1))
                dp = float(m.group(2))
                mqa = float(m.group(3))
                mqr = float(m.group(4))
                a1 = float(m.group(5))
                a2 = float(m.group(6))

                if a1 + a2 == 0:
                    af = 0.0
                else:
                    af = perl_style_float_2(a1 / (a1 + a2))
            else:
                dp = 0.0
                af = 0.0
                mq = 0.0
                mqa = 0.0
                mqr = 0.0

            # Same filters as Perl
            if dp < cov * lbo:
                continue
            if dp > cov * ubo:
                continue
            if mqa < 30:
                continue
            if mqr < 30:
                continue
            if mq < 30:
                continue

            total.append(af)

            if af < 0.20:
                continue
            if af > 0.80:
                continue

            array.append(af)

    size = len(array)
    ra = len(total)

    perc = perl_style_ratio_to_percent(size, ra)

    if size >= 2:
        # Perl Statistics::Descriptive variance behaves like sample variance
        # for this purpose. If tiny residual differences remain, test pvariance.
        variance = statistics.variance(array)
    else:
        variance = float("nan")

    possible_haploid = perc <= hflag

    return {
        "input": input_vcf,
        "coverage": cov,
        "cdev": cdev,
        "hflag": hflag,
        "size": size,
        "ra": ra,
        "perc": perc,
        "variance": variance,
        "possible_haploid": possible_haploid,
        "array": array,
    }


def append_log(result, log_file="Variance.log"):
    log_path = Path(log_file)

    if not log_path.exists():
        with open(log_path, "w") as out:
            out.write(
                "Input VCF\tCoverage\t-d\t-p\t"
                "HQ Variants Analyzed\t% HQ Hets\tVariance\n"
            )

    if result["possible_haploid"]:
        variance_field = "Possible_Haploid"
    else:
        variance_field = str(result["variance"])

    # Mimic Perl-ish formatting more closely
    cov_str = str(int(result["coverage"])) if result["coverage"].is_integer() else str(result["coverage"])
    hflag_str = str(int(result["hflag"])) if float(result["hflag"]).is_integer() else str(result["hflag"])

    with open(log_path, "a") as out:
        out.write(
            f"{result['input']}\t"
            f"{cov_str}\t"
            f"{result['cdev']}\t"
            f"{hflag_str}\t"
            f"{result['size']}\t"
            f"{result['perc']}\t"
            f"{variance_field}\n"
        )


def write_array_file(result):
    output = Path(os.path.basename(result["input"]) + ".array")
    with open(output, "w") as out:
        out.write(" ".join(str(x) for x in result["array"]))
        out.write("\n")
    return output


def main():
    parser = argparse.ArgumentParser(
        description="Perl-compatible Python port of VCFvariance.pl"
    )
    parser.add_argument("-i", "--input", required=True, help="Input VCF")
    parser.add_argument("-c", "--coverage", type=float, default=None, help="Expected coverage")
    parser.add_argument("-p", "--percent-haploid-flag", type=float, default=80.0)
    parser.add_argument("-d", "--coverage-deviation", type=float, default=0.4)
    parser.add_argument("-B", "--balance-array", action="store_true")
    parser.add_argument("--log", default="Variance.log")
    parser.add_argument("-e", "--exclude", type=str, help="Contig/chromosome names to exclude from calculation")

    args = parser.parse_args()

    cov = args.coverage
    if cov is None:
        cov = infer_coverage_from_filename(args.input)

    if cov is None:
        raise SystemExit(
            "ERROR: coverage must be provided with -c or encoded in filename like Sample_10x.vcf"
        )

    if args.exclude is None:
        exclude = None
    else:
        exclude = set(args.exclude)
    result = analyze_vcf_perl_compatible(
        input_vcf=args.input,
        cov=cov,
        cdev=args.coverage_deviation,
        hflag=args.percent_haploid_flag,
        exclude_contigs=exclude
    )

    append_log(result, args.log)

    if result["possible_haploid"]:
        print(
            f"\t{result['perc']}% of SNPs observed from {args.input} are biallelic.\n"
            f"\tThis suggests {args.input} may be haploid"
        )
    else:
        print(f"Input VCF: {args.input}")
        print(f"Coverage: {result['coverage']}")
        print(f"HQ Variants Analyzed: {result['size']}")
        print(f"% HQ Hets: {result['perc']}")
        print(f"Variance: {result['variance']}")

    if args.balance_array:
        out = write_array_file(result)
        print(f"Wrote allele balance array: {out}")


if __name__ == "__main__":
    main()
