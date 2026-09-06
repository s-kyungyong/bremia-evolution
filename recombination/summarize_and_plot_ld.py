#!/usr/bin/env python3
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def parse_args():
    p = argparse.ArgumentParser(
        description="Summarize and plot balanced LD-decay/interchromosomal results."
    )
    p.add_argument("paths", nargs="+",
                   help="One or more summary directories containing rep*_USA.tsv and rep*_EU.tsv files.")
    p.add_argument("--regions", nargs=2, default=["USA", "EU"])
    p.add_argument("--out-prefix", default="ld_summary")
    p.add_argument("--plot-max-mb", type=float, default=None)
    p.add_argument("--log-x", action="store_true")
    return p.parse_args()


def extract_rep(path):
    m = re.search(r"rep0*(\d+)_", path.name)
    if not m:
        raise ValueError(f"Could not infer replicate number from {path.name}")
    return int(m.group(1))


def read_region(directory, region):
    files = sorted(Path(directory).glob(f"rep*_{region}.tsv"))
    if not files:
        raise FileNotFoundError(f"No rep*_{region}.tsv files in {directory}")
    frames = []
    for f in files:
        x = pd.read_csv(f, sep="\t")
        x["rep"] = extract_rep(f)
        x["region"] = region
        frames.append(x)
    return pd.concat(frames, ignore_index=True)


def detect_kind(df):
    if {"bin_mid_bp", "mean_r2"}.issubset(df.columns):
        return "binned"
    if "mean_r2" in df.columns:
        return "interchromosomal"
    raise ValueError("Need {bin_mid_bp, mean_r2} or at least {mean_r2}.")


def emp(x):
    x = pd.Series(x).dropna()
    return {
        "median": x.median(),
        "q025": x.quantile(0.025),
        "q975": x.quantile(0.975),
        "n": len(x)
    }


def summarize_binned(df1, df2, r1, r2, label):
    z = df1[["rep", "bin_mid_bp", "mean_r2"]].merge(
        df2[["rep", "bin_mid_bp", "mean_r2"]],
        on=["rep", "bin_mid_bp"],
        suffixes=(f"_{r1}", f"_{r2}")
    )
    c1, c2 = f"mean_r2_{r1}", f"mean_r2_{r2}"
    z["delta"] = z[c1] - z[c2]

    rows = []
    for bp, g in z.groupby("bin_mid_bp", sort=True):
        s1, s2, sd = emp(g[c1]), emp(g[c2]), emp(g["delta"])
        rows.append({
            "source": label,
            "analysis_type": "binned",
            "bin_mid_bp": bp,
            "distance_kb": bp / 1e3,
            "distance_mb": bp / 1e6,
            f"{r1}_median_mean_r2": s1["median"],
            f"{r1}_q025_mean_r2": s1["q025"],
            f"{r1}_q975_mean_r2": s1["q975"],
            f"{r2}_median_mean_r2": s2["median"],
            f"{r2}_q025_mean_r2": s2["q025"],
            f"{r2}_q975_mean_r2": s2["q975"],
            "delta_median": sd["median"],
            "delta_q025": sd["q025"],
            "delta_q975": sd["q975"],
            f"prop_{r1}_gt_{r2}": (g["delta"] > 0).mean(),
            "n_paired_reps": len(g)
        })
    return pd.DataFrame(rows)


def summarize_inter(df1, df2, r1, r2, label):
    z = df1[["rep", "mean_r2"]].merge(
        df2[["rep", "mean_r2"]],
        on="rep",
        suffixes=(f"_{r1}", f"_{r2}")
    )
    c1, c2 = f"mean_r2_{r1}", f"mean_r2_{r2}"
    z["delta"] = z[c1] - z[c2]
    s1, s2, sd = emp(z[c1]), emp(z[c2]), emp(z["delta"])

    row = {
        "source": label,
        "analysis_type": "interchromosomal",
        f"{r1}_median_mean_r2": s1["median"],
        f"{r1}_q025_mean_r2": s1["q025"],
        f"{r1}_q975_mean_r2": s1["q975"],
        f"{r2}_median_mean_r2": s2["median"],
        f"{r2}_q025_mean_r2": s2["q025"],
        f"{r2}_q975_mean_r2": s2["q975"],
        "delta_median": sd["median"],
        "delta_q025": sd["q025"],
        "delta_q975": sd["q975"],
        f"prop_{r1}_gt_{r2}": (z["delta"] > 0).mean(),
        "n_paired_reps": len(z)
    }
    return pd.DataFrame([row])


def infer_spacing(df):
    vals = np.sort(df["bin_mid_bp"].dropna().unique())
    return np.median(np.diff(vals)) if len(vals) > 1 else np.inf


def combine_binned(tables):
    if not tables:
        return None
    x = pd.concat(tables, ignore_index=True)
    spacing = {src: infer_spacing(g) for src, g in x.groupby("source")}
    x["_spacing"] = x["source"].map(spacing)
    return (x.sort_values(["bin_mid_bp", "_spacing"])
             .drop_duplicates("bin_mid_bp", keep="first")
             .sort_values("bin_mid_bp")
             .drop(columns="_spacing")
             .reset_index(drop=True))


def plot_decay(df, inter_tables, r1, r2, prefix, max_mb=None, log_x=False):
    if df is None or df.empty:
        return
    d = df.copy()
    if max_mb is not None:
        d = d[d["distance_mb"] <= max_mb]
    x = d["distance_mb"].to_numpy()

    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for r in [r1, r2]:
        y = d[f"{r}_median_mean_r2"].to_numpy()
        lo = d[f"{r}_q025_mean_r2"].to_numpy()
        hi = d[f"{r}_q975_mean_r2"].to_numpy()
        line, = ax.plot(x, y, lw=2, label=r)
        ax.fill_between(x, lo, hi, alpha=0.18, color=line.get_color(), linewidth=0)

    for inter in inter_tables:
        row = inter.iloc[0]
        for r in [r1, r2]:
            y = row[f"{r}_median_mean_r2"]
            lo = row[f"{r}_q025_mean_r2"]
            hi = row[f"{r}_q975_mean_r2"]
            line = ax.axhline(y, ls="--", lw=1.2, alpha=0.8)
            ax.axhspan(lo, hi, alpha=0.06, color=line.get_color())

    ax.set_xlabel("Physical distance (Mb)")
    ax.set_ylabel(r"Mean pairwise $r^2$")
    ax.set_title("Linkage disequilibrium decay")
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if log_x:
        ax.set_xscale("log")

    fig.tight_layout()
    fig.savefig(f"{prefix}_decay.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{prefix}_decay.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_delta(df, r1, r2, prefix, max_mb=None, log_x=False):
    if df is None or df.empty:
        return
    d = df.copy()
    if max_mb is not None:
        d = d[d["distance_mb"] <= max_mb]
    x = d["distance_mb"].to_numpy()
    y = d["delta_median"].to_numpy()
    lo = d["delta_q025"].to_numpy()
    hi = d["delta_q975"].to_numpy()

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    line, = ax.plot(x, y, lw=2)
    ax.fill_between(x, lo, hi, alpha=0.18, color=line.get_color(), linewidth=0)
    ax.axhline(0, ls="--", lw=1)
    ax.set_xlabel("Physical distance (Mb)")
    ax.set_ylabel(rf"$\Delta r^2$ ({r1} - {r2})")
    ax.set_title("Difference in linkage disequilibrium")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if log_x:
        ax.set_xscale("log")

    fig.tight_layout()
    fig.savefig(f"{prefix}_delta.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{prefix}_delta.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    args = parse_args()
    r1, r2 = args.regions
    binned, inters = [], []

    for p in args.paths:
        p = Path(p)
        label = p.parent.name or p.name
        d1, d2 = read_region(p, r1), read_region(p, r2)
        kind = detect_kind(d1)
        if kind != detect_kind(d2):
            raise ValueError(f"Mismatched input type in {p}")

        print(f"\n{p}")
        print(f"  type: {kind}")
        print(f"  {r1} replicates: {d1['rep'].nunique()}")
        print(f"  {r2} replicates: {d2['rep'].nunique()}")

        if kind == "binned":
            s = summarize_binned(d1, d2, r1, r2, label)
            binned.append(s)
        else:
            s = summarize_inter(d1, d2, r1, r2, label)
            inters.append(s)

        out = f"{args.out_prefix}_{label}_summary.tsv"
        s.to_csv(out, sep="\t", index=False)
        print(f"  wrote: {out}")

    combined = combine_binned(binned)
    if combined is not None:
        out = f"{args.out_prefix}_combined_binned_summary.tsv"
        combined.to_csv(out, sep="\t", index=False)
        print(f"\nwrote: {out}")

    plot_decay(combined, inters, r1, r2, args.out_prefix, args.plot_max_mb, args.log_x)
    plot_delta(combined, r1, r2, args.out_prefix, args.plot_max_mb, args.log_x)

    print("\nDone.")
    print("Intervals are empirical 2.5-97.5% balanced-subsampling intervals, not classical confidence intervals.")


if __name__ == "__main__":
    main()
