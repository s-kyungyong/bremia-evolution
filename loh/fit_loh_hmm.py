#!/usr/bin/env python3
"""Pair-specific HMM for regional LOH-compatible allele-balance shifts.

Version 1.6 changes
-------------------
- Refines posterior-supported tracks so long uninterrupted missing-emission
  intervals are not included in the final reported coordinates.
- Trims missing-emission bins from track ends.
- Splits tracks at internal missing-emission gaps longer than
  --max-missing-gap-bp, then reapplies length and informative-fraction filters.
- Reports n_missing_bins and max_missing_gap_bp for each retained track.

Version 1.5 changes
-------------------
- Uses a Student-t emission for the background state to absorb heavy tails
  without creating directional states solely for background outliers.
- Fits separate Gaussian scales for positive and negative directional states.
- Evaluates directional-state identifiability using lower-bound pinning and
  emission separation from the background.
- Selects the lowest-BIC model whose directional states are identifiable;
  otherwise falls back to the corresponding simpler model or BG.
- Reports raw-BIC and identifiability-filtered model-selection diagnostics.

Version 1.4 changes
-------------------
- Adds short-burst screening before full optimization.
- Diversifies initial states across both LOH shift and background duration.
- Warm-starts BG_POS_NEG from fitted BG_POS and BG_NEG models.
- Reports objective/gradient evaluation counts (nfev/njev).
- Keeps the validated Numba likelihood and avoids a new JAX dependency.

Version 1.3 changes
-------------------
- Numba-compiles Gaussian emissions, forward likelihood, forward-backward,
  and Viterbi decoding.
- Keeps the SciPy optimizer but moves repeated per-bin HMM loops into machine
  code. The first call includes a one-time JIT compilation cost.

Version 1.2 changes
-------------------
- Adds --window-bp (default 3000).
- Reports progress, elapsed time, optimizer status, iterations, log-likelihood,
  and BIC for each model/start.
- Selects one complete row when collapsing duplicate Stage 1 rows.
- Reconstructs a complete fixed-width grid within observed chromosome bounds.
- Removes the non-identifiable duration parameter from the one-state BG model.
- Corrects BG model parameter count from four to three.
- Excludes non-converged fits from model selection.
- Uses bounded L-BFGS-B optimization.
- Reports fitted durations in bins and bp.
- Adds basic state occupancy and posterior-run diagnostics.

Models
------
BG
BG_POS
BG_NEG
BG_POS_NEG

Sign convention
---------------
delta_mab = MAB_B - MAB_A

positive delta_mab -> sample A is more homozygous-like
negative delta_mab -> sample B is more homozygous-like
"""

from __future__ import annotations

import argparse
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from numba import njit


SCRIPT_VERSION = "1.6"
BIN_KEYS = ["lineage", "sample_a", "sample_b", "chrom", "bin_start", "bin_end"]


@dataclass
class Fit:
    model: str
    states: List[str]
    ll: float
    bic: float
    p: int
    mu_bg: float
    sigma_bg: float
    tau: float
    mu_pos: float
    mu_neg: float
    sigma_pos: float
    sigma_neg: float
    dur_bg: float
    dur_loh: float
    transition: np.ndarray
    initial: np.ndarray
    converged: bool
    message: str
    nit: int
    initial_shift: float
    initial_bg_duration: float
    start_source: str
    elapsed_seconds: float
    nfev: int
    njev: int


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Fit pair-specific HMMs to signed delta-MAB genomic bins."
    )
    parser.add_argument("--directional-bins", required=True)
    parser.add_argument("--sample-a", required=True)
    parser.add_argument("--sample-b", required=True)
    parser.add_argument("--lineage")
    parser.add_argument("--output-prefix", required=True)

    parser.add_argument("--window-bp", type=int, default=3000)
    parser.add_argument("--min-loh-shift", type=float, default=0.18)
    parser.add_argument("--max-loh-shift", type=float, default=0.50)
    parser.add_argument(
        "--background-df",
        type=float,
        default=4.0,
        help="Fixed degrees of freedom for the Student-t background emission.",
    )
    parser.add_argument(
        "--identifiability-boundary-margin",
        type=float,
        default=0.01,
        help=(
            "Directional shifts within this distance of --min-loh-shift are "
            "treated as lower-bound pinned."
        ),
    )
    parser.add_argument(
        "--min-state-separation",
        type=float,
        default=1.5,
        help=(
            "Minimum standardized separation between a directional emission "
            "and the Student-t background emission."
        ),
    )
    parser.add_argument(
        "--bic-only-selection",
        action="store_true",
        help="Select by BIC without the directional-state identifiability filter.",
    )
    parser.add_argument(
        "--initial-loh-shifts",
        default="0.20,0.25,0.30,0.35,0.40,0.45",
    )
    parser.add_argument("--min-sites-for-emission", type=int, default=3)
    parser.add_argument("--posterior-threshold", type=float, default=0.90)
    parser.add_argument("--min-track-bp", type=int, default=9000)
    parser.add_argument("--min-informative-fraction", type=float, default=0.40)
    parser.add_argument(
        "--max-missing-gap-bp",
        type=int,
        default=15000,
        help=(
            "Split a posterior-supported track at an uninterrupted run of "
            "missing-emission bins longer than this many bp. Missing bins are "
            "always trimmed from track ends. Default: 15000."
        ),
    )
    parser.add_argument("--initial-bg-duration-bins", type=float, default=200.0)
    parser.add_argument(
        "--initial-bg-duration-grid",
        default="50,200,1000",
        help="Comma-separated background-duration starts for directional models.",
    )
    parser.add_argument("--prescreen-iterations", type=int, default=10)
    parser.add_argument("--prescreen-keep", type=int, default=3)
    parser.add_argument("--initial-loh-duration-bins", type=float, default=6.0)
    parser.add_argument("--model-bic-delta", type=float, default=2.0)
    parser.add_argument("--maxiter", type=int, default=1000)
    parser.add_argument("--quiet", action="store_true")
    parser.add_argument("--verbose", action="store_true")

    args = parser.parse_args()

    if args.window_bp < 1:
        parser.error("--window-bp must be positive")
    if not 0 < args.min_loh_shift < args.max_loh_shift <= 0.5:
        parser.error("Require 0 < min-loh-shift < max-loh-shift <= 0.5")
    if args.background_df <= 2:
        parser.error("--background-df must exceed 2 so background variance is finite")
    if args.identifiability_boundary_margin < 0:
        parser.error("--identifiability-boundary-margin cannot be negative")
    if args.identifiability_boundary_margin >= (args.max_loh_shift - args.min_loh_shift):
        parser.error("--identifiability-boundary-margin is too large for the shift bounds")
    if args.min_state_separation <= 0:
        parser.error("--min-state-separation must be positive")
    if args.min_sites_for_emission < 1:
        parser.error("--min-sites-for-emission must be positive")
    if not 0 < args.posterior_threshold < 1:
        parser.error("--posterior-threshold must be in (0, 1)")
    if args.min_track_bp < 1:
        parser.error("--min-track-bp must be positive")
    if not 0 <= args.min_informative_fraction <= 1:
        parser.error("--min-informative-fraction must be between 0 and 1")
    if args.max_missing_gap_bp < 0:
        parser.error("--max-missing-gap-bp cannot be negative")
    if args.initial_bg_duration_bins <= 1:
        parser.error("--initial-bg-duration-bins must exceed one")
    if args.initial_loh_duration_bins <= 1:
        parser.error("--initial-loh-duration-bins must exceed one")
    if args.prescreen_iterations < 1:
        parser.error("--prescreen-iterations must be positive")
    if args.prescreen_keep < 1:
        parser.error("--prescreen-keep must be positive")

    shifts = []
    for token in args.initial_loh_shifts.split(","):
        token = token.strip()
        if not token:
            continue
        value = float(token)
        if args.min_loh_shift <= value <= args.max_loh_shift:
            shifts.append(value)
    args.initial_loh_shifts = sorted(set(shifts))
    if not args.initial_loh_shifts:
        parser.error("No valid initial LOH shifts remain after applying bounds")

    durations = []
    for token in args.initial_bg_duration_grid.split(","):
        token = token.strip()
        if not token:
            continue
        value = float(token)
        if value > 1:
            durations.append(value)
    args.initial_bg_duration_grid = sorted(set(durations))
    if not args.initial_bg_duration_grid:
        parser.error("No valid values in --initial-bg-duration-grid")
    return args


def progress(args: argparse.Namespace, message: str, *, verbose_only: bool = False) -> None:
    if args.quiet:
        return
    if verbose_only and not args.verbose:
        return
    stamp = time.strftime("%H:%M:%S")
    print(f"[{stamp}] {message}", file=sys.stderr, flush=True)


def parse_bool_series(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .isin({"true", "t", "1", "yes", "y"})
    )


def robust_scale(values: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size < 2:
        return 0.05
    center = np.median(values)
    scale = 1.4826 * np.median(np.abs(values - center))
    if not np.isfinite(scale) or scale < 0.01:
        scale = max(float(np.std(values)), 0.01)
    return float(scale)


def collapse_stage1_rows(
    frame: pd.DataFrame,
    min_sites: int,
) -> pd.DataFrame:
    required = {
        "lineage", "sample_a", "sample_b", "chrom", "bin_start", "bin_end",
        "pair_class", "n_informative_sites", "median_delta_mab",
        "abs_median_delta_mab", "directional_consistency", "copy_neutral",
    }
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(
            "Directional-bin table is missing columns: "
            + ", ".join(sorted(missing))
        )

    work = frame.copy()
    numeric = [
        "bin_start", "bin_end", "n_informative_sites", "median_delta_mab",
        "abs_median_delta_mab", "directional_consistency",
    ]
    for column in numeric:
        work[column] = pd.to_numeric(work[column], errors="coerce")

    work["copy_neutral"] = parse_bool_series(work["copy_neutral"])
    work["pair_class"] = work["pair_class"].astype(str).str.lower()
    work["has_emission"] = (
        work["copy_neutral"]
        & work["pair_class"].isin(["strict", "soft"])
        & (work["n_informative_sites"] >= min_sites)
        & np.isfinite(work["median_delta_mab"])
    )

    priority = {
        ("strict", True): 0,
        ("soft", True): 1,
        ("strict", False): 2,
        ("soft", False): 3,
        ("hard", False): 4,
        ("hard", True): 4,
    }
    work["_priority"] = [
        priority.get((coverage_class, bool(has_emission)), 5)
        for coverage_class, has_emission
        in zip(work["pair_class"], work["has_emission"])
    ]

    work = work.sort_values(
        BIN_KEYS + ["_priority", "n_informative_sites"],
        ascending=[True] * len(BIN_KEYS) + [True, False],
    )

    # Keep one complete row rather than groupby().first(), which can combine
    # nonmissing values from different source rows.
    collapsed = work.drop_duplicates(BIN_KEYS, keep="first").copy()
    collapsed["is_missing_emission"] = ~collapsed["has_emission"].astype(bool)
    collapsed["observation"] = collapsed["median_delta_mab"].where(
        ~collapsed["is_missing_emission"], np.nan
    )
    collapsed["n_sites_effective"] = collapsed["n_informative_sites"].where(
        ~collapsed["is_missing_emission"], 0
    )
    return collapsed


def reconstruct_fixed_grid(
    collapsed: pd.DataFrame,
    window_bp: int,
) -> pd.DataFrame:
    """Insert missing fixed-width bins within each chromosome's observed bounds.

    Full windows must have width ``window_bp``. A chromosome may end with one
    shorter terminal window when its length is not an exact multiple of the
    requested window size. Rows are matched to the reconstructed grid by start
    coordinate so that such terminal windows are retained correctly.
    """
    output = []
    metadata_columns = ["lineage", "sample_a", "sample_b"]

    for chrom, chromosome in collapsed.groupby("chrom", sort=False):
        chromosome = chromosome.sort_values(["bin_start", "bin_end"]).copy()
        chromosome["bin_start"] = chromosome["bin_start"].astype(int)
        chromosome["bin_end"] = chromosome["bin_end"].astype(int)
        starts = chromosome["bin_start"]
        ends = chromosome["bin_end"]

        min_start = int(starts.min())
        max_end = int(ends.max())
        widths = ends - starts
        terminal_partial = (ends == max_end) & (widths > 0) & (widths < window_bp)
        invalid_width = (widths != window_bp) & ~terminal_partial
        if invalid_width.any():
            examples = chromosome.loc[
                invalid_width, ["chrom", "bin_start", "bin_end"]
            ].head(5)
            raise ValueError(
                f"Observed intervals must be full {window_bp}-bp windows, except "
                "for one shorter terminal chromosome window. Examples:\n"
                f"{examples.to_string(index=False)}"
            )

        if chromosome["bin_start"].duplicated().any():
            examples = chromosome.loc[
                chromosome["bin_start"].duplicated(keep=False),
                ["chrom", "bin_start", "bin_end"],
            ].head(10)
            raise ValueError(
                "Duplicate collapsed rows remain at the same genomic start. "
                f"Examples:\n{examples.to_string(index=False)}"
            )

        expected_starts = np.arange(min_start, max_end, window_bp, dtype=int)
        grid = pd.DataFrame({
            "chrom": str(chrom),
            "bin_start": expected_starts,
        })
        grid["grid_bin_end"] = np.minimum(
            grid["bin_start"] + window_bp,
            max_end,
        ).astype(int)

        merged = grid.merge(
            chromosome,
            on=["chrom", "bin_start"],
            how="left",
            validate="one_to_one",
            suffixes=("", "_source"),
        )
        merged["bin_end"] = merged["bin_end"].fillna(
            merged["grid_bin_end"]
        ).astype(int)
        merged = merged.drop(columns=["grid_bin_end"])

        for column in metadata_columns:
            merged[column] = merged[column].fillna(str(chromosome.iloc[0][column]))

        inserted = merged["pair_class"].isna()
        merged["grid_inserted_missing"] = inserted
        merged.loc[inserted, "pair_class"] = "hard"
        merged.loc[inserted, "copy_neutral"] = False
        merged.loc[inserted, "has_emission"] = False
        merged.loc[inserted, "is_missing_emission"] = True
        merged.loc[inserted, "observation"] = np.nan
        merged.loc[inserted, "n_informative_sites"] = 0
        merged.loc[inserted, "n_sites_effective"] = 0

        merged["is_missing_emission"] = parse_bool_series(
            merged["is_missing_emission"]
        )
        merged["grid_inserted_missing"] = parse_bool_series(
            merged["grid_inserted_missing"]
        )
        output.append(merged)

    return (
        pd.concat(output, ignore_index=True)
        .sort_values(["chrom", "bin_start", "bin_end"])
        .reset_index(drop=True)
    )


def states_for_model(model: str) -> List[str]:
    return {
        "BG": ["BG"],
        "BG_POS": ["BG", "A_MORE_HOMOZYGOUS"],
        "BG_NEG": ["BG", "B_MORE_HOMOZYGOUS"],
        "BG_POS_NEG": [
            "BG", "A_MORE_HOMOZYGOUS", "B_MORE_HOMOZYGOUS"
        ],
    }[model]


def transition_matrix(
    states: Sequence[str],
    duration_bg: float,
    duration_loh: float,
) -> np.ndarray:
    k = len(states)
    if k == 1:
        return np.ones((1, 1), dtype=float)

    matrix = np.zeros((k, k), dtype=float)
    for i, state in enumerate(states):
        duration = duration_bg if state == "BG" else duration_loh
        stay = 1.0 - 1.0 / duration
        stay = float(np.clip(stay, 1e-8, 1 - 1e-8))
        matrix[i, i] = stay
        remainder = 1.0 - stay

        destinations = [j for j in range(k) if j != i]
        weights = np.array([
            1e-3
            if state != "BG" and states[j] != "BG"
            else 1.0
            for j in destinations
        ], dtype=float)
        weights /= weights.sum()
        for j, weight in zip(destinations, weights):
            matrix[i, j] = remainder * weight

    matrix /= matrix.sum(axis=1, keepdims=True)
    return matrix


def stationary_distribution(matrix: np.ndarray) -> np.ndarray:
    k = matrix.shape[0]
    if k == 1:
        return np.ones(1, dtype=float)

    system = matrix.T - np.eye(k)
    system[-1, :] = 1.0
    target = np.zeros(k, dtype=float)
    target[-1] = 1.0
    try:
        stationary = np.linalg.solve(system, target)
    except np.linalg.LinAlgError:
        stationary = np.ones(k, dtype=float) / k
    stationary = np.clip(stationary, 0.0, None)
    if stationary.sum() <= 0:
        stationary = np.ones(k, dtype=float)
    stationary /= stationary.sum()
    return stationary


@njit(cache=True)
def _logsumexp_1d(values: np.ndarray) -> float:
    maximum = -np.inf
    for i in range(values.shape[0]):
        if values[i] > maximum:
            maximum = values[i]
    if not np.isfinite(maximum):
        return maximum
    total = 0.0
    for i in range(values.shape[0]):
        total += math.exp(values[i] - maximum)
    return maximum + math.log(total)


@njit(cache=True)
def _hybrid_log_emissions_numba(
    observations: np.ndarray,
    n_sites: np.ndarray,
    means: np.ndarray,
    scales: np.ndarray,
    tau: float,
    background_df: float,
) -> np.ndarray:
    """Student-t background emission plus Gaussian directional emissions."""
    n_positions = observations.shape[0]
    n_states = means.shape[0]
    emissions = np.zeros((n_positions, n_states), dtype=np.float64)
    log_two_pi = math.log(2.0 * math.pi)
    t_constant = (
        math.lgamma((background_df + 1.0) / 2.0)
        - math.lgamma(background_df / 2.0)
        - 0.5 * math.log(background_df * math.pi)
    )

    for i in range(n_positions):
        observation = observations[i]
        if not np.isfinite(observation):
            continue
        effective_n = n_sites[i]
        if effective_n < 1.0:
            effective_n = 1.0

        for state_index in range(n_states):
            variance_component = (
                scales[state_index] * scales[state_index]
                + tau * tau / effective_n
            )
            if variance_component < 1e-12:
                variance_component = 1e-12
            scale = math.sqrt(variance_component)
            residual = observation - means[state_index]

            if state_index == 0:
                standardized = residual / scale
                emissions[i, state_index] = (
                    t_constant
                    - math.log(scale)
                    - 0.5 * (background_df + 1.0)
                    * math.log1p((standardized * standardized) / background_df)
                )
            else:
                emissions[i, state_index] = (
                    -0.5 * (log_two_pi + math.log(variance_component))
                    -0.5 * residual * residual / variance_component
                )
    return emissions


def hybrid_log_emissions(
    observations: np.ndarray,
    n_sites: np.ndarray,
    states: Sequence[str],
    parameters: Dict[str, float],
) -> np.ndarray:
    means = np.empty(len(states), dtype=np.float64)
    scales = np.empty(len(states), dtype=np.float64)
    for state_index, state in enumerate(states):
        if state == "BG":
            means[state_index] = parameters["mu_bg"]
            scales[state_index] = parameters["sigma_bg"]
        elif state == "A_MORE_HOMOZYGOUS":
            means[state_index] = parameters["mu_pos"]
            scales[state_index] = parameters["sigma_pos"]
        else:
            means[state_index] = parameters["mu_neg"]
            scales[state_index] = parameters["sigma_neg"]
    return _hybrid_log_emissions_numba(
        np.ascontiguousarray(observations, dtype=np.float64),
        np.ascontiguousarray(n_sites, dtype=np.float64),
        means,
        scales,
        float(parameters["tau"]),
        float(parameters["background_df"]),
    )


@njit(cache=True)
def _forward_log_likelihood_numba(
    emissions: np.ndarray,
    transition: np.ndarray,
    initial: np.ndarray,
) -> float:
    n_positions, n_states = emissions.shape
    log_transition = np.log(np.maximum(transition, 1e-300))
    previous = np.empty(n_states, dtype=np.float64)
    current = np.empty(n_states, dtype=np.float64)
    scratch = np.empty(n_states, dtype=np.float64)

    for state in range(n_states):
        previous[state] = math.log(max(initial[state], 1e-300)) + emissions[0, state]

    for position in range(1, n_positions):
        for destination in range(n_states):
            for source in range(n_states):
                scratch[source] = previous[source] + log_transition[source, destination]
            current[destination] = emissions[position, destination] + _logsumexp_1d(scratch)
        temporary = previous
        previous = current
        current = temporary

    return _logsumexp_1d(previous)


@njit(cache=True)
def _forward_backward_numba(
    emissions: np.ndarray,
    transition: np.ndarray,
    initial: np.ndarray,
) -> Tuple[float, np.ndarray]:
    n_positions, n_states = emissions.shape
    log_transition = np.log(np.maximum(transition, 1e-300))
    alpha = np.empty((n_positions, n_states), dtype=np.float64)
    beta = np.zeros((n_positions, n_states), dtype=np.float64)
    scratch = np.empty(n_states, dtype=np.float64)

    for state in range(n_states):
        alpha[0, state] = math.log(max(initial[state], 1e-300)) + emissions[0, state]

    for position in range(1, n_positions):
        for destination in range(n_states):
            for source in range(n_states):
                scratch[source] = alpha[position - 1, source] + log_transition[source, destination]
            alpha[position, destination] = emissions[position, destination] + _logsumexp_1d(scratch)

    log_likelihood = _logsumexp_1d(alpha[n_positions - 1])

    for position in range(n_positions - 2, -1, -1):
        for source in range(n_states):
            for destination in range(n_states):
                scratch[destination] = (
                    log_transition[source, destination]
                    + emissions[position + 1, destination]
                    + beta[position + 1, destination]
                )
            beta[position, source] = _logsumexp_1d(scratch)

    posterior = np.empty((n_positions, n_states), dtype=np.float64)
    for position in range(n_positions):
        row_sum = 0.0
        for state in range(n_states):
            value = math.exp(alpha[position, state] + beta[position, state] - log_likelihood)
            posterior[position, state] = value
            row_sum += value
        if row_sum <= 0.0 or not np.isfinite(row_sum):
            for state in range(n_states):
                posterior[position, state] = 1.0 / n_states
        else:
            for state in range(n_states):
                posterior[position, state] /= row_sum
    return log_likelihood, posterior


def forward_backward(
    emissions: np.ndarray,
    transition: np.ndarray,
    initial: np.ndarray,
) -> Tuple[float, np.ndarray]:
    return _forward_backward_numba(
        np.ascontiguousarray(emissions, dtype=np.float64),
        np.ascontiguousarray(transition, dtype=np.float64),
        np.ascontiguousarray(initial, dtype=np.float64),
    )


@njit(cache=True)
def _viterbi_numba(
    emissions: np.ndarray,
    transition: np.ndarray,
    initial: np.ndarray,
) -> np.ndarray:
    n_positions, n_states = emissions.shape
    log_transition = np.log(np.maximum(transition, 1e-300))
    score = np.empty((n_positions, n_states), dtype=np.float64)
    traceback = np.empty((n_positions, n_states), dtype=np.int64)

    for state in range(n_states):
        score[0, state] = math.log(max(initial[state], 1e-300)) + emissions[0, state]
        traceback[0, state] = -1

    for position in range(1, n_positions):
        for destination in range(n_states):
            best_source = 0
            best_score = score[position - 1, 0] + log_transition[0, destination]
            for source in range(1, n_states):
                candidate = score[position - 1, source] + log_transition[source, destination]
                if candidate > best_score:
                    best_score = candidate
                    best_source = source
            score[position, destination] = emissions[position, destination] + best_score
            traceback[position, destination] = best_source

    path = np.empty(n_positions, dtype=np.int64)
    best_final = 0
    for state in range(1, n_states):
        if score[n_positions - 1, state] > score[n_positions - 1, best_final]:
            best_final = state
    path[n_positions - 1] = best_final
    for position in range(n_positions - 2, -1, -1):
        path[position] = traceback[position + 1, path[position + 1]]
    return path


def viterbi(
    emissions: np.ndarray,
    transition: np.ndarray,
    initial: np.ndarray,
) -> np.ndarray:
    return _viterbi_numba(
        np.ascontiguousarray(emissions, dtype=np.float64),
        np.ascontiguousarray(transition, dtype=np.float64),
        np.ascontiguousarray(initial, dtype=np.float64),
    )

def inverse_bounded_shift(value: float, lower: float, upper: float) -> float:
    proportion = (value - lower) / (upper - lower)
    proportion = float(np.clip(proportion, 1e-6, 1 - 1e-6))
    return math.log(proportion / (1 - proportion))


def unpack_parameters(
    theta: np.ndarray,
    model: str,
    args: argparse.Namespace,
) -> Dict[str, float]:
    i = 0
    mu_bg = float(theta[i]); i += 1
    sigma_bg = float(np.exp(theta[i])); i += 1
    tau = float(np.exp(theta[i])); i += 1

    def bounded_shift(raw: float) -> float:
        probability = 1.0 / (1.0 + np.exp(-raw))
        return (
            args.min_loh_shift
            + (args.max_loh_shift - args.min_loh_shift) * probability
        )

    mu_pos = math.nan
    mu_neg = math.nan
    if model in {"BG_POS", "BG_POS_NEG"}:
        mu_pos = bounded_shift(float(theta[i])); i += 1
    if model in {"BG_NEG", "BG_POS_NEG"}:
        mu_neg = -bounded_shift(float(theta[i])); i += 1

    sigma_pos = math.nan
    sigma_neg = math.nan
    if model in {"BG_POS", "BG_POS_NEG"}:
        sigma_pos = float(np.exp(theta[i])); i += 1
    if model in {"BG_NEG", "BG_POS_NEG"}:
        sigma_neg = float(np.exp(theta[i])); i += 1

    duration_bg = math.nan
    duration_loh = math.nan
    if model != "BG":
        duration_bg = 1.0 + float(np.exp(theta[i])); i += 1
        duration_loh = 1.0 + float(np.exp(theta[i])); i += 1

    return {
        "mu_bg": mu_bg,
        "sigma_bg": sigma_bg,
        "tau": tau,
        "background_df": args.background_df,
        "mu_pos": mu_pos,
        "mu_neg": mu_neg,
        "sigma_pos": sigma_pos,
        "sigma_neg": sigma_neg,
        "duration_bg": duration_bg,
        "duration_loh": duration_loh,
    }


def initial_theta(
    model: str,
    initial_shift: float,
    initial_bg_duration: float,
    background_center: float,
    background_scale: float,
    args: argparse.Namespace,
) -> np.ndarray:
    values = [
        background_center,
        math.log(max(background_scale, 0.01)),
        math.log(max(background_scale, 0.01)),
    ]
    raw_shift = inverse_bounded_shift(
        initial_shift, args.min_loh_shift, args.max_loh_shift
    )

    if model in {"BG_POS", "BG_POS_NEG"}:
        values.append(raw_shift)
    if model in {"BG_NEG", "BG_POS_NEG"}:
        values.append(raw_shift)
    if model in {"BG_POS", "BG_POS_NEG"}:
        values.append(math.log(max(background_scale, 0.03)))
    if model in {"BG_NEG", "BG_POS_NEG"}:
        values.append(math.log(max(background_scale, 0.03)))
    if model != "BG":
        values.append(math.log(initial_bg_duration - 1.0))
        values.append(math.log(args.initial_loh_duration_bins - 1.0))
    return np.asarray(values, dtype=float)


def optimizer_bounds(model: str) -> List[Tuple[float, float]]:
    bounds = [
        (-0.20, 0.20),
        (math.log(0.002), math.log(0.5)),
        (math.log(0.002), math.log(1.0)),
    ]
    if model in {"BG_POS", "BG_POS_NEG"}:
        bounds.append((-14.0, 14.0))
    if model in {"BG_NEG", "BG_POS_NEG"}:
        bounds.append((-14.0, 14.0))
    if model in {"BG_POS", "BG_POS_NEG"}:
        bounds.append((math.log(0.002), math.log(0.5)))
    if model in {"BG_NEG", "BG_POS_NEG"}:
        bounds.append((math.log(0.002), math.log(0.5)))
    if model != "BG":
        bounds.extend([
            (math.log(0.01), math.log(1e6 - 1.0)),
            (math.log(0.01), math.log(1e5 - 1.0)),
        ])
    return bounds


def parameter_count(model: str) -> int:
    return {
        "BG": 3,
        "BG_POS": 7,
        "BG_NEG": 7,
        "BG_POS_NEG": 9,
    }[model]


def _duration_bounds_bins(model: str) -> Tuple[float, float]:
    """Upper bounds (in bins) for duration_bg and duration_loh, derived
    directly from optimizer_bounds so this can never drift out of sync with
    the actual constraint the optimizer is fit under. BG has no duration
    parameters, so both bounds are reported as infinite."""
    if model == "BG":
        return math.inf, math.inf
    bounds = optimizer_bounds(model)
    duration_bg_log_upper = bounds[-2][1]
    duration_loh_log_upper = bounds[-1][1]
    return (
        1.0 + math.exp(duration_bg_log_upper),
        1.0 + math.exp(duration_loh_log_upper),
    )


def _is_duration_pinned(value: float, upper_bound_bins: float, log_tolerance: float = 0.05) -> bool:
    """True if a fitted duration sits within log_tolerance (natural-log
    units) of the optimizer's upper bound. L-BFGS-B's line search rarely
    lands on the exact floating-point boundary, so an exact equality check
    would miss near-boundary pins; comparing in log space matches how the
    duration parameters are actually optimized (they're parameterized as
    1 + exp(theta))."""
    if not math.isfinite(value) or value <= 1.0 or not math.isfinite(upper_bound_bins):
        return False
    return math.log(value - 1.0) >= math.log(upper_bound_bins - 1.0) - log_tolerance


def chromosome_arrays(data: pd.DataFrame) -> List[Tuple[str, np.ndarray, np.ndarray]]:
    arrays = []
    for chrom, chromosome in data.groupby("chrom", sort=False):
        chromosome = chromosome.sort_values("bin_start")
        arrays.append((
            str(chrom),
            chromosome["observation"].to_numpy(float),
            chromosome["n_sites_effective"].to_numpy(float),
        ))
    return arrays


def total_log_likelihood(
    sequences: List[Tuple[str, np.ndarray, np.ndarray]],
    model: str,
    parameters: Dict[str, float],
) -> float:
    states = states_for_model(model)

    if model == "BG":
        transition = np.ones((1, 1), dtype=float)
        initial = np.ones(1, dtype=float)
    else:
        transition = transition_matrix(
            states,
            parameters["duration_bg"],
            parameters["duration_loh"],
        )
        initial = stationary_distribution(transition)

    total = 0.0
    for _, observations, n_sites in sequences:
        emissions = hybrid_log_emissions(
            observations, n_sites, states, parameters
        )
        likelihood = _forward_log_likelihood_numba(
            np.ascontiguousarray(emissions, dtype=np.float64),
            np.ascontiguousarray(transition, dtype=np.float64),
            np.ascontiguousarray(initial, dtype=np.float64),
        )
        total += likelihood
    return float(total)


def _sanitized_warm_start_duration(
    fit: Fit,
    which: str,
    fallback: float,
) -> float:
    """Return a fitted duration for warm-start averaging only if it isn't
    pinned at the optimizer's boundary; a pinned duration reflects a
    boundary artifact (the optimizer wanting to push further than allowed),
    not a real estimate. Averaging it in directly can otherwise produce a
    nonsensical warm start -- observed in practice: a BG_POS fit's
    duration_bg pinned at the 1,000,000-bin ceiling, averaged with a normal
    ~286-bin BG_NEG estimate, produced a ~500,000-bin BG_POS_NEG starting
    point instead of something in the same ballpark as either input."""
    value = fit.dur_bg if which == "bg" else fit.dur_loh
    upper_bg, upper_loh = _duration_bounds_bins(fit.model)
    upper = upper_bg if which == "bg" else upper_loh
    if not math.isfinite(value) or _is_duration_pinned(value, upper):
        return fallback
    return value


def theta_from_fits(
    positive_fit: Fit,
    negative_fit: Fit,
    background_center: float,
    background_scale: float,
    args: argparse.Namespace,
) -> np.ndarray:
    """Construct a three-state warm start from fitted one-direction models."""
    mu_pos = positive_fit.mu_pos if np.isfinite(positive_fit.mu_pos) else 0.30
    mu_neg = abs(negative_fit.mu_neg) if np.isfinite(negative_fit.mu_neg) else 0.30

    # Fall back to the middle of the user-supplied duration grid (rather
    # than an arbitrary constant) if a fitted duration can't be trusted.
    duration_grid = sorted(args.initial_bg_duration_grid)
    fallback_dur_bg = duration_grid[len(duration_grid) // 2]
    fallback_dur_loh = args.initial_loh_duration_bins

    safe_pos_dur_bg = _sanitized_warm_start_duration(positive_fit, "bg", fallback_dur_bg)
    safe_neg_dur_bg = _sanitized_warm_start_duration(negative_fit, "bg", fallback_dur_bg)
    safe_pos_dur_loh = _sanitized_warm_start_duration(positive_fit, "loh", fallback_dur_loh)
    safe_neg_dur_loh = _sanitized_warm_start_duration(negative_fit, "loh", fallback_dur_loh)

    values = [
        float(np.mean([positive_fit.mu_bg, negative_fit.mu_bg])),
        math.log(max(float(np.mean([positive_fit.sigma_bg, negative_fit.sigma_bg])), 0.002)),
        math.log(max(float(np.mean([positive_fit.tau, negative_fit.tau])), 0.002)),
        inverse_bounded_shift(mu_pos, args.min_loh_shift, args.max_loh_shift),
        inverse_bounded_shift(mu_neg, args.min_loh_shift, args.max_loh_shift),
        math.log(max(positive_fit.sigma_pos, 0.002)),
        math.log(max(negative_fit.sigma_neg, 0.002)),
        math.log(max(float(np.mean([safe_pos_dur_bg, safe_neg_dur_bg])) - 1.0, 0.01)),
        math.log(max(float(np.mean([safe_pos_dur_loh, safe_neg_dur_loh])) - 1.0, 0.01)),
    ]
    return np.asarray(values, dtype=float)


def _make_fit(
    model: str,
    result,
    initial_shift: float,
    initial_bg_duration: float,
    start_source: str,
    elapsed: float,
    n_observed: int,
    args: argparse.Namespace,
) -> Fit:
    parameters = unpack_parameters(result.x, model, args)
    likelihood = -float(result.fun)
    p = parameter_count(model)
    bic = (
        -2.0 * likelihood + p * math.log(max(n_observed, 1))
        if np.isfinite(likelihood) else math.inf
    )
    states = states_for_model(model)
    if model == "BG":
        transition = np.ones((1, 1), dtype=float)
        initial = np.ones(1, dtype=float)
    else:
        transition = transition_matrix(
            states, parameters["duration_bg"], parameters["duration_loh"]
        )
        initial = stationary_distribution(transition)
    return Fit(
        model=model,
        states=states,
        ll=likelihood,
        bic=bic,
        p=p,
        mu_bg=parameters["mu_bg"],
        sigma_bg=parameters["sigma_bg"],
        tau=parameters["tau"],
        mu_pos=parameters["mu_pos"],
        mu_neg=parameters["mu_neg"],
        sigma_pos=parameters["sigma_pos"],
        sigma_neg=parameters["sigma_neg"],
        dur_bg=parameters["duration_bg"],
        dur_loh=parameters["duration_loh"],
        transition=transition,
        initial=initial,
        converged=bool(result.success) and np.isfinite(likelihood),
        message=str(result.message),
        nit=int(getattr(result, "nit", -1)),
        initial_shift=float(initial_shift),
        initial_bg_duration=float(initial_bg_duration),
        start_source=start_source,
        elapsed_seconds=float(elapsed),
        nfev=int(getattr(result, "nfev", -1)),
        njev=int(getattr(result, "njev", -1)),
    )


def fit_model(
    data: pd.DataFrame,
    model: str,
    args: argparse.Namespace,
    model_index: int,
    model_count: int,
    positive_fit: Fit | None = None,
    negative_fit: Fit | None = None,
) -> Fit:
    observed = data["observation"].dropna().to_numpy(float)
    center = float(np.median(observed))
    deviations = np.abs(observed - center)
    cutoff = np.quantile(deviations, 0.90)
    trimmed = observed[deviations <= cutoff]
    background_center = float(np.median(trimmed))
    background_scale = robust_scale(trimmed)
    sequences = chromosome_arrays(data)
    n_observed = int(data["observation"].notna().sum())

    def objective(theta: np.ndarray) -> float:
        parameters = unpack_parameters(theta, model, args)
        likelihood = total_log_likelihood(sequences, model, parameters)
        return -likelihood if np.isfinite(likelihood) else 1e100

    progress(args, f"[{model_index}/{model_count}] Fitting {model}")

    if model == "BG":
        theta0 = initial_theta(
            model, args.initial_loh_shifts[0], args.initial_bg_duration_bins,
            background_center, background_scale, args,
        )
        started = time.perf_counter()
        result = minimize(
            objective, theta0, method="L-BFGS-B", bounds=optimizer_bounds(model),
            options={"maxiter": args.maxiter},
        )
        fit = _make_fit(
            model, result, args.initial_loh_shifts[0], math.nan, "single",
            time.perf_counter() - started, n_observed, args,
        )
        progress(args, f"    BG: nit={fit.nit}; nfev={fit.nfev}; logL={fit.ll:.3f}; BIC={fit.bic:.3f}; elapsed={fit.elapsed_seconds:.1f}s")
        if not fit.converged:
            raise RuntimeError(f"BG fit failed: {fit.message}")
        return fit

    starts = []
    for shift in args.initial_loh_shifts:
        for duration in args.initial_bg_duration_grid:
            starts.append((
                initial_theta(model, shift, duration, background_center, background_scale, args),
                shift, duration, "grid",
            ))

    if model == "BG_POS_NEG" and positive_fit is not None and negative_fit is not None:
        warm_theta = theta_from_fits(
            positive_fit, negative_fit, background_center, background_scale, args
        )
        # Report the same sanitized duration theta_from_fits actually used
        # (not a fresh, unsanitized re-average of dur_bg) so the logged
        # "bgD=" value can't show a boundary-pinned artifact that the
        # warm-start theta itself no longer contains.
        duration_grid = sorted(args.initial_bg_duration_grid)
        fallback_dur_bg = duration_grid[len(duration_grid) // 2]
        safe_pos_dur_bg = _sanitized_warm_start_duration(positive_fit, "bg", fallback_dur_bg)
        safe_neg_dur_bg = _sanitized_warm_start_duration(negative_fit, "bg", fallback_dur_bg)
        starts.append((
            warm_theta,
            float(np.mean([positive_fit.mu_pos, abs(negative_fit.mu_neg)])),
            float(np.mean([safe_pos_dur_bg, safe_neg_dur_bg])),
            "warm_from_two_state",
        ))

    progress(
        args,
        f"    prescreening {len(starts)} starts for {args.prescreen_iterations} iterations",
    )
    screened = []
    for index, (theta0, shift, duration, source) in enumerate(starts, start=1):
        started = time.perf_counter()
        result = minimize(
            objective, theta0, method="L-BFGS-B", bounds=optimizer_bounds(model),
            options={"maxiter": args.prescreen_iterations},
        )
        elapsed = time.perf_counter() - started
        score = float(result.fun) if np.isfinite(result.fun) else math.inf
        screened.append((score, result.x.copy(), shift, duration, source, result, elapsed))
        progress(
            args,
            f"      screen {index}/{len(starts)} shift={shift:.3f} bgD={duration:.1f} source={source}; "
            f"nit={getattr(result, 'nit', -1)}; nfev={getattr(result, 'nfev', -1)}; NLL={score:.3f}; elapsed={elapsed:.1f}s",
            verbose_only=True,
        )

    screened.sort(key=lambda item: item[0])
    retained = screened[: min(args.prescreen_keep, len(screened))]
    progress(args, f"    refining top {len(retained)} prescreened starts")

    candidates: List[Fit] = []
    for rank, (_, theta0, shift, duration, source, _, _) in enumerate(retained, start=1):
        started = time.perf_counter()
        result = minimize(
            objective, theta0, method="L-BFGS-B", bounds=optimizer_bounds(model),
            options={"maxiter": args.maxiter},
        )
        fit = _make_fit(
            model, result, shift, duration, source,
            time.perf_counter() - started, n_observed, args,
        )
        candidates.append(fit)
        ratio = fit.nfev / max(fit.nit, 1)
        progress(
            args,
            f"      refine {rank}/{len(retained)} {source}; shift={shift:.3f}; bgD={duration:.1f}; "
            f"{'converged' if fit.converged else 'failed'}; nit={fit.nit}; nfev={fit.nfev}; "
            f"nfev/nit={ratio:.1f}; logL={fit.ll:.3f}; BIC={fit.bic:.3f}; elapsed={fit.elapsed_seconds:.1f}s",
        )

    valid = [fit for fit in candidates if fit.converged]
    if not valid:
        raise RuntimeError(f"All retained starts failed for model {model}")
    best = min(valid, key=lambda fit: fit.bic)
    progress(
        args,
        f"    best {model}: source={best.start_source}; shift={best.initial_shift:.3f}; "
        f"bgD={best.initial_bg_duration:.1f}; BIC={best.bic:.3f}",
    )
    return best

def background_standard_deviation(fit: Fit, args: argparse.Namespace) -> float:
    return fit.sigma_bg * math.sqrt(args.background_df / (args.background_df - 2.0))


def directional_state_metrics(
    fit: Fit,
    direction: str,
    args: argparse.Namespace,
) -> Dict[str, object]:
    if direction == "positive":
        present = fit.model in {"BG_POS", "BG_POS_NEG"}
        mean = fit.mu_pos
        sigma = fit.sigma_pos
    elif direction == "negative":
        present = fit.model in {"BG_NEG", "BG_POS_NEG"}
        mean = fit.mu_neg
        sigma = fit.sigma_neg
    else:
        raise ValueError(direction)

    if not present:
        return {
            "present": False,
            "identifiable": False,
            "reason": "state_absent",
            "shift_magnitude": math.nan,
            "boundary_distance": math.nan,
            "separation": math.nan,
            "state_sigma": math.nan,
            "duration_bg_pinned": False,
            "duration_loh_pinned": False,
        }

    shift_magnitude = abs(mean)
    boundary_distance = shift_magnitude - args.min_loh_shift
    bg_sd = background_standard_deviation(fit, args)
    denominator = math.sqrt(max(bg_sd * bg_sd + sigma * sigma, 1e-12))
    separation = abs(mean - fit.mu_bg) / denominator

    # A duration pinned at the optimizer's ceiling means the optimizer wants
    # to push the background run-length (or the LOH run-length) further
    # than the bound allows -- i.e. it's trying to make this direction's
    # state vanishingly rare. That's a boundary artifact, not a genuine
    # estimate, and should disqualify the state from being called
    # identifiable even if its shift and emission separation look fine.
    duration_bg_upper, duration_loh_upper = _duration_bounds_bins(fit.model)
    duration_bg_pinned = _is_duration_pinned(fit.dur_bg, duration_bg_upper)
    duration_loh_pinned = _is_duration_pinned(fit.dur_loh, duration_loh_upper)

    reasons = []
    if boundary_distance <= args.identifiability_boundary_margin:
        reasons.append("lower_bound_pinned")
    if separation < args.min_state_separation:
        reasons.append("weak_emission_separation")
    if duration_bg_pinned:
        reasons.append("background_duration_pinned")
    if duration_loh_pinned:
        reasons.append("loh_duration_pinned")

    return {
        "present": True,
        "identifiable": len(reasons) == 0,
        "reason": "identifiable" if not reasons else ";".join(reasons),
        "shift_magnitude": shift_magnitude,
        "boundary_distance": boundary_distance,
        "separation": separation,
        "state_sigma": sigma,
        "duration_bg_pinned": duration_bg_pinned,
        "duration_loh_pinned": duration_loh_pinned,
    }


def model_identifiability(fit: Fit, args: argparse.Namespace) -> Tuple[bool, str]:
    if fit.model == "BG":
        return True, "background_only"
    reasons = []
    if fit.model in {"BG_POS", "BG_POS_NEG"}:
        metrics = directional_state_metrics(fit, "positive", args)
        if not metrics["identifiable"]:
            reasons.append(f"positive:{metrics['reason']}")
    if fit.model in {"BG_NEG", "BG_POS_NEG"}:
        metrics = directional_state_metrics(fit, "negative", args)
        if not metrics["identifiable"]:
            reasons.append(f"negative:{metrics['reason']}")
    return (len(reasons) == 0, "identifiable" if not reasons else "|".join(reasons))


def select_model(
    fits: Sequence[Fit],
    args: argparse.Namespace,
) -> Tuple[Fit, Fit, str]:
    background = next(fit for fit in fits if fit.model == "BG")
    raw_best = min(fits, key=lambda fit: fit.bic)

    if args.bic_only_selection:
        selected = raw_best
        reason = "lowest_BIC_bic_only_selection"
    else:
        eligible = []
        for fit in fits:
            identifiable, _ = model_identifiability(fit, args)
            if identifiable:
                eligible.append(fit)
        selected = min(eligible, key=lambda fit: fit.bic)
        if selected.model == raw_best.model:
            reason = "lowest_BIC_among_identifiable_models"
        else:
            raw_ok, raw_reason = model_identifiability(raw_best, args)
            reason = (
                f"raw_best_{raw_best.model}_rejected:{raw_reason};"
                f"selected_{selected.model}_lowest_BIC_identifiable"
            )

    if selected.model != "BG":
        bic_improvement = background.bic - selected.bic
        if bic_improvement < args.model_bic_delta:
            selected = background
            reason = (
                f"directional_BIC_improvement_below_{args.model_bic_delta:g}"
            )
    return selected, raw_best, reason


def infer_posteriors(
    data: pd.DataFrame,
    fit: Fit,
    args: argparse.Namespace,
) -> pd.DataFrame:
    output = []
    chromosomes = list(data.groupby("chrom", sort=False))
    for chromosome_index, (chrom, chromosome) in enumerate(chromosomes, start=1):
        progress(
            args,
            f"Posterior {chromosome_index}/{len(chromosomes)}: {chrom}",
            verbose_only=True,
        )
        chromosome = chromosome.sort_values("bin_start").copy()
        parameters = {
            "mu_bg": fit.mu_bg,
            "sigma_bg": fit.sigma_bg,
            "tau": fit.tau,
            "background_df": args.background_df,
            "mu_pos": fit.mu_pos,
            "mu_neg": fit.mu_neg,
            "sigma_pos": fit.sigma_pos,
            "sigma_neg": fit.sigma_neg,
        }
        emissions = hybrid_log_emissions(
            chromosome["observation"].to_numpy(float),
            chromosome["n_sites_effective"].to_numpy(float),
            fit.states,
            parameters,
        )
        _, posterior = forward_backward(
            emissions, fit.transition, fit.initial
        )
        path = viterbi(emissions, fit.transition, fit.initial)

        for state_index, state in enumerate(fit.states):
            chromosome[f"posterior_{state}"] = posterior[:, state_index]
        for state in ["BG", "A_MORE_HOMOZYGOUS", "B_MORE_HOMOZYGOUS"]:
            column = f"posterior_{state}"
            if column not in chromosome.columns:
                chromosome[column] = 0.0

        chromosome["posterior_directional_loh"] = (
            chromosome["posterior_A_MORE_HOMOZYGOUS"]
            + chromosome["posterior_B_MORE_HOMOZYGOUS"]
        )
        chromosome["viterbi_state"] = [fit.states[index] for index in path]
        chromosome["fitted_model"] = fit.model
        output.append(chromosome)

    return pd.concat(output, ignore_index=True)


def contiguous_true_runs(mask: pd.Series) -> pd.Series:
    return (mask != mask.shift(fill_value=False)).cumsum()


def missing_run_statistics(run: pd.DataFrame) -> Tuple[int, int]:
    """Return missing-bin count and longest consecutive missing span in bp."""
    missing = run["is_missing_emission"].astype(bool).to_numpy()
    if not missing.any():
        return 0, 0

    widths = (
        run["bin_end"].to_numpy(dtype=int)
        - run["bin_start"].to_numpy(dtype=int)
    )
    n_missing = int(missing.sum())
    max_gap_bp = 0
    gap_bp = 0

    for is_missing, width in zip(missing, widths):
        if is_missing:
            gap_bp += int(width)
            max_gap_bp = max(max_gap_bp, gap_bp)
        else:
            gap_bp = 0

    return n_missing, int(max_gap_bp)


def refine_posterior_run(
    run: pd.DataFrame,
    max_missing_gap_bp: int,
) -> List[pd.DataFrame]:
    """Trim unsupported ends and split at long internal missing-emission gaps.

    Short internal missing intervals are retained because the HMM may reasonably
    carry a strongly supported state across them. Long missing intervals are
    excluded from the reported coordinates and separate the flanking evidence
    into distinct track fragments.
    """
    run = run.sort_values("bin_start").reset_index(drop=True).copy()
    informative = ~run["is_missing_emission"].astype(bool).to_numpy()

    if not informative.any():
        return []

    first = int(np.flatnonzero(informative)[0])
    last = int(np.flatnonzero(informative)[-1])
    trimmed = run.iloc[first:last + 1].reset_index(drop=True)

    missing = trimmed["is_missing_emission"].astype(bool).to_numpy()
    widths = (
        trimmed["bin_end"].to_numpy(dtype=int)
        - trimmed["bin_start"].to_numpy(dtype=int)
    )

    long_gaps: List[Tuple[int, int]] = []
    index = 0
    while index < len(trimmed):
        if not missing[index]:
            index += 1
            continue

        gap_start = index
        gap_bp = 0
        while index < len(trimmed) and missing[index]:
            gap_bp += int(widths[index])
            index += 1
        gap_end = index

        if gap_bp > max_missing_gap_bp:
            long_gaps.append((gap_start, gap_end))

    if not long_gaps:
        return [trimmed]

    fragments: List[pd.DataFrame] = []
    fragment_start = 0
    for gap_start, gap_end in long_gaps:
        if gap_start > fragment_start:
            fragment = trimmed.iloc[fragment_start:gap_start].copy()
            if len(fragment):
                fragments.append(fragment.reset_index(drop=True))
        fragment_start = gap_end

    if fragment_start < len(trimmed):
        fragment = trimmed.iloc[fragment_start:].copy()
        if len(fragment):
            fragments.append(fragment.reset_index(drop=True))

    # Long gaps are composed entirely of missing bins, so each nonempty
    # flanking fragment starts and ends with an informative bin.
    return fragments


def call_tracks(
    bins: pd.DataFrame,
    fit: Fit,
    args: argparse.Namespace,
) -> pd.DataFrame:
    records = []
    state_definitions = [
        (
            "A_MORE_HOMOZYGOUS",
            "posterior_A_MORE_HOMOZYGOUS",
            "sample_a",
        ),
        (
            "B_MORE_HOMOZYGOUS",
            "posterior_B_MORE_HOMOZYGOUS",
            "sample_b",
        ),
    ]

    for chrom, chromosome in bins.groupby("chrom", sort=False):
        chromosome = chromosome.sort_values("bin_start").copy()

        for state, posterior_column, focal_side in state_definitions:
            qualifying = (
                chromosome[posterior_column] >= args.posterior_threshold
            )
            if not qualifying.any():
                continue

            run_ids = contiguous_true_runs(qualifying)
            for _, raw_run in chromosome[qualifying].groupby(
                run_ids[qualifying], sort=False
            ):
                refined_runs = refine_posterior_run(
                    raw_run,
                    args.max_missing_gap_bp,
                )

                for run in refined_runs:
                    start = int(run["bin_start"].min())
                    end = int(run["bin_end"].max())
                    span_bp = end - start
                    if span_bp < args.min_track_bp:
                        continue

                    informative_mask = ~run["is_missing_emission"]
                    informative_bp = int((
                        run.loc[informative_mask, "bin_end"]
                        - run.loc[informative_mask, "bin_start"]
                    ).sum())
                    informative_fraction = (
                        informative_bp / span_bp if span_bp > 0 else 0.0
                    )
                    if informative_fraction < args.min_informative_fraction:
                        continue

                    n_missing_bins, max_missing_gap_bp = (
                        missing_run_statistics(run)
                    )

                    focal_sample = str(run.iloc[0][focal_side])
                    state_mean = (
                        fit.mu_pos
                        if state == "A_MORE_HOMOZYGOUS"
                        else abs(fit.mu_neg)
                    )
                    state_sigma = (
                        fit.sigma_pos
                        if state == "A_MORE_HOMOZYGOUS"
                        else fit.sigma_neg
                    )
                    records.append({
                        "lineage": str(run.iloc[0]["lineage"]),
                        "sample_a": str(run.iloc[0]["sample_a"]),
                        "sample_b": str(run.iloc[0]["sample_b"]),
                        "chrom": str(chrom),
                        "start": start,
                        "end": end,
                        "span_bp": span_bp,
                        "state": state,
                        "more_homozygous_sample": focal_sample,
                        "mean_posterior": float(run[posterior_column].mean()),
                        "minimum_posterior": float(run[posterior_column].min()),
                        "n_posterior_bins": int(len(run)),
                        "informative_bp": informative_bp,
                        "informative_fraction": informative_fraction,
                        "n_missing_bins": n_missing_bins,
                        "max_missing_gap_bp": max_missing_gap_bp,
                        "fitted_model": fit.model,
                        "fitted_mu_bg": fit.mu_bg,
                        "fitted_loh_shift": state_mean,
                        "background_scale_t": fit.sigma_bg,
                        "background_df": args.background_df,
                        "state_sigma": state_sigma,
                        "loh_sigma": state_sigma,
                        "sigma_pos": fit.sigma_pos,
                        "sigma_neg": fit.sigma_neg,
                        "mean_duration_bg_bins": fit.dur_bg,
                        "mean_duration_loh_bins": fit.dur_loh,
                        "mean_duration_bg_bp": (
                            fit.dur_bg * args.window_bp
                            if np.isfinite(fit.dur_bg) else math.nan
                        ),
                        "mean_duration_loh_bp": (
                            fit.dur_loh * args.window_bp
                            if np.isfinite(fit.dur_loh) else math.nan
                        ),
                    })

    return pd.DataFrame(records)


def posterior_run_diagnostics(
    bins: pd.DataFrame,
    fit: Fit,
    args: argparse.Namespace,
) -> pd.DataFrame:
    rows = []
    for direction, state, posterior_column in [
        ("positive", "A_MORE_HOMOZYGOUS", "posterior_A_MORE_HOMOZYGOUS"),
        ("negative", "B_MORE_HOMOZYGOUS", "posterior_B_MORE_HOMOZYGOUS"),
    ]:
        all_run_lengths = []
        occupied_bins = 0
        missing_occupied_bins = 0
        maximum_posterior = float(bins[posterior_column].max())
        for _, chromosome in bins.groupby("chrom", sort=False):
            chromosome = chromosome.sort_values("bin_start")
            occupied = chromosome[posterior_column] >= args.posterior_threshold
            occupied_bins += int(occupied.sum())
            missing_occupied_bins += int(
                (occupied & chromosome["is_missing_emission"]).sum()
            )
            if occupied.any():
                run_ids = contiguous_true_runs(occupied)
                all_run_lengths.extend(
                    int(len(run))
                    for _, run in chromosome[occupied].groupby(
                        run_ids[occupied], sort=False
                    )
                )

        metrics = directional_state_metrics(fit, direction, args)
        rows.append({
            "model": fit.model,
            "state": state,
            "state_present": metrics["present"],
            "state_identifiable": metrics["identifiable"],
            "identifiability_reason": metrics["reason"],
            "fitted_shift_magnitude": metrics["shift_magnitude"],
            "distance_from_lower_bound": metrics["boundary_distance"],
            "emission_separation": metrics["separation"],
            "state_sigma": metrics["state_sigma"],
            "posterior_threshold": args.posterior_threshold,
            "maximum_posterior": maximum_posterior,
            "occupied_bins": occupied_bins,
            "occupied_bp": occupied_bins * args.window_bp,
            "n_posterior_runs": len(all_run_lengths),
            "median_run_bins": (
                float(np.median(all_run_lengths)) if all_run_lengths else 0.0
            ),
            "median_run_bp": (
                float(np.median(all_run_lengths)) * args.window_bp
                if all_run_lengths else 0.0
            ),
            "missing_occupied_fraction": (
                missing_occupied_bins / occupied_bins
                if occupied_bins > 0 else 0.0
            ),
        })
    return pd.DataFrame(rows)


def model_comparison_table(
    fits: Sequence[Fit],
    background_bic: float,
    args: argparse.Namespace,
) -> pd.DataFrame:
    rows = []
    for fit in fits:
        pos = directional_state_metrics(fit, "positive", args)
        neg = directional_state_metrics(fit, "negative", args)
        identifiable, identifiability_reason = model_identifiability(fit, args)
        rows.append({
            "model": fit.model,
            "states": ",".join(fit.states),
            "log_likelihood": fit.ll,
            "bic": fit.bic,
            "delta_bic_vs_bg": fit.bic - background_bic,
            "n_parameters": fit.p,
            "model_identifiable": identifiable,
            "model_identifiability_reason": identifiability_reason,
            "converged": fit.converged,
            "optimizer_message": fit.message,
            "iterations": fit.nit,
            "initial_shift": fit.initial_shift,
            "initial_bg_duration": fit.initial_bg_duration,
            "start_source": fit.start_source,
            "elapsed_seconds": fit.elapsed_seconds,
            "nfev": fit.nfev,
            "njev": fit.njev,
            "nfev_per_iteration": fit.nfev / max(fit.nit, 1),
            "mu_bg": fit.mu_bg,
            "background_scale_t": fit.sigma_bg,
            "background_df": args.background_df,
            "background_sd": background_standard_deviation(fit, args),
            "tau": fit.tau,
            "mu_pos": fit.mu_pos,
            "mu_neg": fit.mu_neg,
            "sigma_pos": fit.sigma_pos,
            "sigma_neg": fit.sigma_neg,
            "positive_identifiable": pos["identifiable"],
            "positive_reason": pos["reason"],
            "positive_separation": pos["separation"],
            "positive_duration_bg_pinned": pos["duration_bg_pinned"],
            "positive_duration_loh_pinned": pos["duration_loh_pinned"],
            "negative_identifiable": neg["identifiable"],
            "negative_reason": neg["reason"],
            "negative_separation": neg["separation"],
            "negative_duration_bg_pinned": neg["duration_bg_pinned"],
            "negative_duration_loh_pinned": neg["duration_loh_pinned"],
            "mean_duration_bg_bins": fit.dur_bg,
            "mean_duration_loh_bins": fit.dur_loh,
            "mean_duration_bg_bp": (
                fit.dur_bg * args.window_bp
                if np.isfinite(fit.dur_bg) else math.nan
            ),
            "mean_duration_loh_bp": (
                fit.dur_loh * args.window_bp
                if np.isfinite(fit.dur_loh) else math.nan
            ),
        })
    return pd.DataFrame(rows).sort_values("bic").reset_index(drop=True)


def warm_numba(args: argparse.Namespace) -> None:
    """Compile Numba kernels once before timed model fitting begins."""
    progress(args, "Warming Numba HMM kernels (one-time compilation)")
    start = time.perf_counter()
    observations = np.array([0.0, np.nan, 0.2], dtype=np.float64)
    n_sites = np.array([10.0, 0.0, 20.0], dtype=np.float64)
    means = np.array([0.0, 0.25], dtype=np.float64)
    scales = np.array([0.05, 0.05], dtype=np.float64)
    emissions = _hybrid_log_emissions_numba(
        observations, n_sites, means, scales, 0.05, args.background_df
    )
    transition = np.array([[0.99, 0.01], [0.15, 0.85]], dtype=np.float64)
    initial = np.array([0.9, 0.1], dtype=np.float64)
    _forward_log_likelihood_numba(emissions, transition, initial)
    _forward_backward_numba(emissions, transition, initial)
    _viterbi_numba(emissions, transition, initial)
    progress(args, f"Numba kernels ready in {time.perf_counter() - start:.1f}s")


def main() -> None:
    args = parse_args()
    total_start = time.perf_counter()
    progress(args, f"fit_loh_hmm_v{SCRIPT_VERSION}")
    warm_numba(args)
    progress(args, f"Reading {args.directional_bins}")

    frame = pd.read_csv(
        args.directional_bins,
        sep="\t",
        compression="infer",
        low_memory=False,
    )
    sample_a = str(args.sample_a)
    sample_b = str(args.sample_b)

    direct = (
        (frame["sample_a"].astype(str) == sample_a)
        & (frame["sample_b"].astype(str) == sample_b)
    )
    reverse = (
        (frame["sample_a"].astype(str) == sample_b)
        & (frame["sample_b"].astype(str) == sample_a)
    )
    if not direct.any():
        if reverse.any():
            raise ValueError(
                "Pair exists only in reverse order; provide sample order "
                "as stored in the input table."
            )
        raise ValueError(f"Pair not found: {sample_a} vs {sample_b}")

    pair = frame.loc[direct].copy()
    if args.lineage is not None:
        pair = pair[
            pair["lineage"].astype(str) == str(args.lineage)
        ].copy()
        if pair.empty:
            raise ValueError(
                f"No rows remain for lineage {args.lineage!r} and pair "
                f"{sample_a} vs {sample_b}"
            )

    progress(args, "Collapsing duplicate Stage 1 rows")
    collapsed = collapse_stage1_rows(
        pair, args.min_sites_for_emission
    )
    progress(args, "Reconstructing complete fixed-width grid")
    data = reconstruct_fixed_grid(collapsed, args.window_bp)

    usable_bins = int(data["observation"].notna().sum())
    inserted_bins = int(data["grid_inserted_missing"].sum())
    progress(
        args,
        f"Grid bins={len(data):,}; usable emissions={usable_bins:,}; "
        f"inserted missing bins={inserted_bins:,}",
    )
    if usable_bins < 10:
        raise ValueError("Fewer than 10 usable emission bins remain")

    model_names = ["BG", "BG_POS", "BG_NEG", "BG_POS_NEG"]
    background_model = fit_model(data, "BG", args, 1, 4)
    positive_model = fit_model(data, "BG_POS", args, 2, 4)
    negative_model = fit_model(data, "BG_NEG", args, 3, 4)
    three_state_model = fit_model(
        data, "BG_POS_NEG", args, 4, 4,
        positive_fit=positive_model,
        negative_fit=negative_model,
    )
    fits = [background_model, positive_model, negative_model, three_state_model]

    background_fit = next(fit for fit in fits if fit.model == "BG")
    selected, raw_best, selection_reason = select_model(fits, args)

    progress(
        args,
        f"Selected model={selected.model}; reason={selection_reason}",
    )
    progress(args, "Computing posterior probabilities")
    posterior_bins = infer_posteriors(data, selected, args)
    progress(args, "Calling refined posterior-supported tracks")
    track_table = call_tracks(posterior_bins, selected, args)
    diagnostics = posterior_run_diagnostics(
        posterior_bins, selected, args
    )

    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)

    comparison_path = Path(
        f"{args.output_prefix}.hmm_model_comparison.tsv"
    )
    parameters_path = Path(
        f"{args.output_prefix}.hmm_parameters.tsv"
    )
    input_path = Path(
        f"{args.output_prefix}.hmm_input_bins.tsv.gz"
    )
    bins_path = Path(
        f"{args.output_prefix}.hmm_bins.tsv.gz"
    )
    tracks_path = Path(
        f"{args.output_prefix}.hmm_tracks.tsv"
    )
    diagnostics_path = Path(
        f"{args.output_prefix}.hmm_state_diagnostics.tsv"
    )

    comparison = model_comparison_table(
        fits, background_fit.bic, args
    )
    comparison.to_csv(
        comparison_path, sep="\t", index=False, na_rep="NA"
    )

    parameter_rows = [
        ("script_version", SCRIPT_VERSION),
        ("window_bp", args.window_bp),
        ("raw_best_bic_model", raw_best.model),
        ("raw_best_bic", raw_best.bic),
        ("selected_model", selected.model),
        ("selected_reason", selection_reason),
        ("bic_only_selection", args.bic_only_selection),
        ("bic", selected.bic),
        ("mu_bg", selected.mu_bg),
        ("background_scale_t", selected.sigma_bg),
        ("background_df", args.background_df),
        ("background_sd", background_standard_deviation(selected, args)),
        ("tau", selected.tau),
        ("mu_pos", selected.mu_pos),
        ("mu_neg", selected.mu_neg),
        ("sigma_pos", selected.sigma_pos),
        ("sigma_neg", selected.sigma_neg),
        ("identifiability_boundary_margin", args.identifiability_boundary_margin),
        ("min_state_separation", args.min_state_separation),
        ("mean_duration_bg_bins", selected.dur_bg),
        ("mean_duration_loh_bins", selected.dur_loh),
        (
            "mean_duration_bg_bp",
            selected.dur_bg * args.window_bp
            if np.isfinite(selected.dur_bg) else math.nan,
        ),
        (
            "mean_duration_loh_bp",
            selected.dur_loh * args.window_bp
            if np.isfinite(selected.dur_loh) else math.nan,
        ),
        ("positive_identifiable", directional_state_metrics(selected, "positive", args)["identifiable"]),
        ("positive_identifiability_reason", directional_state_metrics(selected, "positive", args)["reason"]),
        ("positive_separation", directional_state_metrics(selected, "positive", args)["separation"]),
        ("negative_identifiable", directional_state_metrics(selected, "negative", args)["identifiable"]),
        ("negative_identifiability_reason", directional_state_metrics(selected, "negative", args)["reason"]),
        ("negative_separation", directional_state_metrics(selected, "negative", args)["separation"]),
        ("posterior_threshold", args.posterior_threshold),
        ("min_track_bp", args.min_track_bp),
        ("min_informative_fraction", args.min_informative_fraction),
        ("max_missing_gap_bp", args.max_missing_gap_bp),
        ("usable_emission_bins", usable_bins),
        ("inserted_missing_bins", inserted_bins),
    ]
    pd.DataFrame(
        parameter_rows, columns=["parameter", "value"]
    ).to_csv(
        parameters_path, sep="\t", index=False, na_rep="NA"
    )

    data.to_csv(
        input_path,
        sep="\t",
        index=False,
        compression="gzip",
        na_rep="NA",
    )
    posterior_bins.to_csv(
        bins_path,
        sep="\t",
        index=False,
        compression="gzip",
        na_rep="NA",
    )
    track_table.to_csv(
        tracks_path, sep="\t", index=False, na_rep="NA"
    )
    diagnostics.to_csv(
        diagnostics_path, sep="\t", index=False, na_rep="NA"
    )

    elapsed_total = time.perf_counter() - total_start
    progress(args, f"Finished in {elapsed_total:.1f}s")
    print(f"Raw best BIC model:   {raw_best.model}")
    print(f"Selected model:       {selected.model}")
    print(f"Selection reason:     {selection_reason}")
    print(f"Usable bins:          {usable_bins:,}")
    print(f"Inserted missing:     {inserted_bins:,}")
    print(f"Refined tracks:       {len(track_table):,}")
    print(f"Elapsed seconds:      {elapsed_total:.1f}")
    print(f"Model comparison:     {comparison_path}")
    print(f"Parameters:           {parameters_path}")
    print(f"Posterior bins:       {bins_path}")
    print(f"Tracks:               {tracks_path}")
    print(f"State diagnostics:    {diagnostics_path}")


if __name__ == "__main__":
    main()
