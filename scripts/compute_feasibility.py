"""Completion times for independent targets in successive layers. Python 3.10+."""
from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass, replace
from math import ceil, expm1, log
from pathlib import Path

import numpy as np

BUILD = Path(__file__).resolve().parents[1] / "build"
MU = 1.11e-8
TAIL = 1e-10


@dataclass(frozen=True)
class Group:
    count: int
    B: float
    s: float


@dataclass(frozen=True)
class Case:
    groups: tuple[Group, ...] = (Group(200, 300, .005),)
    layers: int = 50
    N: int = 30_000  # ideal diploid population, Ne = N
    mu: float = MU
    cost: float = 1.5
    generation: float = 10.0   # years
    window: float = 12.5       # million years
    first_stage: tuple[Group, ...] = ()  # optional override for heterogeneous schedules

    @property
    def budget(self):
        return self.window * 1e6 / self.generation


def rates(case, groups=None):
    groups = case.groups if groups is None else groups
    if min(case.layers, case.N, case.mu, case.cost, case.generation, case.window) <= 0:
        raise ValueError("Positive model parameters required")
    if not groups or any(min(g.count, g.s, g.B) <= 0 for g in groups):
        raise ValueError("Positive target counts, effects and sizes required")
    for g in groups:
        rate = 2 * case.N * g.B * case.mu / 3 * (-expm1(-2 * g.s))
        spread = case.cost * 2 * log(2 * case.N) / g.s
        yield g.count, rate, spread


def distribution(case, step=10.0):
    """Return offset, grid width, and CDF of the sum rounded up per layer.

    Remove the maximum deterministic spread before binning. The discarded
    upper tail cannot affect times before its first omitted bin. Its total
    probability is bounded by TAIL using a union bound over all targets.
    """
    if step <= 0:
        raise ValueError("Grid step must be positive")
    schedule = [(case.layers - bool(case.first_stage), list(rates(case)))]
    if case.first_stage:
        schedule.append((1, list(rates(case, case.first_stage))))
    count = sum(reps * sum(n for n, _, _ in groups) for reps, groups in schedule)
    cutoff = log(count / TAIL)
    offset = 0.
    support = 1
    stages = []
    for reps, groups in schedule:
        d = max(delay for _, _, delay in groups)
        width = max(delay - d + cutoff / rate for _, rate, delay in groups)
        bins = max(1, ceil(width / step))
        support += reps * bins
        offset += reps * d
        t = step * np.arange(bins + 1, dtype=float)
        cdf = np.ones_like(t)
        for n, rate, delay in groups:
            cdf *= (-np.expm1(-rate * (t + (d - delay)))) ** n
        stages.append((reps, np.diff(cdf, prepend=0.)))

    size = 1 << (support - 1).bit_length()
    product = 1.
    for reps, pmf in stages:
        product = product * np.fft.rfft(pmf, size) ** reps
    mass = np.fft.irfft(product, size)
    if abs(mass.sum() - 1) > 2 * TAIL or mass.min() < -1e-12:
        raise ArithmeticError("Convolution failed mass check")
    return offset, step, np.cumsum(np.maximum(mass, 0.))


def solve(case, step=10.0):
    offset, h, cdf = distribution(case, step)

    def prob(t):
        k = int((t - offset) // h)
        return float(cdf[min(k, len(cdf)-1)]) if k >= 0 else 0.

    def quantile(p):
        # The omitted tail and rounding are accounted for separately.
        lower = offset + max(0, int(np.searchsorted(cdf, p - TAIL)) - case.layers) * h
        upper = offset + int(np.searchsorted(cdf, p)) * h
        return [lower, upper]

    return {
        "inputs": asdict(case), "budget_generations": case.budget,
        "p_finish": [min(1., prob(case.budget)),
                     min(1., prob(case.budget + h * case.layers) + TAIL)],
        "q50_gen": quantile(.50), "q99_gen": quantile(.99),
        "q99_myr": [x * case.generation / 1e6 for x in quantile(.99)],
    }


def illustration(case, genome_bp=2.7e9):
    """Scale and drift examples for the homogeneous reference case."""
    (n, rate, spread), = rates(case)
    if case.first_stage:
        raise ValueError("Identical stages required for this illustration")
    p = -expm1(-2 * case.groups[0].s)
    births = case.N * case.budget
    snv = 2 * genome_bp * case.mu
    return {
        "births": births,
        "screens_across": case.budget / 3840, "screens_high": case.N / 2160,
        "width_m": case.budget / 3840 * .60,
        "haploid_bp": genome_bp, "snv_per_birth": snv,
        "snv_over_window": snv * births,
        # Stop each target's count at its first establishment, without a deadline.
        "useful_origins_per_target": 1 / p,
        "useful_origins_all_targets": n * case.layers / p,
        "mean_wait_myr": sum(1 / i for i in range(1, n + 1)) / rate
                         * case.layers * case.generation / 1e6,
        "mean_spread_myr": spread * case.layers * case.generation / 1e6,
    }


def cases():
    a = Case()
    # Stress test, not a fitted age-mutation relationship.
    def scaled(years, fraction):
        return MU * (1 - fraction + fraction * years / 21.5)

    return {
        "reference": a,
        # Slowest corner when each B and s can vary by +/-20% independently.
        "joint_floor": replace(a, groups=(Group(200, 240, .004),)),
        "old_profile": replace(a, groups=(Group(100, 300, .005),), window=15),
        "variation_s_mild": replace(a, groups=(Group(100, 300, .004), Group(100, 300, .006))),
        "variation_s_wide": replace(a, groups=(Group(100, 300, .002), Group(100, 300, .008))),
        "variation_B": replace(a, groups=(Group(100, 100, .005), Group(100, 500, .005))),
        "paired_hard": replace(a, groups=(Group(100, 150, .003), Group(100, 450, .007))),
        "paired_easy": replace(a, groups=(Group(100, 150, .007), Group(100, 450, .003))),
        "ten_myr": replace(a, window=10),
        "low_mu": replace(a, mu=.97e-8),
        "age_half": replace(a, mu=scaled(10, .5)),
        "age_all": replace(a, mu=scaled(10, 1)),
        "longer": replace(a, mu=scaled(15, .5), generation=15),
        "lower_N": replace(a, N=15_000),
        "half_B": replace(a, groups=(Group(200, 150, .005),)),
        "half_s": replace(a, groups=(Group(200, 300, .0025),)),
        "greater_cost": replace(a, cost=3.0),
        "greater_depth": replace(a, layers=100, groups=(Group(100, 300, .005),)),
        "more_targets": replace(a, groups=(Group(400, 300, .005),)),
        "combined": replace(a, N=15_000, window=10, mu=scaled(10, .5)),
        "combined_large": replace(a, N=15_000, window=10, mu=scaled(10, .5),
                                  groups=(Group(200, 700, .008),)),
        "clustered": replace(a, groups=(Group(200, 59980/199, .005),),
                             first_stage=(Group(50, 20, .005), Group(150, 59980/199, .005))),
        "rare": replace(a, groups=(Group(1, 20, .005), Group(199, 59980/199, .005))),
        "floor": replace(a, mu=scaled(10, .5), groups=(Group(200, 300, .004),)),
    }


def boundary(case, unit_q, s):
    """B at the 99% threshold, using a unit-rate quantile for equal targets."""
    (n, rate, spread), = rates(replace(case, groups=(Group(200, 1., s),)))
    available = case.budget - case.layers * spread
    return unit_q / (rate * available) if available > 0 else float("inf")


def main():
    BUILD.mkdir(exist_ok=True)
    profiles = cases()
    data = {key: solve(value) for key, value in profiles.items()}
    # A homogeneous total is D*d plus a dimensionless random sum divided by lambda.
    a = profiles["reference"]
    (_, rate, d), = rates(a)
    q = solve(a, step=2.)["q99_gen"]
    unit_q = [(x - a.layers * d) * rate for x in q]
    summary = {"unit_q99": unit_q, "illustration": illustration(a), "scenarios": data}
    for key in ("reference", "age_half", "age_all", "longer", "lower_N"):
        for window in (10, 12.5, 15):
            scenario = replace(profiles[key], window=window)
            data[key].setdefault("p_by_myr", {})[str(window)] = solve(scenario, 5.)["p_finish"]
    (BUILD / "feasibility_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    with (BUILD / "feasibility_boundaries.csv").open("w", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        keys = ["reference", "age_half", "combined"]
        w.writerow(["s_percent", *keys])
        for i in range(20, 101):
            w.writerow([f"{i/100:.2f}", *(f"{boundary(profiles[k], unit_q[1], i/10000):.5f}"
                                          for k in keys)])
    for key, item in data.items():
        lo, hi = item["q99_myr"]
        p, q = item["p_finish"]
        print(f"{key:20}  T99 = [{lo:.4f}, {hi:.4f}] Myr   P = [{p:.5f}, {q:.5f}]")


if __name__ == "__main__":
    main()
