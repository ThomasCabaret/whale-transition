#!/usr/bin/env python3
"""Reproduce the feasibility boundary and central/stress-test numbers used in the paper.

This script has no non-standard dependencies. It implements the equations stated
in Appendix B of paper/main.tex.
"""
from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass, asdict, replace
from pathlib import Path


@dataclass(frozen=True)
class Fixed:
    transition_years: float = 15_000_000.0
    generation_years: float = 10.0
    mu_snv: float = 1.11e-8
    global_success_probability: float = 0.99

    @property
    def generations(self) -> float:
        return self.transition_years / self.generation_years


@dataclass(frozen=True)
class Params:
    N: float = 30_000.0
    Ne: float = 30_000.0
    K: float = 10_000.0
    D: float = 50.0
    B: float = 300.0
    s: float = 0.005
    q_sgv: float = 0.50
    spatial_cost: float = 1.50


CENTRAL = Params()


def evaluate(p: Params, fixed: Fixed) -> dict[str, float]:
    k_dn = max(0.0, p.K * (1.0 - p.q_sgv))
    u_b = p.B * fixed.mu_snv / 3.0
    p_est = 1.0 - math.exp(-2.0 * p.s)
    lam = 2.0 * p.N * u_b * p_est

    if k_dn > 0:
        p_target = fixed.global_success_probability ** (1.0 / k_dn)
        c99 = -math.log1p(-p_target)
        t_wait = c99 / lam
    else:
        c99 = 0.0
        t_wait = 0.0

    t_spread = p.spatial_cost * 2.0 * math.log(2.0 * p.Ne) / p.s
    t_required = p.D * (t_wait + t_spread)
    return {
        "available_generations": fixed.generations,
        "de_novo_targets": k_dn,
        "u_b": u_b,
        "p_est": p_est,
        "lambda_est": lam,
        "confidence_constant": c99,
        "wait_generations_per_layer": t_wait,
        "spread_generations_per_layer": t_spread,
        "required_generations": t_required,
        "R": fixed.generations / t_required,
    }


def solve_s(p: Params, fixed: Fixed, target_R: float = 1.0) -> float:
    lo, hi = 1e-7, 0.5
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if evaluate(replace(p, s=mid), fixed)["R"] >= target_R:
            hi = mid
        else:
            lo = mid
    return hi


def solve_B(p: Params, fixed: Fixed, target_R: float = 1.0) -> float:
    lo, hi = 1.0, 1e7
    for _ in range(120):
        mid = math.sqrt(lo * hi)
        if evaluate(replace(p, B=mid), fixed)["R"] >= target_R:
            hi = mid
        else:
            lo = mid
    return hi


def logspace(lo: float, hi: float, n: int):
    a, b = math.log(lo), math.log(hi)
    for i in range(n):
        yield math.exp(a + (b - a) * i / (n - 1))


def main() -> None:
    output = Path(__file__).resolve().parents[1] / "build"
    output.mkdir(exist_ok=True)
    fixed = Fixed()
    half_time = Fixed(transition_years=7_500_000.0)

    boundary_path = output / "feasibility_boundaries.csv"
    with boundary_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["B", "baseline", "half_time", "half_population"])
        for B in logspace(50.0, 2000.0, 100):
            base = replace(CENTRAL, B=B)
            half_pop = replace(base, N=15_000.0, Ne=15_000.0)
            w.writerow([
                f"{B:.8g}",
                f"{100.0 * solve_s(base, fixed):.8g}",
                f"{100.0 * solve_s(base, half_time):.8g}",
                f"{100.0 * solve_s(half_pop, fixed):.8g}",
            ])

    scenarios = {
        "baseline": (CENTRAL, fixed),
        "half_time": (CENTRAL, half_time),
        "half_population": (replace(CENTRAL, N=15_000.0, Ne=15_000.0), fixed),
        "double_depth": (replace(CENTRAL, D=100.0), fixed),
        "double_K": (replace(CENTRAL, K=20_000.0), fixed),
        "no_SGV": (replace(CENTRAL, q_sgv=0.0), fixed),
        "double_spatial": (replace(CENTRAL, spatial_cost=3.0), fixed),
        "half_time_half_population": (
            replace(CENTRAL, N=15_000.0, Ne=15_000.0), half_time
        ),
    }

    out = {
        "fixed": asdict(fixed),
        "central": asdict(CENTRAL),
        "central_evaluation": evaluate(CENTRAL, fixed),
        "stress_tests": {},
    }
    for name, (p, fx) in scenarios.items():
        out["stress_tests"][name] = {
            **evaluate(p, fx),
            "s_required_for_R1": solve_s(p, fx),
            "B_required_for_R1": solve_B(p, fx),
        }

    (output / "feasibility_summary.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8"
    )
    print(json.dumps(out["central_evaluation"], indent=2))
    print(f"Wrote build/{boundary_path.name} and build/feasibility_summary.json")


if __name__ == "__main__":
    main()
