"""Check the model against the manuscript and optionally rebuild the PDF."""

import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"
PAPER = ROOT / "paper"
CSV = "feasibility_boundaries.csv"


def read_curves(folder):
    with (folder / CSV).open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream))


def check_results():
    subprocess.run([sys.executable, ROOT / "scripts" / "compute_feasibility.py"], check=True)
    rows = read_curves(BUILD)
    if rows != read_curves(PAPER):
        raise SystemExit("Generated curves differ from paper/" + CSV)

    summary = json.loads((BUILD / "feasibility_summary.json").read_text(encoding="utf-8"))
    # Printed T99 values, in million years. The last digit is rounded.
    reported = {
        "reference": 8.07, "old_profile": 7.55, "variation_s_mild": 9.44,
        "variation_s_wide": 18.84, "variation_B": 16.04, "paired_hard": 19.63,
        "paired_easy": 10.37, "age_half": 9.81, "age_all": 13.55, "longer": 13.38,
        "lower_N": 12.63, "greater_cost": 11.37, "greater_depth": 14.89,
        "more_targets": 8.59, "combined_large": 5.43, "floor": 12.26,
        "rare": 19.28, "clustered": 9.59, "half_s": 16.12, "half_B": 12.84,
        "joint_floor": 11.57,
    }
    for case, expected in reported.items():
        lo, hi = summary["scenarios"][case]["q99_myr"]
        if not math.isclose((lo + hi) / 2, expected, abs_tol=.005):
            raise SystemExit(f"{case}: expected T99 near {expected}, got [{lo}, {hi}]")
    for key, value, tolerance in (
        ("births", 37.5e9, 1), ("screens_across", 326, .5), ("screens_high", 14, .5),
        ("width_m", 195, .5), ("snv_per_birth", 60, .5), ("snv_over_window", 2.25e12, .005e12),
        ("useful_origins_per_target", 100.5, .05), ("useful_origins_all_targets", 1.005e6, 500),
        ("mean_wait_myr", 4.44, .005), ("mean_spread_myr", 3.30, .005),
    ):
        if abs(summary["illustration"][key] - value) > tolerance:
            raise SystemExit(f"Check the manuscript illustration for {key}")
    subprocess.run([sys.executable, "-B", ROOT / "scripts" / "test_feasibility.py"], check=True)
    print(f"Verified {len(rows) - 1} curve samples, {len(reported)} times and distribution checks.")


def compile_paper(engine):
    shutil.copyfile(PAPER / "main.tex", BUILD / "main.tex")
    if engine == "tectonic":
        subprocess.run(["tectonic", "--keep-logs", "main.tex"], cwd=BUILD, check=True)
    else:
        for _ in range(2):
            subprocess.run(
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "main.tex"],
                cwd=BUILD, check=True,
            )
    log = (BUILD / "main.log").read_text(encoding="utf-8", errors="replace")
    if any(issue in log for issue in ("undefined references", "undefined citations", "Overfull", "Missing character:")):
        raise SystemExit("TeX layout or reference issue. Inspect build/main.log.")
    print("Review build/main.pdf before replacing whale-transition.pdf.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", choices=["tectonic", "pdflatex"], help="also compile the paper")
    args = parser.parse_args()
    check_results()
    if args.pdf:
        compile_paper(args.pdf)
