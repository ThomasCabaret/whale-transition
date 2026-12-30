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
    # Table of stress tests, in the order printed in section 7.
    reference_ratios = {
        "baseline": 1.14, "half_time": 0.57, "half_population": 0.66,
        "double_depth": 0.57, "double_K": 1.09, "no_SGV": 1.09,
        "double_spatial": 0.91, "half_time_half_population": 0.33,
    }
    for case, expected in reference_ratios.items():
        value = summary["stress_tests"][case]["R"]
        if not math.isclose(value, expected, abs_tol=0.005):
            raise SystemExit(f"{case}: expected R near {expected}, got {value}")
    print(f"Verified {len(rows) - 1} curve samples and all eight stress-test ratios.")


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
    if "undefined references" in log or "undefined citations" in log:
        raise SystemExit("Unresolved references. Inspect build/main.log.")
    print("Review build/main.pdf before replacing whale-transition.pdf.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", choices=["tectonic", "pdflatex"], help="also compile the paper")
    args = parser.parse_args()
    check_results()
    if args.pdf:
        compile_paper(args.pdf)
