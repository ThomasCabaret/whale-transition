# Is the land-to-whale transition quantitatively feasible under standard population genetics?

**[Read the paper · PDF, 16 pages](whale-transition.pdf)** · [Browse 16 references](REFERENCES.md) · [Inspect the model](scripts/compute_feasibility.py)

How much time would a sequence of adaptive changes take if many changes could arise in parallel, while some had to wait for earlier steps? This paper compares the time available for the transition to aquatic life with the time needed in a simplified population-genetic model.

## Reading the result

The model divides available generations by required generations to obtain **R**. A value of 1 marks the boundary where the two times are equal. For the central assumptions, 15 million years at 10 years per generation give 1.5 million generations. The model requires about 1.32 million, giving **R ≈ 1.14**.

| Scenario | R | Interpretation under the stated assumptions |
| --- | ---: | --- |
| Central profile | 1.14 | The changes fit within the available time. |
| Twice as many adaptive targets | 1.09 | Most targets can be reached in parallel. |
| Twice as many sequential steps | 0.57 | The required time doubles. |
| Half the time and half the population | 0.33 | The required time is about three times the available time. |

The conclusion depends strongly on how many steps must occur in sequence. That number is unknown for ancestral cetaceans. The curves in Figure 1 describe combinations of assumptions that meet the time budget. They do not estimate the probability of the historical transition. Sections 7–8 discuss sensitivity and empirical constraints. Appendices B–E give the equations, evidence and limitations.

## Reproduce the calculations

Use Python 3.10 or newer. The model uses only the standard library. Run from the repository root.

```sh
python build.py
```

This runs the [original calculation](scripts/compute_feasibility.py), compares all 100 rows with the [plot data](paper/feasibility_boundaries.csv) and checks the eight rounded ratios in section 7. A mismatch stops the build. Results are written to two local files.

| File | Contents |
| --- | --- |
| `build/feasibility_boundaries.csv` | Target size B and the threshold selection coefficient for each of three scenarios. The plotted coefficients are percentages. |
| `build/feasibility_summary.json` | Central assumptions, waiting and spread times, and eight scenarios with thresholds for R = 1. Selection coefficients are fractions, so 0.005 means 0.5%. |

For experiments, edit the parameters in `scripts/compute_feasibility.py` and run `python scripts/compute_feasibility.py` directly. This skips the comparisons with the paper. Neither command changes the archived plot data or the published PDF.

## Compile the paper

The [LaTeX source](paper/main.tex) and its CSV sit together so that the paper can also be compiled directly from `paper/`. The bibliography is embedded in the source.

To check the calculations and compile a fresh copy, install Tectonic and run the following command. The first run may download TeX packages.

```sh
python build.py --pdf tectonic
```

With a full TeX Live or MiKTeX installation, use `python build.py --pdf pdflatex` instead. The source uses TikZ, PGFPlots, tcolorbox, siunitx and multirow, among other packages.

Review `build/main.pdf` before updating the tracked PDF. For example, on Windows use `Copy-Item -LiteralPath build/main.pdf -Destination whale-transition.pdf` after review. Git ignores the build directory, ZIP archives, TeX intermediates and other PDFs.

## Source history

The PDF, source and plot data come from the 6 September 2026 layout revision (`whale_paper_layout_revision.zip`). The paper retains its 3 September version date. The Python script comes from the 3 September archive (`whale_feasibility_paper_release.zip`). Its paths and documentation have been adapted to this repository. Both archives contained identical plot data.
