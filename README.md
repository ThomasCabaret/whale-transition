# Is the land-to-whale transition quantitatively feasible under standard population genetics?

**[Read the paper · draft 2.1, 14 pages](whale-transition.pdf)** · [21 publications](REFERENCES.md) · [Calculation](scripts/compute_feasibility.py)

A rare beneficial variant often disappears. Over many generations a population can produce the same solution again, and different adaptations can proceed at the same time. How much time would a transition take if some changes had to wait for others?

## Main result

The paper asks how long it takes for 99% of model histories to complete a specified set of changes. In the example below, each of 50 successive stages requires 200 targets. Each target waits for its first established mutation and then incurs a spread time. The next stage opens when the last target finishes.

| Assignment of target size and advantage | Time to 99% completion |
| --- | ---: |
| Equal targets | 8.07 million years |
| Rarer solutions have larger advantages | 10.37 million years |
| Rarer solutions have smaller advantages | 19.63 million years |

All three have the same mean target size and mean advantage. The last two have identical distributions for each input taken separately. Only the pairing changes. These are conditional scenarios. Neither the distribution of requirements in early whales nor the probability of their actual history is known.

Pages 2–3 follow a single mutation and count births across the population. Pages 4–5 explain the stages and collect the reference assumptions. Pages 6–9 test the fossil dates, mutation rates, number of stages and distribution of effects. The appendices separate empirical constraints from model assumptions and derive the completion-time distribution.

## Reproduce the calculations

Use Python 3.10+ and NumPy. From the project root, run

```sh
python -m pip install -r requirements.txt
python build.py
```

The check regenerates 81 points on each of three curves, verifies 20 reported times and the illustrations on pages 3 and 5, and runs [six distribution tests](scripts/test_feasibility.py). The computation is deterministic and uses a zero-padded FFT to convolve the stage distributions.

| File | Contents |
| --- | --- |
| [paper/main.tex](paper/main.tex) | Manuscript with an embedded bibliography |
| [paper/feasibility_boundaries.csv](paper/feasibility_boundaries.csv) | Figure 1. The first column is the advantage in percent. Each remaining column is the target size required in one scenario. |
| `build/feasibility_summary.json` | The `illustration` field gives the scale, drift and mean duration calculations. The `scenarios` field includes inputs, completion probabilities and quantile intervals. Selection is a fraction. The intervals reflect discretization and tail truncation, not empirical uncertainty. |
| `build/feasibility_boundaries.csv` | Fresh copy compared with the tracked plot data |

For exploratory runs, edit `cases()` in the calculation and run `python scripts/compute_feasibility.py`. Each group specifies how many targets in a stage share a target size and a heterozygote advantage. An optional first-stage override tests whether rare targets can progress in parallel.

## Rebuild the PDF

Run `python build.py --pdf tectonic` with Tectonic installed. The first run may download TeX packages. Alternatively run `python build.py --pdf pdflatex` with a full TeX installation. You can also compile the source in `paper/` with the adjacent CSV.

Review `build/main.pdf` before updating the tracked PDF. In PowerShell, use `Copy-Item -LiteralPath build/main.pdf -Destination whale-transition.pdf` after review. Local build outputs, TeX intermediates, ZIPs and other PDFs are ignored.

## Version history

Draft 2.1 adds three illustrated pages to the draft 2.0 model. Page 3 separates the total mutation supply over a fixed interval from the mean number of useful origins needed without a deadline. Page 5 breaks down the mean completion time. Page 8 shows what changes when the population has to wait for more steps in sequence.

[The original version](https://github.com/ThomasCabaret/whale-transition/tree/428f2ab5eb64844b89bee639828d87b728605db0) preserves the 6 September 2026 layout revision and the 3 September calculation. It gave each stage a separate waiting allowance. Draft 2.0 uses a single deadline for the sum of stage durations. It includes a comparison with the earlier workload in the `old_profile` scenario. The main example now requires new mutations for every target.
