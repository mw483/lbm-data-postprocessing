# Size bins: extra metrics and split by release height (2026-12-04)

**Commits**: `6775414` (range `e459750..6775414`, branch `analysis/size-bins`)

**Goal**: kaka asked for six extra results from the existing gravity and deposition runs, with no new simulation, to choose from for a presentation. He approved all six ("Let's do all 6"). Builds on [2026-12-01_size-bin-comparison.md](2026-12-01_size-bin-comparison.md), [2026-12-02_size-bin-sensitivity.md](2026-12-02_size-bin-sensitivity.md), [2026-12-03_size-bins-deposition.md](2026-12-03_size-bins-deposition.md) and [2026-12-04_compare-size-bins.md](2026-12-04_compare-size-bins.md).

**Result**: Tested on synthetic data (see "Checks done"). The fit was also run on the committed real summaries (`outputs/20261130_flat_128x128x128_gravity` and `outputs/20261203_flat_128x128x128_gravity_sens`, `size_bins_summary.csv`), by hand outside the script. The new script and `--split-height` are **not run on real `size_bins.npz` files yet**. kaka has those files.

## The six items

| # | Request | Where it is done |
|---|---|---|
| 1 | u* from `Output/flow_control.csv`, and the theory numbers that use it | `scripts/size_bins_metrics.py` |
| 2 | Exponential fit of near-ground enhancement against v_s, with the surface-layer expectation | `scripts/size_bins_metrics.py` |
| 3 | Deposition time and distance | `scripts/size_bins_metrics.py` |
| 4 | Airborne fraction and mean height | Nothing new. Already in [scripts/compare_size_bins.py](../scripts/compare_size_bins.py) |
| 5 | Detection limit | `scripts/size_bins_metrics.py` |
| 6 | Split by release height through particle IDs | `scripts/reduce_size_bins.py --split-height` (reducer option, no simulation) |

## Commit 6775414: metrics script and split by release height

| File | Change | Why |
|---|---|---|
| [scripts/size_bins_metrics.py](../scripts/size_bins_metrics.py) | New script, about 290 lines. Takes 1 to 4 runs (`--run LABEL=size_bins.npz`) and writes `metrics_fit.csv`, `metrics_bins.csv`, `metrics_enhancement_fit.png` and `metrics_deposition_time.png`. | Items 1, 2, 3 and 5. |
| [scripts/size_bins_metrics.py](../scripts/size_bins_metrics.py):`read_flow_control` | u* = `sqrt(mean(ustar_wf^2))` over rows with `time >= --t-start` (default 900 s). `ustar_D` (total drag) and `ustar_G` (driving force) are averaged too and printed for comparison. | Item 1. Replaces the estimated u* with the measured one. |
| [scripts/size_bins_metrics.py](../scripts/size_bins_metrics.py):`fit_through_origin` | Weighted least squares `y = b x` with no intercept, weights `1/se^2`. Error on b is scaled by `sqrt(chi2/dof)` when that is above 1. | Item 2. |
| [scripts/size_bins_metrics.py](../scripts/size_bins_metrics.py):`run_metrics` | Per bin: near-ground ratio to the tracer (mean and standard error over `--blocks` time blocks, default 5), measured fall speed, Rouse number `v_s/(kappa u*)`, perfect-sink limit, removal time `h/v_dep`. Per run: the fit, the theory slope, detection limits. | Items 1, 2, 5. |
| [scripts/size_bins_metrics.py](../scripts/size_bins_metrics.py):`deposition_numbers` | Deposited fraction (deposits over released particles) and time from release to deposition: mean, median, 10 % and 90 % of the age histogram. Distance = mean x of the deposits minus `--x-source` (default 14 m, the mean of sources at 8 to 20 m). | Item 3. Needs deposit files (`flg_ground` 1 or 2). |
| [scripts/reduce_size_bins.py](../scripts/reduce_size_bins.py) | New option `--split-height <particle_position.txt>`. Every bin is split by the release height of its sources, for example `PM2.5@z8` and `PM2.5@z12`. Prints the new bin names. | Item 6. The particle ID holds the source number, so no new simulation is needed. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`split_by_source_height` | New. Reads column 3 of `particle_position.txt` (line k = source k), rounds to 3 decimals, and returns new bin rows (with `z_source`, `n_sources`) and a lookup from source to new bin. Raises an error if the file has fewer sources than the bins need. | Item 6. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`n_sources` | New. Returns `row["n_sources"]` if present, else `k_last - k_first + 1`. | Released counts must come from each bin, because split bins have different source counts. |
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py) | `released_per_age` now returns an array (bins, ages) using `n_sources` per bin (before: a vector from the first bin's source count). The airborne figure keeps an age only if every bin has at least `--min-count` released. The deposition panel divides by `released[i]` per bin. | Needed for split bins. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`plot_deposition` | `released` is now per bin, from `n_sources`. | Same reason. |

### Behaviour change in existing scripts

- Old: released particles per bin = source count of the **first** bin, used for all bins.
- New: released particles per bin = `n_sources` of that bin.
- For unsplit runs the two are identical (equal source blocks). Checked: the compare summary was byte-identical before and after on synthetic runs.
- Revert: `git revert 6775414` would also remove the new script. To revert only this part, restore the two scripts and `released_per_age` from `e459750`.

## What each figure and statistic means

Four lines each, as the repo CLAUDE.md asks. The same text is in the docstrings of [scripts/size_bins_metrics.py](../scripts/size_bins_metrics.py).

### u* (item 1)

1. **What it measures**: the friction velocity of the flow, the speed scale of the turbulence at the ground.
2. **Why**: the purpose is to check the settling and deposition results against theory. All the theory numbers (Rouse number, perfect-sink limit, expected slope) need u*. Until now u* was an estimate (0.22 m/s).
3. **Reference**: the solver's own output. `ustar_wf` is the plan-mean wall-function friction velocity. `ustar_D` and `ustar_G` are printed to show how far the choices differ. Which of the three is the right u* for the Rouse profile is **not checked** [U].
4. **Units and sample**: m/s. Average over `time >= --t-start` (default 900 s). The mean is taken over `ustar_wf^2` (stress), then square-rooted.

### Enhancement fit (item 2): `metrics_enhancement_fit.png`

1. **What it measures**: how much more concentrated each settling bin is near the ground than the tracer (a particle with no settling), against its settling speed v_s.
2. **Why**: the purpose is to see whether one law covers all sizes and densities, so that any particle (PM10, pollen) can be predicted from v_s alone. The log of the ratio, fitted through the origin, gives a single number: slope = 1/v*.
3. **Reference**: with a reflecting ground, settling balances turbulent mixing and c(z) ~ z^(-v_s/(kappa u*)) (Rouse profile). So ratio = (z2/z1)^(v_s/(kappa u*)), and the expected slope is ln(z2/z1)/(kappa u*), with kappa = 0.4, z1 = h/2 = 1 m and z2 = the tracer's mean height. **Assumption**: z2 is a stand-in, because the plume is not in equilibrium. No citation was checked against the source [U]. For deposition runs the fit is **not meaningful** (the ground removes particles, so the equilibrium does not hold). It is still written to the CSV with the note "deposition run: enhancement fit not meaningful", and its theory line is not drawn.
4. **Units and sample**: v_s in m/s, slope in s/m. Ratio of particles per output in the layer z < h (h = `z_ground` = 2 m), with errors from `--blocks` time blocks. The weighted fit uses the block errors.

### Deposition time and distance (item 3): `metrics_deposition_time.png`

1. **What it measures**: how long and how far a particle of each size travels before it reaches the ground for good, and what fraction is deposited.
2. **Why**: the purpose is to compare the sizes in the deposition runs. Fine particles should travel far and coarse ones land near the source.
3. **Reference**: for a plume of depth H the removal time is about H/v_d. This is a rough guide only [U].
4. **Units and sample**: seconds and metres. Age histogram of deposits up to the reducer's `--max-age`, so later deposits are not counted. Distance is measured from `--x-source`.

### Detection limit (item 5): `detect_*` columns of `metrics_fit.csv`

1. **What it measures**: the smallest fall speed, and the smallest near-ground enhancement, that this run can tell from zero.
2. **Why**: the purpose is to say which small differences in the figures are real. A bin whose value is below the limit should not be interpreted.
3. **Reference**: none. It is a convention: 2 x the median standard error over the bins (about a 2-sigma limit). The near-ground limit is also turned into a v_s through the fit: `ln(1 + detect_ratio) / slope`.
4. **Units and sample**: m/s for the fall speed (fit over the first `--t-fit` seconds, default 15, ages with at least `--min-count` particles) and, for the near-ground limit, a dimensionless ratio (`detect_ratio`, 2 x the median block error) plus its settling-speed equivalent `ln(1 + detect_ratio) / slope` in m/s.

## Real-data numbers (computed by hand, outside the script)

Computed from the committed summaries with the same fit. Not produced by the script on the real `.npz` files.

| Quantity | Value |
|---|---|
| Fitted slope, gravity run | 31.7 +- 0.6 s/m |
| Fitted slope, sensitivity run | 31.6 +- 0.5 s/m |
| Fitted v* (1/slope) | 3.2 cm/s |
| Tracer mean height z2 | 13.4 m |
| Theory slope with the **estimated** u* = 0.22 m/s | 29.5 s/m (7 % below the fit) |
| Detection limit, fall speed | about 3e-4 m/s |
| Detection limit, near-ground ratio (2 % enhancement) | about 7e-4 m/s in v_s |

The 7 % gap uses the estimated u*, not a measured one. It must be redone with u* from `flow_control.csv` before it is shown. Note that the fitted v* (3.2 cm/s) is not u* of the flow: the fit gives `kappa u* / ln(z2/z1)` under the assumptions above.

## Checks done

On synthetic data:

- Fitted slope 31.9 +- 0.1 s/m against 32 built in.
- Split bins keep the same ratios as the unsplit bins.
- u* read from a synthetic `flow_control.csv`.
- Deposition time 24 s and distance 96 m, as built into the synthetic data.
- Compare and plot outputs unchanged for unsplit runs (compare summary byte-identical).

On the committed real summaries: the fit above (31.6 to 31.7 s/m).

**Not done**: the script and `--split-height` have not been run on real `.npz` files or a real `flow_control.csv`. `--split-height` has not been run on the real `particle_position.txt`.

## What was deliberately left alone

- No new simulation. Everything uses existing runs.
- Item 4 (airborne fraction and mean height) is not changed. It already exists in [scripts/compare_size_bins.py](../scripts/compare_size_bins.py).
- Which of `ustar_wf`, `ustar_D` and `ustar_G` is the best u* is left open. The script uses `ustar_wf` and prints the other two.

## How to check

```sh
# Metrics (u* from the run's flow_control.csv)
python scripts/size_bins_metrics.py --out <folder> --flow-control <run>/Output/flow_control.csv \
    --run reflect=<gravity>/size_bins.npz [--run sens=<gravity_sens>/size_bins.npz --run vd=<vd>/size_bins.npz]

# Split by release height (on TSUBAME, with the other reducer options as before)
python scripts/reduce_size_bins.py ... --split-height <case>/particle_position/particle_position.txt

# What changed
git show -w 6775414 --stat
git diff -w e459750..6775414 -- scripts/compare_size_bins.py scripts/plot_size_bins.py
```

Without `--flow-control`, give `--u-star` by hand. Without either, the theory columns are nan.
