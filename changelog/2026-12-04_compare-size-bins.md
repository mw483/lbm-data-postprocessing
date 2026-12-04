# Size bins: compare several runs in one set of figures (2026-12-04)

**Commits**: `f3ee6f2` (range `ddfd617..f3ee6f2`, branch `analysis/size-bins`)

**Goal**: Compare several size-bin runs directly. This is the professor's deposition test on `flat_128x128x128_gravity`: a reflecting run, a `flg_ground` 1 (absorb) run and a `flg_ground` 2 (dry deposition) run. kaka asked for each bin in the same colour and each run in a different line style. Builds on [2026-12-01_size-bin-comparison.md](2026-12-01_size-bin-comparison.md), [2026-12-02_size-bin-sensitivity.md](2026-12-02_size-bin-sensitivity.md) and [2026-12-03_size-bins-deposition.md](2026-12-03_size-bins-deposition.md).

**Result**: Tested on synthetic runs only (see "Checks done"). Not run on real data yet. The absorb run must be rerun first, because the earlier one ran with the wrong build.

## Decision: a new script

Option considered: extend [scripts/plot_size_bins.py](../scripts/plot_size_bins.py) to take several runs. Chosen: a new script. Reason: the single-run tool stays simple and has no if-chains for one run versus many. The new script imports `load`, `COLORS`, `effective_vdep` and `aero_limit` from `plot_size_bins.py`, so those are not copied. `plot_size_bins.py` is unchanged.

## Commit f3ee6f2: compare_size_bins.py

| File | Change | Why |
|---|---|---|
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py) | New script. Reads 2 to 4 `size_bins.npz` files (from [scripts/reduce_size_bins.py](../scripts/reduce_size_bins.py)) and writes four figures and one CSV. Colour = bin (same `COLORS` as `plot_size_bins.py`). Line style = run, in the order given: solid, dashed, dotted, dash-dot (`STYLES`). Bars in the deposition figure use hatching per run (`HATCHES`). Bins are matched by name. A bin missing in a run is left out of that run's lines. | One set of figures for the ground-condition test: same flow, sources and bins, so differences are the ground condition plus sampling noise. |
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py):`released_per_age` | New. Particles released per bin that can have each age in the outputs read. | Denominator of the airborne fraction (new statistic, below). |

### Command line

```sh
python scripts/compare_size_bins.py --out <folder> --u-star <u*> \
    --run reflect=<gravity run>/size_bins.npz --run absorb=<absorb run>/size_bins.npz --run vd=<vd run>/size_bins.npz
```

| Option | Default | Meaning |
|---|---|---|
| `--run LABEL=path` | required | One run, repeated 2 to 4 times. The first is the reference (normally the reflecting run). Other counts exit with an error. |
| `--out` | required | Figure folder (created if missing). |
| `--n-releases` | none | Number of releases (line 1 of `read_particle_box.txt`). Default: releases are assumed to continue through the last output read. |
| `--u-star` | none | Friction velocity [m/s] for the perfect-sink limit. Without it no limit is drawn and the CSV column is nan. |
| `--z0` | 0.01 | Roughness length [m] for that limit. |
| `--blocks` | 5 | Time blocks for the standard errors. |
| `--min-count` | 1000 | Ages with fewer particles are not plotted. In the airborne figure the same number is the minimum of released particles. |
| `--z-ground` | 2.0 | Near-ground layer [m] of the first figure (2 = one cell). |
| `--ly` | 256.0 | Domain width in y [m], used for the concentration volume. |

If a later run has another `release_start` than the first, the script prints a warning (ages are still comparable). Figures that compare with the reference skip a run whose x grid differs from the reference.

### Outputs

Each figure follows the four lines the repo's CLAUDE.md asks for. They are in the function docstrings; summarised here.

| Output | 1. What it measures | 2. Why this statistic | 3. Reference | 4. Units and sample |
|---|---|---|---|---|
| `compare_ground_vs_x.png` (`plot_ground_vs_x`) | Concentration in the lowest `--z-ground` metres along x, per bin and run; bottom panel is the ratio to the first run | Near-ground air is what people breathe. The ratio shows how much a ground condition depletes it compared with reflection | No reference. With deposition the ratio should fall below 1 and fall further with x (longer ground contact) | particles per m^3; mean over the outputs read |
| `compare_airborne_vs_age.png` (`plot_airborne_vs_age`) | Fraction of released particles still in the box against time since release; bottom panel is the ratio to the first run | Clearest picture of deposition loss. In the reflecting run particles leave only through the domain faces, so the ratio isolates the ground removal | Dry deposition from a well-mixed layer of depth H removes particles at rate v_d/H, so the ratio should fall roughly like exp(-v_d t / H) [rough guide, H not fixed in a growing plume]; not checked against a source [U] | fraction (0-1); ages with fewer than `--min-count` released particles are not plotted |
| `compare_height_vs_age.png` (`plot_height_vs_age`) | Mean height of each bin against age, per run; bottom panel is the difference to the first run | Removal at the ground takes the lowest particles away, so the airborne mean height should rise above the reflecting run's | No reference | m; ages with at least `--min-count` particles |
| `compare_deposition.png` (`plot_deposition`) | Top: deposits per metre of x per released particle. Bottom: measured deposition velocity (deposits per second x h / particles below h), one bar per run and bin, with input `v_dep` (black marks, `flg_ground` 2) and perfect-sink limit (red marks, needs `--u-star`) | The deposition test asked for on 2026-12-03: the dry-deposition run must return its input (code check), the absorb run should approach the limit (theory) | Zhang et al. 2001 with Emerson et al. 2020 coefficients (GEOS-Chem `drydep_mod.F90`) for the input **[U]**; neutral log law with z_ref = h/2 for the limit, an assumption | m^-1 per released particle; m/s (symlog axis, `linthresh=1e-4`); errors from `--blocks` time blocks. Not written if no run has deposit files |
| `compare_summary.csv` (`write_summary`) | One row per run and bin: particles in box and below `z_ground` (block means and errors), near-ground count relative to the first run, mean z, deposits per output, measured and input `v_dep`, perfect-sink limit | The numbers next to the figures | Same as above | Same columns as `size_bins_summary.csv` where they overlap |

### New statistic: airborne fraction

`age_count / released`. `age_count` is the number of particles in the box at each age. `released` (from `released_per_age`) is the number of released particles that can have that age: sources per bin times the number of (output, release) pairs in the outputs read that give that age. Output n holds release r at age `n - release_start - r`. Releases are assumed to continue through the last output read unless `--n-releases` limits them. Sources per bin are taken from the first bin (`k_last - k_first + 1`); bins have equal source blocks.

Particles that leave through the domain faces also lower the fraction. That is why the reflecting run is the reference: the ratio to it removes that loss, if the flow is the same.

## Checks done (synthetic runs only)

| Check | Result |
|---|---|
| Run without any loss | Airborne fraction exactly 1 |
| Ratio of the `vd` run to the reflecting run against the generator's exp(-k t) | 0.889 vs 0.894 at 32 s for the fastest bin; 0.973 vs 0.976; 0.992 vs 0.993 for the other bins |
| Same file passed twice | Ratio 1.0000 for all bins |

## Known limits

- In the synthetic test the measured `v_dep` is 0.4 x the input, by construction of that generator (removal is not tied to the 2 m layer). So this test does not check the `v_dep` measurement. The synthetic test in [2026-12-03_size-bins-deposition.md](2026-12-03_size-bins-deposition.md) does.
- The top deposition panel divides by the releases in the outputs read (`released_per_age(...)[0]`). Deposits of particles released before the window are included in the numerator.
- Not run on real data. The absorb run must be rerun first (the earlier one used the wrong build).
- Zhang 2001 / Emerson 2020 and the log-law limit remain [U].

## What was deliberately left alone

- `plot_size_bins.py` and the reducer are unchanged.
- No results write-up for now (kaka's decision). This entry only describes the tool.

## How to check

```sh
python scripts/compare_size_bins.py --help
python scripts/compare_size_bins.py --out <folder> --u-star <u*> --run a=<file> --run a_again=<same file>   # ratios must be 1.0000
```

To see the commit: `git show --stat f3ee6f2`.
