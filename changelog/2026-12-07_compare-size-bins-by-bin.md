# Size bins: compare the ground conditions per particle type, `--by-bin` (2026-12-07)

**Commits**: `ad33531` (range `d17d85e..ad33531`, branch `analysis/size-bins`)

**Goal**: kaka has three runs of the flat 128^3 gravity case with different ground conditions: reflect, absorb and vd (dry deposition velocity). kaka asked for comparison figures per particle type (tracer, PM2.5, PM10, 30 um), because one figure with all bins is hard to read. Extends [2026-12-04_compare-size-bins.md](2026-12-04_compare-size-bins.md), where colour was the bin and line style was the run. Here it is the other way round: colour is the run.

**Result**: Tested on synthetic reflect, absorb and vd data only. The figures were rendered and looked at. Not run on real data yet.

## Decision: extend the existing script

Option considered: a new script. Chosen (approved plan): add `--by-bin` to [scripts/compare_size_bins.py](../scripts/compare_size_bins.py). Reason: it reuses the loaders and helpers already imported there (`load`, `effective_vdep`, `aero_limit`, `age_profile`, `released_per_age`). Without `--by-bin` the script behaves as before.

## Commit ad33531: compare_size_bins.py --by-bin

| File | Change | Why |
|---|---|---|
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py):`main` | New options `--by-bin` (flag), `--min-ref-count` (default 500) and `--zmax` (default 60 m). With `--by-bin`, `plot_by_bin` runs after the old figures and CSV, which are still written. | Per-type comparison on request. |
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py):`RUN_COLORS` | New fixed colour list: first run black (`#222222`), then blue, orange, green. | Colour = run, the same in every figure, so reflect, absorb and vd keep their colours. |
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py):`METRICS` and four small functions (`_ground_vs_x`, `_profile`, `_airborne`, `_height`) | Each returns, for one run and one bin, the curve (x, y) and the particle count behind each point. A metric entry also holds labels, whether to compare by ratio or difference, whether z is on the y axis, and a caption. `_profile` is new: concentration against height, 1 m layers, whole box, up to `--zmax`. The other three repeat the statistics of the existing figures. | One function feeds both layouts (per-bin folder and overview), so they cannot drift apart. |
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py):`_draw_metric` | Top panel: every run. Lower panel: each run compared with the first run (ratio for ground, profiles and airborne; difference in m for height). Points are masked where the reference has too few samples (see "Masking"). A run with a different number of points than the reference is not compared. | Isolates the ground condition: same flow and sources. |
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py):`_draw_deposition`, `_vp_prediction`, `DEPOSITION_CAPTION` | Deposition figure, see below. | Code check and theory check of the deposition runs. |
| [scripts/compare_size_bins.py](../scripts/compare_size_bins.py):`plot_by_bin`, `_caption` | Writes the folders and the overview figures. Every figure gets a caption at the bottom (what, why, reference, units). | Repository rule: every figure is explained. |

### Outputs

For each bin, a folder `<out>/<bin>/` (a `/` in the bin name becomes `_`) with five figures:

| Figure | Top panel | Lower panel |
|---|---|---|
| `ground_vs_x.png` | Concentration below `--z-ground` along x [particles/m^3] | Ratio to the first run |
| `profiles.png` | Concentration against z, up to `--zmax` | Ratio to the first run (z on the y axis, shared) |
| `airborne_vs_age.png` | Airborne fraction against age [s] | Ratio to the first run |
| `height_vs_age.png` | Mean height against age [m] | Difference to the first run [m] |
| `deposition.png` | Deposits per m of x per released particle | Bars of measured deposition velocity per run [m/s] |

`deposition.png` is written only if at least one run has deposit data (`dep_series`).

In `<out>/` there is also one `overview_<metric>.png` per metric (`ground_vs_x`, `profiles`, `airborne_vs_age`, `height_vs_age`, and `deposition` if deposit data exist). Each has one column per bin and shared axes (y shared across columns in each row; x shared too for the non-profile metrics). The legend is only in the first column.

### Masking

| Metric | Points drawn | Ratio or difference drawn only where the reference has |
|---|---|---|
| `ground_vs_x`, `profiles` | at least 1 particle sample | at least `--min-ref-count` samples (default 500) |
| `airborne_vs_age`, `height_vs_age` | at least `--min-count` particles (default 1000) | at least `--min-count` |

Reason (brief): without the mask the ratios spike where the reference run has almost no particles (near the sources).

### Deposition figure

Bottom panel, one bar per run, symlog axis (`linthresh=1e-4`), error bar from `--blocks` time blocks, value printed above the bar. Marks:

| Mark | When | Value |
|---|---|---|
| Black line, "input v_dep" | Run has `v_dep > 0` (the vd run) | The input `v_dep` of that bin. Code check: the bar should reach it. |
| Red line, "log-law perfect sink" | `--u-star` given | `v_s + kappa u*/ln(z_ref/z0)` with `z_ref = z_ground/2`, from `aero_limit` with `--z0` |
| Purple dashed, "settling + tracer resistance" | Run has deposit data, `v_dep == 0` (absorb), bin settles (`v_set > 0`), and the run has a tracer for that bin | `v_s / (1 - exp(-v_s R))` with `R = 1 / (measured v_dep of the tracer of the same run)`; Venkatram & Pleim 1999 **[U]**, not checked against the paper |

Why the Venkatram & Pleim mark: kaka's absorb run matched this prediction within 1 %, so it is drawn as a theory check. No mark if the tracer's measured value is not positive. Reflect has no deposit data, so its bar is 0.

## Not physics or numerics

No existing figure, formula or CSV column changed. The new statistics in the per-bin figures are the same as in the old combined figures, except `profiles.png` (new).

## What was deliberately left alone

- The old combined figures (`compare_*.png`) and `compare_summary.csv` are still written and unchanged.
- Other scripts (`plot_size_bins.py`, reducer) unchanged.
- Not checked: any of this on real data; the Venkatram & Pleim form against the paper.

## How to check

```sh
python scripts/compare_size_bins.py --out <folder> --u-star <u*> --by-bin \
    --run reflect=<run>/size_bins.npz --run absorb=<run>/size_bins.npz --run vd=<run>/size_bins.npz
# optional: --min-ref-count 500 --zmax 60
```

Look in `<folder>/<bin>/` for the five figures and in `<folder>/` for `overview_*.png`. See [README](README.md) for the git commands that show the diff.
