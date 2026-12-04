# Split bins: ratios against the tracer of the same release height (2026-12-04)

**Commits**: `8731875` (range `3e6c7a0..8731875`, branch `analysis/size-bins`)

**Goal**: Fix a bug in the release-height split added in `6775414` ([2026-12-04_size-bins-metrics.md](2026-12-04_size-bins-metrics.md)). kaka ran `reduce_size_bins.py --split-height` and `plot_size_bins.py` on the 4-bin gravity run (2026-12-04). The profile ratio panel showed ratios up to about 250 near the plume top. Cause: every bin was divided by bin 0 (`tracer@z8`), so bins released at 12 m were compared with the tracer released at 8 m.

**Result**: Checked on synthetic data only. Split ratios are now about 1.00 / 1.10 / 1.46 / 2.37 for both release heights, as built into the data. Unsplit summary is identical to before, except the tracer's own measured fall speed (see below). **Not rerun on real data.**

## Commit 8731875: compare each bin with the tracer of its own release height

| File | Change | Why |
|---|---|---|
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`tracer_index` | New. Returns the tracer (`v_set == 0`) bin that bin i is compared with: the tracer with the same `z_source` when bins were split, else the first tracer, else `None`. | One place that decides the reference bin. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`ratio_to_tracer` | New. Same as `block_ratio_to_first` (ratio per time block, then mean and standard error over blocks), but each bin uses its own `tracer_index`. | The old function always used column 0. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`fall_speed_to_tracer` | New. Calls `fall_speed` for each bin against its own tracer. Gives nan for tracers and for bins with no tracer. | The old call used bin 0 for every bin. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py) | Height gap, profile ratio, near-ground ratio along x, sensitivity panels and `write_summary` now use `tracer_index`, `ratio_to_tracer` and `fall_speed_to_tracer` instead of bin 0 and `block_ratio_to_first`. Axis labels now read "ratio to tracer (of the same release height when split)". | The bug fix itself. |
| [scripts/size_bins_metrics.py](../scripts/size_bins_metrics.py) | Own `tracer_of` removed; imports `tracer_index` (same logic, moved). Calls in `run_metrics` renamed. | One shared helper, no second copy to drift. |

## Behaviour change

| Case | Before | After | Revert |
|---|---|---|---|
| Split run (`--split-height`) | Every bin divided by bin 0 (`tracer@z8`) | Each bin divided by the tracer with the same `z_source` | `git revert 8731875` |
| Unsplit run | Divided by the first tracer | Same | Not needed |
| Unsplit run, tracer's own `fall` in the summary | 0 | nan (a tracer is not compared with itself) | `git revert 8731875` |

Everything else in the unsplit summary is unchanged (synthetic check).

## About the double peak (not changed here)

kaka also saw a double peak at z about 8.5 m and 12.5 m in the box-averaged profile. This is the two source heights (8 m and 12 m), visible once the bins are split. It is expected near the sources and is not a model artifact. This commit does not change the profile itself, only the ratios.

## What was deliberately left alone

- The concentration profiles, the reducer and the `.npz` format are unchanged.
- `block_ratio_to_first` and `fall_speed` stay in `physics_core/size_bin_stats.py`. Whether other scripts still use them was not checked here.

## How to check

```sh
python scripts/reduce_size_bins.py ... --split-height <particle_position.txt>
python scripts/plot_size_bins.py ...
```

Open `size_bins_profiles.png`: the ratio panel should show each bin near its settling ratio, not values up to about 250. Real-data check is still to do.
