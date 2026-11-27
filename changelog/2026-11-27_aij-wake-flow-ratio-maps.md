# AIJ Case H: wake-flow comparison and concentration ratio maps (2026-11-27)

**Commits**: `8a8df42`, `3a68f06`, `9bb0fda`, `6e5f4d6` (range `4efb35e..6e5f4d6`, branch `analysis/aij-caseh`). Follows [2026-11-27_aij-case-h-comparison.md](2026-11-27_aij-case-h-comparison.md).

**Goal**: Mikael (kaka) shared `aij_conc_points.csv` from the first AIJ Case H concentration comparison and asked to recreate two analyses he had done before. (1) A wake-flow comparison of model and wind-tunnel velocities, rms and k on the AIJ planes (y/H = 0 vertical, z/H = 0.0625, 0.25, 0.5), using the solver's averaged slices. (2) Maps of the model/tunnel concentration ratio per plane, to show where the bias sits. The points file showed the model too high at roof level (z/H 1 to 1.5) and too low beside the building and at the lateral edges near the ground. The particles follow the wind (one-way coupling), so the wake flow is checked as a possible cause.

**Result**: New `tests/test_lbm_slice.py` (4 tests) and `tests/test_aij_case_h.py` pass (7 tests together). **Not run on the real TSUBAME output** (no data in the cloud container). The figures were only rendered on synthetic data. Whether the wake flow explains the concentration bias is not known yet.

## Commit 8a8df42: reader for LBM-city binary slices

| File | Change | Why |
|---|---|---|
| [data_loaders/lbm_slice.py](../data_loaders/lbm_slice.py) | New. `read_slice(path)` reads one `Output/<kind>_<var><step>_<rank>.bin` file (header `LBMCITY_SLICE 1`, then float32 little-endian array `(nslice, n0, n1)`). `list_slice_steps(folder, prefix)` lists the steps. `join_slices(folder, prefix, step)` puts all ranks on the global plane, with cell-centre coordinates (`c0`, `c1`), slice positions in metres (`pos`) and NaN where no rank wrote. `period_mean_slices(folder, kind, variables, t_start, t_end)` averages the windows that end in `(t_start, t_end]`. It raises `FileNotFoundError` if no window falls in the period. | The wake-flow script needs the solver's averaged slices. The format is that of LBM-city `src/sliceOutput.h`. The code follows LBM-city `postprocess/read_slice.py`, with numpy only. |

The period mean averages the raw moments (`um`, `uu`, ...). Every window has the same length, so this equals the raw moment over the whole period. Central moments must be taken afterwards (same rule as `period_mean_profile` in the earlier entry).

## Commit 3a68f06: wake-flow comparison against the tunnel planes

| File | Change | Why |
|---|---|---|
| [scripts/compare_aij_wake_flow.py](../scripts/compare_aij_wake_flow.py) | New. For each run of a set, takes u, v, w, u_rms, v_rms, w_rms and k at every AIJ point of the four planes, divides by u_H (k by u_H^2), and scores them with q, FAC2, FB and NMSE per plane and for all points (Han 2020 limits, same as the other AIJ scripts). Writes `aij_wake_points.csv`, `aij_wake_scores.csv`, `aij_wake_vertical.png`, `aij_wake_scatter.png`, `aij_wake_diff_u_uH.png`, `aij_wake_diff_w_uH.png`, `aij_wake_diff_k_uH2.png` (model minus tunnel, colour limits 0.3, 0.15, 0.03) and `runs.yaml`. Vertical profiles are at x/H = -0.25, 0.25, 0.5, 1.0, 1.5 in the plane y0. | Checks whether the wake flow that carries the gas is wrong where the concentration is wrong (for example an updraft that is too strong behind the building lifts gas to roof level). |
| [plotting_core/aij_plots.py](../plotting_core/aij_plots.py) | New. `plot_point_maps(table, labels, planes, value, save, *, limit, cbar_label, title)`: one dot per AIJ point, rows = runs, columns = planes, diverging colour map centred on 0, building outline (x/H -0.5 to 0, y/H -0.25 to 0.25, z/H 0 to 1), source marked at x/H 0.25. Points without a model value are grey crosses (changed in the follow-up commit). | Shared by the wake-flow script and the concentration ratio maps. |

Decisions in the script:

- **Averaging period**: `T_START, T_END = 1200, 2400` s, the same as `compare_aij_inflow.py`.
- **u_H**: the model plane-mean U at H over the same period (`period_mean_profile` then `normalised_profile`), the same as the inflow script.
- **Plane y0**: the xz slice at jout 176, y = 351 m. The centre line is y = 352 m, so this is 1 m (0.016 H) off, the nearest slice available. The script refuses a slice more than `XZ_MAX_OFFSET = 2.0` m away.
- **Planes z/H 0.0625, 0.25, 0.5**: linear in z between the xy slices at 3/5 m, 15/17 m and 31/33 m (heights 4, 16, 32 m).
- **Interpolation in a slice**: linear between cell centres, weighted by air cells only. The solver writes 0 for every moment in building cells, so air is cells with `uu > 0`. Points next to a wall take the nearest air values. This differs from the slab interpolation in the concentration script, where solid cells pull values down.
- **Rms and k**: central moments from the time-mean raw moments at each cell, so they are pure time rms (not plane-mean rms as in the inflow script). k is the resolved part only, because the xz slices have no SGS estimate. How small the SGS share is at 2 m cells is not checked [U].
- **Sign-changing components** (v, w, and u in the recirculation): only the hit rate q means something. FAC2, FB and NMSE assume positive values.
- **Hit-rate tolerances**: D = 0.25; W = 0.03 for velocities and rms, 0.003 for k (as in the inflow script).

## Commit 9bb0fda: log10 ratio maps in the concentration script

| File | Change | Why |
|---|---|---|
| [scripts/compare_aij_concentration.py](../scripts/compare_aij_concentration.py) | New function `log_ratio(table, label)` = `log10(model / tunnel)` of c/C0, with both values clipped below at `FAC2_THRESHOLD` (0.1). `main()` now also writes `aij_conc_ratio_map.png` through `plot_point_maps`, planes y0, z0.0625, z0.25, z0.5, colour limit +-1. Docstring updated. | Shows where the bias sits (roof level, side walls, lateral edges). Clipping makes points where both values are near zero white (ratio 1). |

Reading the map: red = model too high, blue = too low. +-0.3 is a factor 2. Colours saturate at a factor 10. The existing outputs are unchanged.

## Commit 6e5f4d6: tests with synthetic slice files

| File | Change | Why |
|---|---|---|
| [tests/test_lbm_slice.py](../tests/test_lbm_slice.py) | New. `write_slice` helper writes synthetic multi-rank slice files. Tests: read, join of two ranks and period mean (windows ending 200 and 300 s; error when no window in the period); wake-flow interpolation on a linear field (u = 0.01 x + 0.02 z, w = 0.5, u variance 1; compared at all AIJ points, exact to rtol 1e-4 for u); air-weighted interpolation skips solid cells (a point between air 1 and solid 0 gives 1, not 0.5; NaN if only solid around); ratio map smoke test (`log_ratio` = log10(2) for a model twice the tunnel, and the PNG is written). | The real output is not available in the cloud container, so the reader and the interpolation are checked on fields with a known answer. |

## What was deliberately left alone

- No change to LBM-city or to the C++ post-processing.
- No SGS part in k (the xz slices do not have it).
- No run on the real TSUBAME output. Figures only rendered on synthetic data.
- No cause is concluded for the concentration bias. These commits only add the tools to look at it.

## How to check

```sh
python -m pytest tests/test_lbm_slice.py tests/test_aij_case_h.py
python scripts/compare_aij_wake_flow.py --set aij_caseh_wm
python scripts/compare_aij_concentration.py --set aij_caseh_wm
```

The last two need the `Z:` drive of Mikael's laptop (run set `aij_caseh_wm`) and the averaged slice files (`xz_*.bin`, `xy_*.bin`) next to the `prof*.csv` files in each run's output folder. Output goes to `<figures>/aij_caseh_wm/aij_wake_flow/` and `.../aij_concentration/`.
