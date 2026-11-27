# AIJ Case H: fixed vs old w_m run against the wind tunnel (2026-11-27)

**Commits**: `6db0bf2`, `d400eb1`, `b0f9321` (range `44251cb..b0f9321`, branch `analysis/aij-caseh`)

**Goal**: Mikael (kaka) approved a plan on 2026-11-26/27 to compare two AIJ Case H runs of LBM-city with the AIJ wind tunnel. Run 1 is the LSM with the w_m fix (LBM-city `mikael/lsm-wm-fix`). Run 2 is the old code with the line `wm = str->u_m`. He said the wind is not the focus, so the wind is the xy-plane mean, compared with the sheet "inflow" at x/H = -2.465 (0 is the leeward face), averaged over 1200-2400 s. The concentration c/C0 is compared at the AIJ points, using the slabs of the C++ basic pass (window 1500-3000 outputs). He asked for both scripts.

**Result**: New tests (`tests/test_aij_case_h.py` and the decimal slab test in `tests/test_particle_density.py`) pass. The rest of the suite passes, except the modules that need polars, pyvista, shapely or affine (not installed in the cloud container). The `test_urban_morphology` failure also happens on `main`. Both scripts ran end to end on synthetic `prof` and slab files and wrote all figures, CSV files and scores. **Not tested on real data.** Mikael runs it on his laptop.

## Commit 6db0bf2: read slab files with decimal positions

| File | Change | Why |
|---|---|---|
| [data_loaders/particle_postprocess.py](../data_loaders/particle_postprocess.py) | `DENSITY_FILE`: position `\d+` becomes `\d+(?:\.\d+)?`. `list_density` returns floats (was `int`). New `metres_label(v)`: "64" for a whole number, else up to 2 decimals without trailing zeros ("60.8", "4.16"). `read_density` builds the file name with `metres_label`. `read_xy_stack` converts heights with `float`. Module docstring explains the naming. | LBM-city `552f83d` names slabs at non-integer positions with decimals (`xy_number_density_60.8m.csv`). The reader only accepted integers and skipped such files. Whole numbers keep the old names, so older runs still read. `metres_label` follows the same rule as the C++ function. |
| [tests/test_particle_density.py](../tests/test_particle_density.py) | New test for a slab file with a decimal position. | Checks the new name rule. |

Behaviour change: `list_density` now returns floats, for example `4.0` instead of `4`. The only other caller, `scripts/analyze_particle_density.py`, compares positions with `in` and passes them back to `read_density`, which works with floats (4.0 == 4); not run on its data. Reverting means restoring the old regex and `int` calls.

## Commit d400eb1: wind-tunnel data, loader, AIJ normalisation, validation scores

| File | Change | Why |
|---|---|---|
| [validation_data/aij_case_h/CaseHIso_1_1_2.xlsx](../validation_data/aij_case_h/CaseHIso_1_1_2.xlsx) | Mikael's spreadsheet, copied in unchanged (about 8 MB). | The wind-tunnel data is kept in the repo. |
| [tools/aij_xlsx_to_csv.py](../tools/aij_xlsx_to_csv.py) | New. Writes `inflow.csv`, `plane_y0.csv`, `plane_z0.0625.csv`, `plane_z0.25.csv`, `plane_z0.5.csv` from the sheets "inflow", "y=0H", "z=0.0625H", "z=0.25H", "z=0.5H". Cleans column names (for example `uwR/uH^2` becomes `uw_uH2`, `uw_wR/uH^2` becomes `uw_w_uH2`, `c/Co` becomes `c_C0`). Values unchanged. Needs openpyxl, only to regenerate. | The analysis does not need openpyxl; it reads the CSV copies. |
| [validation_data/aij_case_h/](../validation_data/aij_case_h/) `*.csv` | New: inflow 17 heights, y0 plane 220 rows, z0.0625 345 rows, z0.25 and z0.5 170 rows each (line counts minus header). | Plain data files for the loader. |
| [data_loaders/aij_case_h.py](../data_loaders/aij_case_h.py) | New. `read_inflow()`, `read_planes(planes=None)`, `to_model(df)`. Maps AIJ normalised coordinates to the model: `x = 544 + 64 x/H`, `y = 352 + 64 y/H`, `z = 64 z/H` (H = 64 m = 32 cells of 2 m; leeward wall at x = 544 m; centre line at y = 352 m; LBM-city case `aij_caseh_640x352x192`). | The model grid and the AIJ coordinates differ. All scripts use one mapping. |
| [physics_core/validation_metrics.py](../physics_core/validation_metrics.py) | New. `hit_rate` (q), `fac2`, `fractional_bias` (FB), `nmse`, `scores`, `passes`. Limits: Han 2020 `q > 0.66`, `FAC2 > 0.5`, `abs(FB) < 0.3`, `NMSE < 4`. Hit-rate tolerances from Han 2020: D 0.25, W 0.03 for velocities, W 0.003 for k. Hanna & Chang 2012 urban limits `FAC2 >= 0.3`, `abs(FB) <= 0.67`, `NMSE <= 6`, marked [U]. | Same scores as Han 2020, so our numbers can sit next to theirs. The Han limits come from our literature note (`literature/notes/han_2020.md`). Hanna & Chang were not checked against the source. |
| [physics_core/aij_normalise.py](../physics_core/aij_normalise.py) | New. `reference_velocity` (u_H = plane-mean U at H, linear between cell centres), `normalised_profile` (profiles divided by u_H, stresses and k by u_H^2, z by H), `at_heights`, `aij_concentration` (K = c u_H H^2 / Q). | AIJ normalisation. The AIJ u_H is the approach-flow u at H. Our u_H is a plane mean, so it also includes the wake and the cube fetch (Mikael: wind is not the focus). |
| [data_loaders/lbm_output.py](../data_loaders/lbm_output.py) | New `period_mean_profile(run_dir, t_start, t_end)`: averages the raw moments of the `prof` windows ending in `(t_start, t_end]`, after averaging ranks (`domain_profile`). Central moments are taken afterwards (`physics_core.moments.profile_moments`). Raises if no window ends in the period. | Every `prof` file is a mean over a window of equal length, so the mean of raw moments is the raw moment over the whole period. Averaging central moments would be wrong. |
| [tests/test_aij_case_h.py](../tests/test_aij_case_h.py) | New. Tests on the real AIJ files and on synthetic profiles. | Check the coordinate map, the scores and the period mean. |

## Commit b0f9321: the two scripts and the run set

| File | Change | Why |
|---|---|---|
| [scripts/compare_aij_inflow.py](../scripts/compare_aij_inflow.py) | New. Profiles of u, u_rms, v_rms, w_rms, `<u'w'>`, k (all over u_H or u_H^2) against z/H up to 3, for each run of the set, with the AIJ "inflow" sheet as reference. Period `T_START, T_END = 1200, 2400` s. Scores per quantity (q, FAC2, FB, NMSE). Writes `aij_inflow_profiles.png`, `aij_inflow_points.csv`, `aij_inflow_scores.csv`, `runs.yaml`. | Part 1 of the plan. Checks that the boundary layer which carries the gas is about right before judging the concentration. |
| [scripts/compare_aij_concentration.py](../scripts/compare_aij_concentration.py) | New. c/C0 at every AIJ point with a measured concentration. Writes `aij_conc_points.csv`, `aij_conc_scores.csv`, `aij_conc_centreline.png`, `aij_conc_scatter.png`, `aij_conc_vertical.png`, `runs.yaml`. Scores per plane and for all points, with both Han and Hanna & Chang pass flags. | Part 2 of the plan. |
| [run_sets.yaml](../run_sets.yaml) | New set `aij_caseh_wm`, runs `wm_fixed` (`Z:/LBM-city/20261126_output_aij_caseh_640x352x192`) and `wm_bug` (`Z:/LBM-city-wmbug/20261126_output_aij_caseh_640x352x192_wmbug`), each with a `particle_postprocess` folder ending `postprocess/1500-3000_basic`. | These are the rclone paths on Mikael's laptop (`Z:` = TSUBAME `/gs/bs/tga-lbmcity/mikael`). They will not work on another machine. |

Decisions in the scripts:

- **Shear stress**: the AIJ column `uw_w_uH2` (about -0.013 at z/H 1, the sign of `<u'w'>` in a boundary layer) is compared with the model, not `uwR` (about +0.02, positive). Which probe each column comes from is not documented in the sheet [U].
- **Model values at the AIJ points**: bilinear interpolation between slab cell centres. Slabs used: xy at 4, 16 and 32 m for the planes z/H 0.0625, 0.25, 0.5; xz at y = 352 m for the vertical plane y/H = 0.
- **Tunnel c/C0 is clipped at 0** before scoring, because the background noise is slightly negative.
- **FAC2 threshold 0.1** in c/C0: pairs where both values are below it count as agreeing. Both below agree. [U]
- **Hit rate for concentration**: D 0.25, W 0.1 in c/C0. W was chosen here without a reference. [U]
- **Source rate**: `Q = 1000 / (dT x POUT) = 1000 / 0.8 s = 1250 /s`. `POUT = 100` is set in the script because the C++ log gives only dT per step. If the run used another `-pout`, change `POUT` in the script.

Things to expect when reading the results:

- The plane-mean rms (u_rms, v_rms, w_rms) include the spatial variation over the plane (the dispersive part), so expect them above a pure time rms.
- Points next to walls take part of their value from cells inside the building, where there are no particles. This gives a low bias.
- In the first tens of seconds of the particle window the plume is still growing, which biases far-downwind values low.

## What was deliberately left alone

- The wind is not compared point by point at the AIJ planes, only as the plane mean against the inflow sheet (Mikael: the wind is not the focus).
- No change to LBM-city or to the C++ post-processing.
- Hanna & Chang limits, the FAC2 threshold, the concentration hit-rate W and the probe choice for the shear stress are not checked against a source.

## How to check

```sh
python -m pytest tests/test_aij_case_h.py tests/test_particle_density.py
python scripts/compare_aij_inflow.py --set aij_caseh_wm
python scripts/compare_aij_concentration.py --set aij_caseh_wm
```

The last two need the `Z:` drive of Mikael's laptop. Output goes to `<figures>/aij_caseh_wm/aij_inflow/` and `.../aij_concentration/`. To regenerate the CSV files: `python tools/aij_xlsx_to_csv.py` (needs openpyxl).
