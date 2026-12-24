# AIJ Case H: SGS-setting groups, leaderboard and lofting table (2026-12-17)

**Commits**: `0a26b9f` (range `a8d1250..0a26b9f`, branch `analysis/aij-sgs-groups`)

**Goal**: The professor reviewed the LSM SGS velocity scheme on 2026-12-16. Mikael (kaka) approved one AIJ Case H run in LBM-city on 2026-12-17 (branch `mikael/lsm-sgs-groups`, case `aij_caseh_640x352x192_sgs`). The run carries 8 SGS settings as source groups of 500 particles per release, all in the same flow:

| Group | Setting |
|---|---|
| G0 | present scheme |
| G1 | SGS off |
| G2 | de/dt along the path |
| G3 | clip at 4 sigma |
| G4 | edge e |
| G5 | all fixes + clip 4 sigma |
| G6 | all fixes + clip 3 sigma |
| G7 | all fixes + clip 2.449 sigma |

LBM-city `run_basic.sh` writes one C++ window per group, `1500-3000_basic_<group>`. This commit lets `compare_aij_concentration.py` score each group as its own run. It also adds two outputs, a leaderboard and a lofting table. The lofting table exists because the known problem of the 2026-11-26 run (see [2026-11-27_aij-case-h-comparison.md](2026-11-27_aij-case-h-comparison.md)) is that the plume lofts behind the building: the ground band is 0.6-0.8 times the tunnel and the roof band 1.4-5 times the tunnel from x/H 1.

**Result**: The new `tests/test_aij_sgs_groups.py` passes. The full suite has the same 2 failures and 5 collection errors as before the change (pyvista and other modules missing in the cloud). The leaderboard and lofting functions ran on the committed 2026-11-26 points. For `wm_fixed` they give ground 0.72 / 0.71 and roof 2.01 / 2.44 at x/H 1 / 1.5. **Not tested on real sweep data**: the run has not been done yet.

## Commit 0a26b9f: group runs, leaderboard, lofting table

| File | Change | Why |
|---|---|---|
| [scripts/compare_aij_concentration.py](../scripts/compare_aij_concentration.py) | New `WINDOW_OR_GROUP_DIR` (regex `^\d+-\d+_basic(_[A-Za-z0-9_.-]+)?$`). `particle_window` uses it instead of `WINDOW_DIR`, so a `particle_postprocess` folder named `1500-3000_basic_<group>` is read as the window itself. New `run_sources(run)`: the run's `n_sources` if given, else `N_SOURCES` (1000). The source rate is now `q = run_sources(run) / (dt_output * RELEASE_EVERY)`. | Each group is a run with 500 particles, not 1000. Without this the source rate Q would be double and every K = c u_H H^2 / Q would be half. |
| same | New `leaderboard(scores_df)`, writes `aij_conc_leaderboard.csv`. New `lofting_table(table, labels)`, writes `aij_conc_lofting.csv`. Both are also printed. The score print width goes from 160 to 200. Docstring updated. | Compare the 8 settings in one table. |
| [data_loaders/run_sets.py](../data_loaders/run_sets.py) | New `RUN_OPTION_KEYS = ("n_sources",)`. A run given as a mapping may now carry `n_sources`. The check changed from "mapping is not empty" to "mapping has at least one folder key"; unknown keys still raise `ValueError`. The error text lists the option keys. | `n_sources` is a value, not a folder. A mapping with only `n_sources` is still rejected. |
| [run_sets.yaml](../run_sets.yaml) | New set `aij_caseh_sgs`: runs `G0_present`, `G1_sgs_off`, `G2_dedt`, `G3_clip4`, `G4_edge`, `G5_all_clip4`, `G6_all_clip3`, `G7_all_clip245`. All share one `output` folder, each has its own `particle_postprocess` ending `1500-3000_basic_<group>` and `n_sources: 500`. The folder date is the placeholder `DATE`. | Defines the sweep. **Replace `DATE` in every path with the run's folder date before use.** The paths are Mikael's laptop `Z:` drive. |
| [tests/test_aij_sgs_groups.py](../tests/test_aij_sgs_groups.py) | New, synthetic. Tests the group folder name, `run_sources`, the lofting table and leaderboard, and the `n_sources` option key. | Checks the new code without the run. |

Behaviour change: for runs without `n_sources` nothing changes (Q still uses 1000). The window folder rule also accepts the group names, and the old names still match. To revert, restore `WINDOW_DIR.match` in `particle_window` and `N_SOURCES` in the `q` line.

## The two new outputs, explained

Both files are written to `<figures>/<set>/aij_concentration/`. Purpose of the analysis: compare the SGS settings with each other against a published wind-tunnel experiment (AIJ Case H), after the professor's review.

### aij_conc_leaderboard.csv

- **What it measures**: one row per run (SGS setting). It gives the scores FAC2, FB, NMSE and q over all AIJ points, over the centre plane y0, and over the ground plane z0.0625. Columns are `<metric>_<plane>`. Rows are sorted by `NMSE_all`, lowest first. In plain words: which setting is closest to the tunnel overall, and whether that holds on the vertical centre plane and near the ground.
- **Why this statistic**: the question is which setting matches the tunnel best. FAC2 counts the share of points within a factor 2. FB is the mean bias (positive = model too low, negative = too high). NMSE weights the large near-source values. q is the hit rate. These are the same scores as the earlier comparison, so the numbers sit next to Han 2020 and the 2026-11-26 run.
- **Reference expectation**: Han 2020 limits `q > 0.66`, `FAC2 > 0.5`, `abs(FB) < 0.3`, `NMSE < 4`. Hanna & Chang 2012 urban limits `FAC2 >= 0.3`, `abs(FB) <= 0.67`, `NMSE <= 6` are [U] (not checked against the source). The Han limits come from `literature/notes/han_2020.md`.
- **Units, normalisation, sample**: c/C0 (K = c u_H H^2 / Q, see the 2026-11-27 entry) at the AIJ points with a measured concentration. Model values come from the C++ basic window (1500-3000 s) of the group. The FAC2 threshold (0.1 in c/C0) and the concentration hit-rate W (0.1) are [U], as before. Q counts only the 500 particles of that group.

### aij_conc_lofting.csv

- **What it measures**: model divided by tunnel c/C0 on the centre plane y/H = 0, at x/H 0.25, 0.5, 1.0, 1.5. It is averaged over a ground band (z/H <= 0.125) and a roof band (0.5 <= z/H <= 1.125). Columns are `ground_x<x/H>` and `roof_x<x/H>`. A ground ratio below 1 together with a roof ratio above 1 means the plume sits too high behind the building (lofting).
- **Why this statistic**: this is a check on the known problem of the 2026-11-26 run (ground 0.6-0.8, roof 1.4-5 from x/H 1). The overall scores mix this with the near-source points. This gives one direct number per setting. Alternatives (the overall scores) hide where the bias sits.
- **Reference expectation**: the tunnel, so the ratio should be 1. There is no published threshold for the ratio.
- **Units, normalisation, sample**: ratio of c/C0 (dimensionless). It is the arithmetic mean of the point ratios in each band. Only points where the tunnel c/C0 >= 0.05 (`LOFT_MIN_OBS`) are used, to keep noise out of the denominator. The bands and the 0.05 limit were chosen for this task and are not from a reference [U]. The ratio of means and the mean of ratios differ. A band with no point gives NaN.

## What was deliberately left alone

- No real sweep data was used. The LBM-city run has not been done.
- No change to LBM-city or the C++ post-processing. The group window names come from LBM-city `run_basic.sh`.
- `compare_aij_inflow.py` and the wake scripts were not changed to read groups. All groups share one flow, so the wind needs no per-group run.
- The ratio bands and the 0.05 limit have no reference.

## How to check

```sh
python -m pytest tests/test_aij_sgs_groups.py
# after the run exists: replace DATE in run_sets.yaml, then
python scripts/compare_aij_concentration.py --set aij_caseh_sgs
```

The second command needs the `Z:` drive of Mikael's laptop. Output goes to `<figures>/aij_caseh_sgs/aij_concentration/`. To see the change: `git show -w 0a26b9f`.

## Follow-up 1502e8d (2026-12-24)

Kaka gave the lab PC paths of the finished sweep run's data (2026-12-23/24). This replaces what the sections above say about the `DATE` placeholder, the `Z:` drive and the run not being done.

| File | Change | Why |
|---|---|---|
| [run_sets.yaml](../run_sets.yaml) | Set `aij_caseh_sgs`, all 8 groups. Root is `D:/lbm_results/aij_caseh_640x352x192_sgs/`. `output` is `<root>output`. `particle_postprocess` is `<root>postprocess_particle/1500-3000_basic_<group>`. These replace the `Z:/LBM-city/DATE_...` paths. New `particle_reduced: <root>particle_reduced` in every group. The description is updated to match. | The finished run's data is on the lab PC. |

`particle_reduced` holds the `reduce_particle_bins.py` output (`snapshots/` and `reduced.npz`). It is one folder for the whole run, with all groups mixed. Split the groups by source ID when you use it.

**Checked**: `get_run_set('aij_caseh_sgs')` loads. **Not checked**: the files on the lab PC.

How to check, on the lab PC (no path editing needed):

```sh
python scripts/compare_aij_concentration.py --set aij_caseh_sgs
```

To see the change: `git show -w 1502e8d`.
