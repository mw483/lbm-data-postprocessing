# AIJ SGS groups: rms profiles at x/H stations and concentration further downstream (2026-12-24)

**Commits**: `982520d` (range `4c54430..982520d`, branch `analysis/aij-sgs-groups`)

**Goal**: two requests from kaka (2026-12-24).

- Split the far-wake SGS rms profile by x/H. The style is that of Okaze et al. 2021 (AIJ LES paper): vertical profiles at x/H stations, side by side over the building, with a scale bar. Kaka knew it may not be very accurate for particles.
- Compare the concentrations at x/H = 3.

The far-wake profile that led to the first request (from [2026-12-24_sgs-simple-plots.md](2026-12-24_sgs-simple-plots.md), as reported by the calling session):

| Group | SGS velocity rms in the far wake |
|---|---|
| G0, G4 | 0.15-0.35 m/s, growing with height |
| G3 | about 0.1 m/s |
| G2, G5-G7 | about 0.05 m/s |

**Result**: Checked on synthetic data only. **Not checked on real data, and neither figure has been looked at with real data.**

### Background: AIJ concentration results so far

These come from kaka's result files, as reported by the calling session. They were not rechecked for this entry.

- All groups are nearly identical, except G1 (SGS off), which is about 0 everywhere.
- `NMSE_all` runs from 9.7 (G3, G0) to 12.6 (G7).
- `FB` is -0.49 to -0.61 (negative means the model is higher than the tunnel).
- Near the ground at x/H 1-1.5, the model/tunnel ratio is about 0.7 for G0 and G4, and about 0.85-0.93 for the others (G1 aside).

## Commit 982520d: station profiles and far concentration profiles

| File | Change | Why |
|---|---|---|
| [scripts/plot_sgs_velocity.py](../scripts/plot_sgs_velocity.py) | New figure `sgs_rms_stations.png` / `.csv`. See below. | To see where along the wake each setting has more or less SGS velocity. |
| [scripts/plot_sgs_velocity.py](../scripts/plot_sgs_velocity.py) | New options: `--stations` (default `0.25 0.5 1.0 1.5 2.0 3.0`), `--station-width` (16 m), `--profile-y-half` (16 m), `--station-groups` (default `G0_present G3_clip4 G5_all_clip4 G7_all_clip245`). `rms_profile` takes an optional `y_range`. Without it, the result is as before. | Settings of the station figure. Four groups by default, for readability. |
| [scripts/compare_aij_concentration.py](../scripts/compare_aij_concentration.py) | New figure `aij_conc_far.png` / `.csv`, made by `far_profiles` and `plot_far`. New constants `FAR_X_H = [1.5, 2.0, 3.0]`, `FAR_ZMAX_H = 1.5`, `FAR_YMAX_H = 1.0`. | Kaka's request to compare at x/H = 3. |
| [tests/test_sgs_group_analysis.py](../tests/test_sgs_group_analysis.py) | Runs the station figure. One station value (v rms, x/H 0.5, z = 2 m) must give back the input sigma of 0.05 m/s within 10 %. | Check without the run. |
| [tests/test_aij_sgs_groups.py](../tests/test_aij_sgs_groups.py) | New test: slabs with a constant count give that constant at x/H 1.5, 2 and 3, and the figure is saved. | Check without the run. |

No solver code, model physics or existing numbers changed. No rerun on TSUBAME and no new C++ run is needed.

### `sgs_rms_stations`

| | |
|---|---|
| What it measures | The typical size of the random (SGS) velocity against height at several distances behind the building. One panel each for u, v and w. |
| Why this statistic | Purpose: compare the groups. It shows where along the wake each setting carries more or less SGS velocity. |
| Reference | None for the SGS velocity (the tunnel measures the total flow). The layout follows Okaze et al. 2021 [U]. |
| Units and sample | rms = sqrt(mean of u_s^2), m/s, shown by a scale bar. Heights as z/H. Each station is 16 m wide in x (two 8 m reducer cells). In y, the two 16 m cells next to the centre plane (&#124;y - 352&#124; < 16 m). 4 m layers. All outputs the reducer read. |

It is drawn from the existing `sgs_velocity.npz`. The CSV holds only the plotted groups.

### `aij_conc_far`

| | |
|---|---|
| What it measures | Model c/C0 at x/H 1.5, 2 and 3. Top row: against height on the centre plane (y/H 0), up to z/H 1.5. Bottom row: across the wake near the ground (z/H 0.0625), out to y/H 1 on each side. |
| Why this statistic | Purpose: compare the SGS settings further downstream, to see whether they spread apart there. |
| Reference | Tunnel points at x/H 1.5 only. **x/H 2 and 3 are model only.** |
| Units and sample | c/C0 = c u_H H^2 / Q. Same time window as the other concentration figures. Read from the existing full-length xz slab (y = 352 m) and xy slab (z = 4 m) of the C++ basic pass. |

The AIJ data has no concentrations beyond x/H 1.5. The plane CSVs have x/H = 2 rows with velocities only (`c_C0` empty). The calling session found the same in the AIJ xlsx file.

### Points to know before showing them

These come from reading the code.

- The top row of `aij_conc_far` has a log x axis. The bottom row is linear.
- A group whose centre-plane values are all 0 is left out of both rows. This is likely for G1.
- In `sgs_rms_stations`, a large profile can cross the next station line. The scale bar value is the largest rms rounded to 1, 2 or 5 x 10^n, sometimes downward. Read values with the scale bar, not by the station spacing. The offset scale is set by the closest pair of stations (0.25 x/H by default), so all profiles are drawn narrow.
- The default stations and group names are not exercised by the tests, which pass their own.

## What was deliberately left alone

- The existing figures of both scripts are unchanged, including the far-wake `sgs_rms_profile`.
- No new C++ run and no new reducer run.

## How to check

```sh
python -m pytest tests/test_sgs_group_analysis.py tests/test_aij_sgs_groups.py

# on the lab PC
python scripts/plot_sgs_velocity.py --npz <folder>/sgs_velocity/sgs_velocity.npz
python scripts/compare_aij_concentration.py --set aij_caseh_sgs
```

To see the change: `git show -w 982520d`.

## Follow-up (scale bar)

`nice_scale` now rounds up (1, 2 or 5 x 10^n not below the largest rms), so no station profile is wider than the scale bar, which is 0.8 of the closest station gap. Before, it could round down (0.34 m/s gave a 0.2 m/s bar) and a profile could cross the next station line.

## Follow-up (colours in aij_conc_far.png)

Bug found on kaka's real figure: `plot_far` skipped a run with no positive value in a panel (G1, SGS off, at x/H 2 and 3) and so shifted the colour cycle for the runs after it, so at x/H 2 and 3 every line from G2 on had the colour of the run before (red G3 showed G4). Each run now has a fixed colour. The CSV was not affected: from it, G0 and G4 are the low pair at all three stations.
