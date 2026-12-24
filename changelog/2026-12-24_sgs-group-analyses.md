# AIJ SGS groups: particle heights and SGS velocity distribution (2026-12-24)

**Commits**: `ef5ed2f` (range `5db5069..ef5ed2f`, branch `analysis/aij-sgs-groups`)

**Goal**: Professor Inagaki (relayed by kaka, 2026-12-24) set the test for the SGS model:

- The model is right if the SGS velocity stays Gaussian over time.
- The velocity limiter is artificial. It must touch as few particles as possible: about 0.1 % instead of about 1 % with the present limit of 2 sqrt(e) = 2.449 sigma.
- The present limiter (reject the update, keep the old SGS velocity) is suspected of making particles collect near the wall.

Kaka asked what the existing data of the running AIJ sweep can show before a new simulation. The sweep is case `aij_caseh_640x352x192_sgs`, 8 LSM groups of 500 sources (groups are listed in [2026-12-17_aij-sgs-groups.md](2026-12-17_aij-sgs-groups.md)). Three analyses were set out:

| | Analysis | Status |
|---|---|---|
| A | The existing concentration comparison, plus two half windows | Kaka runs it. Not part of this commit |
| B | Particle heights per group, from the reducer snapshots | Approved by kaka, in this commit |
| C | Distribution of the stored SGS velocity, from the raw particle binaries | Approved by kaka, in this commit |

**Result**: Tested on synthetic data in the cloud only. `tests/test_sgs_group_analysis.py` (3 tests) and `tests/test_aij_sgs_groups.py` pass together (7 passed, Python 3.13). **Not tested on real data.** TSUBAME run time is not known. The code is written to work with Python 3.9 but has not been run with it.

## Commit ef5ed2f: group heights and SGS velocity distribution

| File | Change | Why |
|---|---|---|
| [physics_core/lsm_groups.py](../physics_core/lsm_groups.py) | New. Reads `lsm_groups.txt` (header `n_groups id_div box`, then `k_first k_last dedt cap cap_sigma sgs edge [name]` per group). Gives the group of a particle from source line `k = ID // 10000`. Sources outside every group get -1. `groups_from_ranges` builds the same list from `(name, k_first, k_last)`. | B and C both need it. |
| [data_loaders/run_sets.py](../data_loaders/run_sets.py) | `RUN_OPTION_KEYS` goes from `("n_sources",)` to `("n_sources", "source_first", "source_last")`. | B needs each group's source lines. |
| [run_sets.yaml](../run_sets.yaml) | Set `aij_caseh_sgs`: `source_first` / `source_last` added to every run, 500 sources each: G0 1-500, G1 501-1000, and so on to G7 3501-4000. Description updated. | All groups sit together in one `particle_reduced` folder. |
| [scripts/compare_group_heights.py](../scripts/compare_group_heights.py) | New (B). See below. | Tests the near-wall accumulation claim and the lofting problem on the particles themselves. |
| [scripts/reduce_sgs_velocity.py](../scripts/reduce_sgs_velocity.py) | New (C). Runs on TSUBAME, needs numpy only, reads the binaries twice. See below. | Tests "Gaussian or not" and how many particles a limit at k sigma would touch. |
| [scripts/plot_sgs_velocity.py](../scripts/plot_sgs_velocity.py) | New (C). Draws figures from `sgs_velocity.npz` on the PC and writes the summary CSV again. `--skip-group` leaves a group out. | Splits the heavy reduction (TSUBAME) from the plotting (PC). |
| [tests/test_sgs_group_analysis.py](../tests/test_sgs_group_analysis.py) | New, 3 tests: the groups file reader; snapshot binning and particle age; the reducer on synthetic binaries, plus both figure types. A Gaussian group gives kurtosis 3 within 0.1 and its share beyond 3 sigma within 25 % of theory. A clipped group has nothing beyond 3 and kurtosis below 2.9. | Checks the code without the run. |

No solver code, physics, or existing numerics changed. All new code only reads output.

## B: particle heights per group

Input is `<particle_reduced>/snapshots/snap_<n>.npz` from `reduce_particle_bins.py`. Snapshots hold a fixed fraction of all particles (reducer default `--snap-fraction 0.125`, every 5 outputs).

Particle age is **recomputed** from the ID and the output number (`--release-start 1500`, `--release-every 1`, `--dt-output 0.8`). The age stored in the snapshot depends on the `--release-start` the reducer was run with. The reducer's default is 1200, and kaka's run may have used it. The script warns if the two ages differ by more than one output.

Outputs go to `<figures>/aij_caseh_sgs/group_heights/`. "Noise" below means half the difference between the first and second half of the snapshot times.

| Output | What it measures | Why this statistic | Reference | Units and sample |
|---|---|---|---|---|
| `group_near_ground_vs_age.csv` / `.png` | Share of a group's particles below `--z-near` (4 m = z/H 0.0625, two cells) and their mean height, against age | Tests the accumulation claim. All particles start near the ground, and age is the same clock for every group | None published. Groups are compared with each other | Share 0-1, height / H (H = 64 m), age in s (bins 0 to 512 s) |
| `group_height_vs_x.csv` / `.png` | Mean height / H and near-ground share against distance behind the building | Tests lofting (plume too high downstream). Needs no concentration grid | None for mean height: the tunnel gives concentrations only | x/H 0-5 in steps of 0.25 from the leeward wall (x = 544 m), all ages, all y |
| `group_z_pdf.png` | Height distribution in x/H windows 0-0.5, 0.5-1, 1-1.5, 1.5-3 | Shows whether groups differ in a thin wall layer or over the whole profile | None | 1/(z/H), 2 m bins up to 128 m, all ages, all y |

The comparisons that answer the professor:

- G0 (reject at 2.449 sigma) against G7 (clip at 2.449 sigma). G7 also has the other fixes, so the difference is not from the limiter type alone.
- G7, G6, G5 (clip at 2.449, 3, 4 sigma): how much the limit level matters.
- G1 (SGS off): what the resolved flow does without any SGS velocity.

## C: SGS velocity distribution

**The estimate of sigma.** The solver does not save `e` at the particle, so each particle's `sigma = sqrt(2e/3)` is unknown. The script uses the rms of the stored SGS velocity of the same group in a small cell (`--cell 8 16 4` m) over the whole window. Each particle and component is then standardised: `xi = (u_s - cell mean) / cell rms`.

| Setting | Default |
|---|---|
| Outputs | `--first 1500 --last 3000 --stride 5` (every 4 s) |
| Box | x = wall - H to wall + 5H (480-864 m), y = 304-400 m, z = 0-128 m |
| Cells with fewer than `--min-count` particles of a group | 200; left out and counted as `skipped_share` |
| Regions (x/H from the wall; z/H) | `wall_layer` 0-3; 0-0.0625. `wake_low` 0-1.5; 0.0625-0.5. `roof_layer` 0-3; 0.75-1.25. `far_wake` 1.5-5; 0.0625-1. `box` -1-5; 0-2 |

Particles whose three SGS components are exactly 0 are left out of the statistics. Their share is reported as `zero_share` (G1 has SGS off; in other groups these are particles not yet updated).

| Output | What it measures | Why this statistic | Reference | Units and sample |
|---|---|---|---|---|
| `sgs_xi_pdf_<region>.png` | Distribution of `xi` per component and group, log scale, with lines at 2.449 and 3.29 | A Gaussian is a parabola on a log scale, so a cut-off, a pile-up or heavy tails show at once | Standard normal (Thomson 1987 well-mixed condition) [U] | Dimensionless; per region |
| `sgs_tail_share.png` | Share with `abs(xi) > k` against k (2, 2.449, 3, 3.29, 4, 5); bars from the two halves of the outputs | This is what a limit at k sigma would touch. The target is about 0.1 % (k = 3.29) | Gaussian: 4.6 %, 1.4 %, 0.27 %, 0.10 %, 0.006 %, 6e-5 % | Fraction per component; k in cell rms |
| `sgs_velocity_summary.csv` | Skewness, kurtosis, tail shares, `zero_share`, `skipped_share` per group, region, component, also per half | One table for "Gaussian or not" | Gaussian: skewness 0, kurtosis 3 (also written as a `gaussian` row) | Dimensionless |

`sgs_velocity.npz` also holds the cell mean and rms. These are in m/s, because the solver already writes `uvw_sgs` in m/s.

### Limits to state with the numbers

- Sigma still varies inside a cell and in time. A mix of Gaussians with different sigma has heavier tails (kurtosis above 3) than each one. Smaller cells reduce this but hold fewer particles.
- The data are samples at output times, not every step. For a steady process the share of time beyond k sigma is the same.
- A limited group's cell rms is below its sigma, because the tails are cut. So the cut shows a little above k: for a clip at 2.449 sigma, near `xi = 2.48`.
- G3 and G5 clip only at 4 sigma, so their shares beyond 2.449, 3 and 3.29 **approximate** what a limit at those levels would touch.
- The shares are per velocity component, not per particle. A limiter that acts if any of the three components is too large touches more particles than one component's share. How the solver applies the limit was not checked for this entry.
- An exact count per step needs a counter in the solver. It was proposed and not built.

## What was deliberately left alone

- No new simulation and no change to LBM-city. No solver counter.
- A (concentration comparison with two half windows) is kaka's run; this commit adds nothing for it.
- No change to the limiter itself. Choosing its level or what replaces a rejected velocity comes after these results.

## How to check

```sh
python -m pytest tests/test_sgs_group_analysis.py

# B, on the lab PC
python scripts/compare_group_heights.py --set aij_caseh_sgs

# C, on TSUBAME (Python 3.9 and numpy)
python3 -m scripts.reduce_sgs_velocity --bin-dir <particle .bin folder of aij_caseh_640x352x192_sgs> \
    --groups <LBM-city>/cases/aij_caseh_640x352x192_sgs/particle_position/lsm_groups.txt \
    --out <folder>/sgs_velocity
# then copy the folder to the PC
python scripts/plot_sgs_velocity.py --npz <folder>/sgs_velocity/sgs_velocity.npz
```

Before B, check that the snapshots cover the run. `reduce_particle_bins.py` defaults to `--first 1200 --last 1800`, while the sweep window here is outputs 1500-3000. The files on the lab PC were not checked. To see the change: `git show -w ef5ed2f`.

## Follow-up 768d1eb (docstrings)

- `compare_group_heights.py`: the comparison list now says that G0 vs G7 mixes three changes (limiter type, de/dt along the path, edge e). G2 and G4 show de/dt and edge alone, and G3 vs G0 shows the limiter alone (type and level together).
- `reduce_sgs_velocity.py`: the solver limits u, v and w separately (`Random_SGS_Velocity_Energy` is called once per component in `Advection_Particle_GPU.cu`, checked in LBM-city `mikael/lsm-sgs-groups`). So the shares are per component, and the share of particles with any component beyond k is up to 3 times larger.
- Thomson 1987 is marked [U] in both docstrings.
