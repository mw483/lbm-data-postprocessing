# AIJ SGS groups: two simple figures of the SGS velocity (2026-12-24)

**Commits**: `04cee6c` (range `4887095..04cee6c`, branch `analysis/aij-sgs-groups`)

**Goal**: Kaka found the `xi` pdf and tail-share figures of `plot_sgs_velocity.py` hard to explain. The audience first needs to understand rms, `xi` and a pdf. Kaka's rule (2026-12-24):

- A results plot must show a raw quantity that the professor recognises at a glance.
- It should be about as simple as a vertical profile of wind speed.
- Post-processed metrics are for our own interpretation of odd shapes.

Three figures were proposed. Kaka chose two:

| Proposal | Figure | Chosen |
|---|---|---|
| P1 | Profile of the SGS velocity rms against height, in m/s | Yes |
| P2 | Share of very fast particles per group | Yes |
| P3 | Raw histogram in m/s (needs the reducer to be rerun) | No |

This adds to the analysis C of [2026-12-24_sgs-group-analyses.md](2026-12-24_sgs-group-analyses.md). The old figures are still drawn, as backup.

**Result**: Checked on synthetic data only (`tests/test_sgs_group_analysis.py`). **Not checked on real data.**

## Commit 04cee6c: simple figures

| File | Change | Why |
|---|---|---|
| [scripts/plot_sgs_velocity.py](../scripts/plot_sgs_velocity.py) | New figure `sgs_rms_profile.png` / `.csv` (P1). See below. | A raw quantity in m/s, read like a wind profile. |
| [scripts/plot_sgs_velocity.py](../scripts/plot_sgs_velocity.py) | New figure `sgs_fast_share.png` / `.csv` (P2). See below. | One number per group for how often particles are very fast. |
| [scripts/plot_sgs_velocity.py](../scripts/plot_sgs_velocity.py) | New options: `--profile-x` (default `1.5 5.0`, in x/H), `--x-wall` (544 m), `--H` (64 m), `--share-region` (`far_wake`), `--share-component` (`w`). Docstring now names the two new figures as the ones to show. | Settings of the two figures. |
| [tests/test_sgs_group_analysis.py](../tests/test_sgs_group_analysis.py) | The reducer test now also checks both CSV files. The rms profile gives back the input sigma (0.05 m/s for w in the lowest layer, 0.20 m/s for u at z = 62 m) within 3 %. The Gaussian group's share is 0.27 % within 30 % of that value. The clipped group's share is 0. | Checks the new numbers without the run. |

Both figures are drawn from the existing `sgs_velocity.npz`. The reducer does not need to be rerun on TSUBAME. No solver code, physics or reducer numerics changed.

### P1: `sgs_rms_profile`

| | |
|---|---|
| What it measures | The typical size of the random (SGS) velocity at each height, for u, v and w. One line per group (the first group, G0, is thick black). The roof height is dotted. |
| Why this statistic | Purpose: compare the groups. A limiter that removes energy gives a lower line than a run without it. A setting that adds energy gives a higher line. A good limiter should hardly move the profile. |
| Reference | None published for this flow. The model's target is sigma = sqrt(2e/3), but `e` is not saved. |
| Units and sample | rms = sqrt(mean of u_s^2), in m/s. 4 m layers. Far wake, x/H 1.5-5 behind the leeward wall, across the y range of the reducer box. All outputs the reducer read. |

The far wake is kaka's choice of focus region: close to the building the wake makes box estimates poor.

### P2: `sgs_fast_share`

| | |
|---|---|
| What it measures | The percentage of a group's particles whose SGS velocity in w is more than 3 times the cell rms away from the cell mean. A cell is 8 x 16 x 4 m by default. |
| Why this statistic | Purpose: compare the groups with each other and with a bell curve. It answers "how often are particles very fast" with one bar per group. |
| Reference | A Gaussian (bell curve) gives 0.27 % beyond 3 sigma (dashed line). |
| Units and sample | Percent. Region `far_wake` (x/H 1.5-5, z/H 0.0625-1). Error bars are half the difference between the first and second half of the outputs. |

**Caveat**: the cell rms is not the particle's own sigma, because `e` varies inside a cell. This raises every bar. Compare the bars with each other, not only with the line.

### Points to know before showing them

These come from reading the code.

- Particles whose three SGS components are all exactly 0 are not counted. So G1 (SGS off) should not appear in either figure.
- The two figures treat thin cells differently. P2 leaves out cells with fewer than `--min-count` (200) particles of a group. P1 uses every cell.
- Each group's bar in P2 is measured against that group's own cell rms. A group with smaller velocities overall does not get a lower bar for that reason. Use P1 to see the size in m/s.
- The test runs with `--profile-x 0 1.5` and `--share-region box`. The default far-wake settings are not exercised by it.

## What was deliberately left alone

- The `xi` pdf figures, the tail-share figure and the summary CSV are unchanged.
- P3 (raw histogram in m/s) was not built.

## How to check

```sh
python -m pytest tests/test_sgs_group_analysis.py

# on the lab PC, with the npz copied from TSUBAME
python scripts/plot_sgs_velocity.py --npz <folder>/sgs_velocity/sgs_velocity.npz
```

To see the change: `git show -w 04cee6c`.
