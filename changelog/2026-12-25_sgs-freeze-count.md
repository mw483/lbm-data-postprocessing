# AIJ SGS groups: count of frozen SGS velocities (2026-12-25)

**Commits**: `a215924` (range `de75f9a..a215924`, branch `analysis/aij-sgs-groups`)

**Goal**: test a possible cause of two differences in the AIJ group sweep. kaka approved building this "freeze count" on 2026-12-25.

**Result**: tested on synthetic binaries only. Not run on real data, so there is no finding about the groups yet.

## Context

The numbers below are as reported by the calling session and were not rechecked.

| Observation in the AIJ sweep | G0, G4 (present limiter) | Other groups |
|---|---|---|
| SGS velocity rms in the far wake | 0.15-0.35 m/s, growing with height | about 0.05 m/s for G2 and G5-G7, about 0.1 m/s for G3 |
| Ground concentration downstream (x/H 1.5-3) | about 30 % lower | |

**Hypothesis (not verified).** The present limiter rejects the whole update beyond 2 sqrt(e). The decay term is rejected with it. de/dt taken at a fixed point also does not shrink the SGS velocity when a particle moves to lower e. So velocities above the local limit get stuck ("frozen velocity", item 3 of the professor's review). Taking de/dt along the path (G2) or clipping (G3) is expected to remove this.

## The statistic

| | |
|---|---|
| What it measures | The share of particles whose SGS velocity component is bit-for-bit the same at output n and n+1 (0.8 s, 100 solver steps apart). |
| Why this statistic | A code check: do SGS velocities get stuck? Every step adds a Gaussian kick, so an equal value points to all 100 updates being rejected. It needs no normalisation, which follows kaka's rule that result plots show a raw quantity, about as simple as a wind profile. |
| Reference expectation | No theory or experiment. A scheme without freezing should give 0. Expected under the hypothesis: high for G0 and G4, about 0 for the others. |
| Units and sample | % in the figures, fraction in the summary CSV. Outputs 1500-2999, one pair every 10 outputs (150 pairs if no file is missing). All y. |

Why equal values point to rejection: in `Random_SGS_Velocity_Energy` (LBM-city `mikael/lsm-sgs-groups`, `src/Math_Lib_Particle_GPU_inc.h`) a rejected update returns an increment of exactly 0. With clipping the limit follows e at the particle, so clipped values are not expected to repeat (inferred, not tested). One exception is listed under "Open items and known limits".

## Commit a215924: reducer, plots, test

| File | Change | Why |
|---|---|---|
| [scripts/reduce_sgs_freeze.py](../scripts/reduce_sgs_freeze.py) (new): `main`, `read`, `match` | Runs where the binaries are (TSUBAME; numpy only). Matches the particles of outputs n and n+1 by ID. Counts bit-identical `uvw_sgs` for u, v, w and all three at once, per group, x/H bin and height bin (position at output n). Pairs with all three components 0 at both outputs (G1, SGS off) are counted apart. Writes `sgs_freeze.npz` and `sgs_freeze_summary.csv`. | To count stuck velocities from the existing binaries. |
| [scripts/plot_sgs_freeze.py](../scripts/plot_sgs_freeze.py) (new): `main`, `window_bins` | `sgs_freeze_profile.png` / `.csv`: frozen % against height, one row per x/H window, one column per component, one line per group (G0 thick black). `sgs_freeze_share.png`: one bar per group, default component w. Groups with no live pairs (G1) are not drawn. | The profile shows where velocities get stuck. The bar chart gives one number per setting. |
| [tests/test_sgs_group_analysis.py](../tests/test_sgs_group_analysis.py): `test_reduce_sgs_freeze` | Synthetic binaries with shuffled particle order. Half of one group's w is copied to the next output. | Checks the ID matching and that exactly the copied share is recovered. |

Defaults:

| Option | Default |
|---|---|
| `--first`, `--last`, `--stride` | 1500, 2999, 10 |
| `--x-edges-h` (x/H from the leeward wall, `--x-wall` 544 m, `--H` 64 m) | -1 0 0.5 1 1.5 2 3 5 12 |
| `--dz`, `--zmax` (reducer) | 4 m, 192 m |
| `--windows` (plot) | 0-1.5 (near wake), 1.5-5 (far wake) |
| `--zmax` (profile plot) | 128 m (2H) |
| `--component` (bar chart) | w |

No solver code, run set or existing script changed.

## How it was checked

- `python -m pytest tests/test_sgs_group_analysis.py` was run for this entry (Python 3.13): 4 passed.
- In the synthetic test the frozen share of w is recovered exactly, and the group with re-drawn values gives 0.
- **Not checked:** real data, TSUBAME run time, and an actual run under Python 3.9.

## Open items and known limits

- The hypothesis is untested until the reducer is run on the real binaries.
- **Zero e also gives equal values.** The solver function returns 0 as the increment when e = 0 at the particle, under every limiter setting. A nonzero SGS velocity there is counted as frozen although nothing was rejected. How often this happens in this case is not known.
- **G2 still uses the rejecting limiter** (`cap` 0 in `lsm_groups.txt`, as do G0 and G4). The expectation of about 0 for G2 depends on the hypothesis that de/dt along the path prevents long runs of rejections.
- The count sees only a full 0.8 s without any change. A velocity rejected on some of the 100 steps is not counted.
- A wall or ground reflection can flip the sign of a stored component. Such a particle may not be counted even if every update was rejected (inferred from the solver code, not tested).
- The bar chart is titled "whole domain", and the summary CSV is described the same way. Both include only particles inside the bins: x/H -1 to 12 and z below 192 m.

## How to run and see the change

```sh
# on TSUBAME
python3 -m scripts.reduce_sgs_freeze --bin-dir <..._particle_aij_caseh_640x352x192_sgs> \
    --groups <LBM-city>/cases/aij_caseh_640x352x192_sgs/particle_position/lsm_groups.txt \
    --out <folder>/sgs_freeze

# on the PC, after copying --out
python scripts/plot_sgs_freeze.py --npz <folder>/sgs_freeze/sgs_freeze.npz

git log de75f9a..a215924
git diff -w de75f9a..a215924
```
