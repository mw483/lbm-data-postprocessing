# AIJ SGS groups: run sets for the two halves of the window (2026-12-25)

**Commits**: `36caa74` (range `4e462ba..36caa74`, branch `analysis/aij-sgs-groups`)

**Goal**: a noise check of the group comparison in `aij_caseh_sgs`. A difference between groups that is smaller than the difference between the two halves of the window is not meaningful. The differences in question are mainly G0 and G4, with about 30 % lower ground concentration downstream than the other groups (as reported by the calling session, not rechecked).

kaka ran the C++ basic pass per group on two halves of the window and put the folders in `D:/lbm_results/aij_caseh_640x352x192_sgs/postprocess_particle`.

| Set | Outputs (both ends included) | Time (outputs x 0.8 s) |
|---|---|---|
| `aij_caseh_sgs_h1` | 1500-2250 | 1200-1800 s |
| `aij_caseh_sgs_h2` | 2251-3000 | 1800.8-2400 s |

The second half starts at 2251 so that output 2250 is not counted twice.

## Commit 36caa74: two run sets

| File | Change | Why |
|---|---|---|
| [run_sets.yaml](../run_sets.yaml) | New sets `aij_caseh_sgs_h1` and `aij_caseh_sgs_h2`. Each copies the 8 groups of `aij_caseh_sgs`. Only the window in the `particle_postprocess` folder names differs (`1500-2250_basic_<group>`, `2251-3000_basic_<group>`), plus the set description. | So that `compare_aij_concentration.py --set ...` can score each half. |

No script, solver or existing run set changed.

## How it was checked

- `get_run_set` loads `aij_caseh_sgs`, `aij_caseh_sgs_h1` and `aij_caseh_sgs_h2`.
- Both new sets equal `aij_caseh_sgs` with `1500-3000` replaced by their window (same groups, order, source ranges and other paths).
- **Not checked:** the files on the lab PC. The comparison script was not run on either new set.

## Known limits

- h1 starts at the first release (output 1500), so it includes the plume build-up (about the first 100 s: an estimate, not measured). Its far-downstream values may be biased low.
- The difference between h1 and h2 therefore mixes noise and this start-up effect.
- The commit adds no script that subtracts h1 from h2. The two sets of results have to be compared side by side.

## How to run and see the change

```sh
# on the lab PC
python scripts/compare_aij_concentration.py --set aij_caseh_sgs_h1
python scripts/compare_aij_concentration.py --set aij_caseh_sgs_h2

git log 4e462ba..36caa74
git diff -w 4e462ba..36caa74
```
