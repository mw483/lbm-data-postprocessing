# Size-bin comparison for gravity runs (2026-12-01)

**Commit**: `f8d5d20` (range `44251cb..f8d5d20`, branch `analysis/size-bins`, from `main` at `44251cb`)

## Context

kaka ran the first particle-gravity test: LBM-city case `flat_128x128x128_gravity` on branch `mikael/particle-gravity`. It is a flat, neutral, periodic 256 m box with 4 size bins (tracer, PM2.5, PM10, 30 um) and 1000 sources per bin. Bin i owns source-number block i, where source number = particle ID // 10000. The settling speeds are in `particle_position/particle_bins.txt`.

The results are needed for the weekly professor meeting, to decide whether gravity matters for PM2.5. The basic C++ post-processing and `scripts/reduce_particle_bins.py` add all bins together, so they cannot show a gravity effect. kaka asked for the reducer route on 2026-12-01 ("quickly get the repo 2 analysis done", "we have to run the reducer anyway").

## Decisions

- Every comparison is a bin against the tracer bin of the same run. All bins use the same sources and the same flow, so the difference is gravity plus sampling noise.
- Errors come from block means (5 consecutive blocks of outputs, default `--blocks 5`), not from per-output scatter. Outputs are correlated in time, so per-output scatter would give errors that are too small.
- The reducer uses numpy only and runs on TSUBAME on the raw `index*-<n>.bin` and `position*-<n>.bin` files. It writes a small `size_bins.npz`. Plots are made afterwards on the PC.
- Defaults fit the test case: release start output 1125, outputs 1250 to 1800 (100 s after the first release), 256 m box.
- Plot docstrings carry the explanation (what, why, reference, sample) required by the repository CLAUDE.md.
- Reference lines: only the still-air fall `-v_s t` in the height-vs-age figure. The profile and ratio figures have no reference (stated in the docstrings).

## Commit f8d5d20: reducer, statistics module, plots

| File:function | Change | Why |
|---|---|---|
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`read_bins_file`, `bin_lookup`, `bin_of` | New. Reads `particle_bins.txt` (header: number of bins and `id_div`; one row per bin with `k_first`, `k_last`, `v_set`, `d_um`, `rho`, name). Builds a lookup table from source number to bin index and maps particle IDs through `ID // id_div`. Sources in no bin get -1. | Bin of a particle is fixed by its source number. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`new_acc`, `add_output` | New. Accumulators per bin: count, sum z and sum z^2 against particle age (in outputs); x-z count histogram; per-output total count and near-ground (z < `z_ground`) count. | Gives mean and spread of height vs age, concentration map, and the series needed for block errors. Memory is independent of particle number. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`age_profile`, `blocks_of`, `block_means`, `block_ratio_to_first` | New. Mean and std z per bin and age. Block means and standard error of the mean over n consecutive blocks (trailing outputs dropped); ratio of each bin to column 0 (tracer) per block, then mean and standard error. Raises an error for fewer than 2 blocks. | Honest noise level for time-correlated outputs. |
| [scripts/reduce_size_bins.py](../scripts/reduce_size_bins.py):`main` | New. Options `--bin-dir --bins --out` (required), `--first 1250 --last 1800 --stride 1 --release-start 1125 --dt-output 0.8 --max-age 200 --lx 256 --lz 256 --dx-x 8 --dz 1 --z-ground 2`. Loads each output with `data_loaders.particle_bin.find_ranks` / `load_step`, computes bin and age, calls `add_output`, writes `size_bins.npz` (accumulators, `bins_json`, `meta_json`). Missing outputs are skipped with a warning. | Runs where the data is. Age = `n - (release_start + (ID % id_div - 1))`. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`plot_height_vs_age` | New. Figure `size_bins_height_vs_age.png`: mean height vs time since release per bin, and bin minus tracer with the dashed still-air line `-v_s t`. Ages with fewer than `--min-count` (1000) particles are not drawn. | Most direct gravity signal. The dashed line is the reference. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`plot_profiles` | New. Figure `size_bins_profiles.png`: concentration vs height (box average, per output) and ratio to tracer. No reference. | Shows whether heavier particles gather near the ground. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`plot_ground_vs_x` | New. Figure `size_bins_ground_vs_x.png`: concentration for z < `--z-ground` (default 2 m) vs x, and ratio to tracer with Poisson error bars. The docstring states that Poisson errors are an underestimate because particles are correlated. | Near-ground air is the health-relevant quantity for PM2.5. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`write_summary` | New. `size_bins_summary.csv`: per bin, d, v_s, particles in box, near-ground count, near-ground ratio to tracer, each with block standard error, and mean z. | The block errors are the noise level to compare differences against. |

## How it was checked

- Synthetic binaries only: 4 bins, one with an exaggerated settling speed of 0.3 m/s, with a mirror at the ground. The reducer and all three plots ran. The exaggerated bin follows `-v_s t` until it reaches the ground.

## Not checked

- Real data: the real `flat_128x128x128_gravity` output has not been read.
- Python 3.9 on TSUBAME. The code is written to be 3.9 compatible and was tested on 3.13.
- Runtime and memory on the full run.
- No unit tests were added to `tests/`; the commit shows none.

## Open items and known limits

Items below were read from the code, not run.

- The age formula assumes the release number is `ID % 10000`, one-based, with one release per output starting at `--release-start`. This matches the defaults for the test case but was not compared with the LBM-city source.
- `--z-ground` exists in both scripts. The reducer fixes the near-ground series (used in the summary CSV) at its own value, while the plot option only changes the ground-vs-x figure. If they differ, the figure and the CSV refer to different layers. Both default to 2 m.
- `mean_z_m` in the CSV comes from the 1 m histogram bins, over all particle ages.
- Particles outside the histogram range (x or z beyond the box) are not in the x-z histogram, but they are in the per-output totals. Not expected in a periodic box, not checked.
- `--ly` (256 m) is given to the plot script by hand, not stored by the reducer. The x-axis label "sources at 8-20 m" in the ground figure is fixed text.
- Five blocks of about 110 outputs each (551 outputs read at stride 1) is the default; this was not tuned.

## How to see the change

```sh
git log --oneline 44251cb..f8d5d20
git diff --stat 44251cb f8d5d20
git show f8d5d20
```

Run order:

```sh
python3 scripts/reduce_size_bins.py --bin-dir <bin folder> --bins <case>/particle_position/particle_bins.txt --out <folder>/size_bins_reduced
python scripts/plot_size_bins.py --reduced <folder>/size_bins_reduced/size_bins.npz --out <figure folder>
```
