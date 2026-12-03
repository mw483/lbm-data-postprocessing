# Size bins: deposit files and measured deposition velocity (2026-12-03)

**Commits**: `5874897`, `529ffd5` (released count includes `--stride`) (range `4f11032..5874897`, branch `analysis/size-bins`)

**Goal**: Read the ground-deposit output of LBM-city and compare the two ground modes with a theory number. LBM-city has a new ground condition `flg_ground` (1 = absorb, 2 = deposition velocity). The professor asked to test dry deposition instead of reflection. kaka wants both modes compared with a theory value. Extends [2026-12-01_size-bin-comparison.md](2026-12-01_size-bin-comparison.md) and [2026-12-02_size-bin-sensitivity.md](2026-12-02_size-bin-sensitivity.md).

**Result**: Tested on synthetic data with known deposition rates, at `--stride` 1 and 2. The measured deposition velocity returned the input within one standard error (PM2.5 2.06e-3 vs 2.12e-3 m/s, PM10 7.94e-3 vs 7.67e-3 m/s, 30 um 3.52e-2 vs 3.51e-2 m/s). Old 8- and 9-column `particle_bins.txt` files still read (checked). Not run on real data yet.

## Context

Runs with `flg_ground` 1 or 2 write `deposit<rank>-<n>.bin`. Each file starts with a uint32 byte count. Then come records of int32 ID, float32 x, float32 y, int32 LBM step. One record is one particle that reached the ground.

Why the measured deposition velocity:

- Mode 2 (`flg_ground` = 2): it is a code check. The measured value must return the input `v_dep`.
- Mode 1 (`flg_ground` = 1): it is the theory comparison. The measured value should approach the perfect-sink limit (aerodynamic limit).

Reference for the input `v_dep`: Zhang et al. 2001 with the Emerson et al. 2020 coefficients, as in GEOS-Chem `drydep_mod.F90`. **[U]**: the papers were not opened.

## Commit 5874897: deposit reader, accumulators, deposition figure

| File | Change | Why |
|---|---|---|
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`read_bins_file` | Reads columns by name from the `# k_first k_last ...` header line of `particle_bins.txt` (map `_COLUMN_KEYS`). New key `v_dep` (from `v_dep[m/s]`; `d_ae[um]` is read as `d_um`). A line without that header is read by its column count (`_OLD_LAYOUTS`: 8 columns = 2026-11-30 layout, 9 columns = layout with `weight_ug`). Other counts raise `ValueError`. Missing values: `v_dep` 0.0, `d_um`, `rho`, `weight_ug` nan. | The bins file gained a `v_dep` column. Reading by name is safe against further columns. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`DEPOSIT_DTYPE`, `read_deposits` | New. Reads one deposit file: uint32 byte count, then records (`id`, `x`, `y`, `step`). Raises `ValueError` if the header byte count differs from the bytes in the file. | Reader for the new output, with a consistency check. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`new_deposit_acc`, `add_deposits` | New accumulators per bin: `dep_series` (deposits per output), `dep_x` (deposits per x bin, same edges as the concentration map), `dep_age` (deposits per age at deposition, in outputs). Particles in no bin (`b` = -1) are ignored. | Raw counts for the figure and the measured deposition velocity. |
| [scripts/reduce_size_bins.py](../scripts/reduce_size_bins.py) | If `deposit*-*.bin` files exist in `--bin-dir`, it fills the deposit accumulators and prints the file count. For each read output n it reads the deposit files of outputs `n - stride + 1 .. n`, all ranks. The age at deposition is `step // steps_per_output - (release_start + release number - 1)`. `meta` gets `deposits` (true or false). Without deposit files nothing changes. | With `--stride` > 1 the deposit files of the skipped outputs are still read, so no deposit is lost. |
| [scripts/reduce_size_bins.py](../scripts/reduce_size_bins.py) | New option `--steps-per-output` (default 100, the solver's `pout`). `--z-ground` default stays 2.0; only its help text changed ("default 2 = dx, the deposition layer"). | The step in the record has to be turned into an output index for the age. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`effective_vdep` | New. Measured deposition velocity per bin = (deposits per second) x h / (particles below h). h = the reducer's `z_ground` (= dx). Seconds per output = `dt_output` x stride. Mean and standard error over `--blocks` time blocks (ratio per block, then block mean). nan without deposit data. | The flux over concentration in the deposition layer is the definition of a deposition velocity. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`aero_limit` | New. `v_s + 0.4 u* / ln(z_ref / z0)`, with kappa = 0.4 and `z_ref = z_ground / 2` (= dx/2). | Largest deposition velocity a perfect sink allows (surface resistance 0). |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`plot_deposition` | New figure `size_bins_deposition.png`. Top: deposits per metre of x per released particle, one line per bin. Bottom: bars of the measured deposition velocity with block standard errors, outlined bars for the input `v_dep` (mode 2), red marks for the perfect-sink limit (only with `--u-star`). Bottom y axis is `symlog`, `linthresh=1e-4`. No figure without deposit data. The released count per bin is outputs read x stride x sources per bin (one release per source per output; bins have equal source blocks). | The figure for the deposition test. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`write_summary` | New arguments `u_star`, `z0`. New columns at the end of `size_bins_summary.csv`: `deposits_per_output`, `v_dep_measured_m_s`, `se`, `v_dep_input_m_s`, `perfect_sink_limit_m_s` (nan without `--u-star`). Earlier columns unchanged. | Numbers next to the figure. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`main` | New options `--u-star` (default none) and `--z0` (default 0.01 m). | Inputs of the perfect-sink limit. |

### How the figure and the numbers are meant to be read

1. What it measures: how fast particles are taken out of the air near the ground. The measured deposition velocity is the number of deposits per second, times the layer height, divided by the number of particles in that layer.
2. Why this statistic: the purpose is to compare the two ground modes with theory. For mode 2 the question is whether the code returns the input. For mode 1 it is whether a perfect sink reaches the aerodynamic limit.
3. Reference: Zhang et al. 2001 with Emerson et al. 2020 coefficients (GEOS-Chem `drydep_mod.F90`) **[U]**. The perfect-sink limit uses a neutral log law, which is an assumption, not a checked value.
4. Units and sample: m/s; deposits per m per released particle in the top panel. Averages over the outputs read, errors from `--blocks` time blocks (default 5). Layer height = `z_ground`.

### Behaviour that changes

- Old behaviour: the reducer and the plots ignored deposit files, and `read_bins_file` took columns by position.
- New behaviour: as above. Runs without deposit files give the same figures as before. The summary CSV has five new columns at the end.
- To revert: check out `4f11032`.

## What was deliberately left alone

- No change to the solver or to any run setting.
- Real data: not touched. The input `v_dep` values were not compared with Zhang et al. 2001.
- The `z_ref = dx/2` and neutral log law in the perfect-sink limit are assumptions, kept simple.

## Open points

- Run on real deposition runs (`flg_ground` 1 and 2) and compare with the synthetic check.
- Open the Zhang et al. 2001 and Emerson et al. 2020 papers and check the coefficients and the form of the limit.
- `--u-star` has to be given by hand (the help text gives 0.22 m/s as an example); the script does not read it from the run.

## How to check

```sh
# on TSUBAME or where the binaries are (deposit files in --bin-dir are found automatically)
python scripts/reduce_size_bins.py --bin-dir <folder> --out <folder>/size_bins_reduced --stride 1 --steps-per-output 100
# on the PC
python scripts/plot_size_bins.py --reduced <out>/size_bins.npz --out <figure folder> --u-star 0.22 --z0 0.01
git show -w 5874897
```
