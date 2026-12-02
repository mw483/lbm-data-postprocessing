# Size-bin sensitivity and super-particle weight (2026-12-02)

**Commits**: `e165128` (range `63ae827..e165128`, branch `analysis/size-bins`)

**Goal**: Support the sensitivity test the professor asked for on 2026-12-02, and add a "representative particle" (super-particle) weight, so a bin count can be read as ug/m3. Extends [2026-12-01_size-bin-comparison.md](2026-12-01_size-bin-comparison.md).

**Result**: Tested on synthetic binaries only (9 bins). Bins with a large v_s recover v_s to within about 1e-3 m/s. Bins with a small v_s are dominated by noise of about 1.2e-3 m/s with 40 particles per bin. The earlier 4-bin synthetic `size_bins.npz` still plots. Not tested on real data.

## Context

The professor (2026-12-02, via kaka) asked for:

- A sensitivity test of the gravity feature. LBM-city case `flat_128x128x128_gravity_sens`:
  - fixed diameter 2.5 um with densities 1000, 2500 and 5000;
  - fixed density 1000 with diameters from 1 to 30 um.
- A "representative particle": one simulated particle stands for many real ones. It is a super-particle weight per bin, the column `weight_ug` in `particle_bins.txt` written by LBM-city.

Earlier results from the 4-bin run: PM2.5 was indistinguishable from the tracer. The mean-height gap of PM10 and of the 30 um bin followed `-v_s t` before ground contact.

Idea behind the new figure: once the settling speed v_s is known, d and rho should not matter separately. All bins should fall on one curve against v_s. Bins from the density sweep and the diameter sweep with the same v_s should agree.

## Commit e165128: sensitivity plot, measured fall speed, weight

| File | Change | Why |
|---|---|---|
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`read_bins_file` | Each bin row now also has `weight_ug`, read from column 8 (`s[7]`) when a row has more than 8 fields; otherwise `nan`. The name is still the last field. | Reads the super-particle weight from LBM-city `particle_bins.txt`. Old files without the column give `nan`. |
| [physics_core/size_bin_stats.py](../physics_core/size_bin_stats.py):`fall_speed` | New. For each bin, minus the least-squares slope through the origin of (mean z of bin minus mean z of tracer) against age, using ages `0 < age <= t_fit`. Ages need at least `min_count` (1000) particles in both the bin and the tracer, and at least 3 such ages are needed; otherwise `nan`. Returns the speed and a rough standard error. | Turns the height gap into one number per bin that can be compared with the Stokes input v_s. Fitting only the first `t_fit` seconds avoids the ground, where the gap stops growing. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`plot_sensitivity` | New figure `size_bins_sensitivity.png`, shared log x axis v_s. Top: measured fall speed against v_s with the 1:1 dashed line (the Stokes input; this is a code check). Bottom: near-ground concentration ratio to the tracer with the 5-block errors; no reference. Circles are rho = 1000, squares are other densities. Only bins with v_s > 0 are drawn. Returns `None` (no figure) with fewer than 2 settling bins. Top y axis is `symlog` with `linthresh=1e-4`. | The sensitivity analysis the professor asked for. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`write_summary` | New signature `(d, out, n_blocks, z_ground_m, meas=None, meas_se=None)`. New columns in `size_bins_summary.csv`: `rho`, `fall_speed_measured_m_s` and its `se`, `near_ground_per_m3`, `weight_ug`, `near_ground_ug_m3`. Near-ground per m3 = block-mean near-ground count divided by `lx * ly * z_ground`. Near-ground ug/m3 = that value times `weight_ug`. If no fall speed was computed, the measured columns are `nan`. | Gives the concentration in particles/m3 and, with the weight, in ug/m3. |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`main` | New option `--t-fit` (default 15 s). The summary is written with the measured fall speeds. | 15 s is before most particles reach the ground (release height 8-12 m). |
| [scripts/plot_size_bins.py](../scripts/plot_size_bins.py):`COLORS` | List extended from 8 to 16 colours (tracer first). | The sensitivity run has more bins than 8. |

### Details of the fall-speed fit

- Fit: gap(t) = mean z(bin, t) minus mean z(tracer, t). Speed = minus (sum of t x gap) / (sum of t squared) over the usable ages.
- The standard error comes from sigma_z / sqrt(n) per age, treating the two bins and the ages as independent samples. The docstring says this is a rough guide only. The bins share the same flow, which makes the true error smaller. Particles are counted at many outputs, which makes it larger. The two effects work in opposite directions.
- Old behaviour of the summary CSV: columns `bin, d_um, v_set_m_s, particles_in_box, se, near_ground, se, near_ground_ratio_to_tracer, se, mean_z_m`. They are all still there, with the new columns inserted (`rho` and the measured speed after `v_set_m_s`, three weight columns at the end). Scripts that read the CSV by column position must be updated.
- The reducer and `size_bins.npz` are unchanged. No physics or solver setting is changed. To revert, check out `63ae827`.

## Open points

- The near-ground ug/m3 uses the box volume `lx * ly * z_ground` and `weight_ug` from `particle_bins.txt`, which LBM-city defines (7e23fad) as the mass of real particles one simulated particle stands for: emission_ug_s x release interval / sources per bin.
- The reference for the top panel is the model's own input (Stokes with slip). It checks the code, not the physics. The bottom panel has no reference.

## What was deliberately left alone

- The reducer `scripts/reduce_size_bins.py` and the other three figures.
- The LBM-city side: `particle_bins.txt` and the case `flat_128x128x128_gravity_sens` are written there, not here.

## How to check

```sh
python scripts/plot_size_bins.py --help                      # new option --t-fit
python scripts/plot_size_bins.py <size_bins.npz> --out <folder> --t-fit 15
```

Look at `size_bins_sensitivity.png` and the new columns of `size_bins_summary.csv`. Argument names other than `--t-fit`, `--out`, `--z-ground`, `--min-count` and `--blocks` are not recorded here; see `--help`. Real-data test still to do: run the reducer on TSUBAME for `flat_128x128x128_gravity_sens`, then plot.
