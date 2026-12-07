# Changelog

Notes on what changed in this repo and why. Each file covers one piece of work. Written so you can read it once and understand every change without opening the diffs.

## Index

| Date | File | What it covers | Commits |
|---|---|---|---|
| 2026-10-01 | [2026-10-01_cleanup-structure.md](2026-10-01_cleanup-structure.md) | Branch `cleanup/structure`: hygiene, installable library, archive, particle velocity-unit fix, shared wind and PyVista code, pytest checks | `5f32002` `1b48476` `575d2e8` `c6a3cfc` `20493e6` `2b7e95b` `37411b4` `87262d1` |
| 2026-10-05 | [2026-10-05_ask-dont-assume.md](2026-10-05_ask-dont-assume.md) | CLAUDE.md: new "Ask, don't assume" rule above the workflow steps; no code changed | `ddaee2a` |
| 2026-10-05 | [2026-10-05_presentation-scripts.md](2026-10-05_presentation-scripts.md) | Branch `analysis/presentation-oct`: transit time to first sensor entry (bug fix), raw-count TTDs, per-machine `local_paths.yaml`, Parquet cache, side-by-side live demo for the 2026-10-07 talk | `4fea15c` `588fadb` `3490c20` `af2a382` `53f0b81` |
| 2026-10-06 | [2026-10-06_particle-stats-animation.md](2026-10-06_particle-stats-animation.md) | Branch `analysis/presentation-oct`: particle u, v, w statistics vs height, TTD statistics table, real-time source-to-sensor animation, optional `wind_outputs` path. Not run on real data | `771df9f` `b96f838` `c3bc27d` |
| 2026-10-16 | [2026-10-16_scalar2-output-reader.md](2026-10-16_scalar2-output-reader.md) | Branch `analysis/scalar2-outputs`: reader for the scalar2 solver CSV statistics, central-moments module, inventory script, per-window profile script. Run folders now `<case>/<date>_<tag>` via `lbm_results`. Not run on real data | `b928177` `cb29aee` `e279e5e` |
| 2026-10-16 | [2026-10-16_map-3d-viewer.md](2026-10-16_map-3d-viewer.md) | Branch `analysis/scalar2-outputs`: 3D viewer for map sets (topography, building, vegetation) with face-only building meshes, crop, picking and source overlay; map reader handles touching Fortran values. Run on the Jakarta map in the cloud only, not on the PC. Follow-up: `--case` reads an LBM-city case's map set through the optional `lbm_cases` path | `08fdcab` `6da5fe3` `facb558` `bb53352` |
| 2026-10-19 | [2026-10-19_velocity-stress-and-heatmaps.md](2026-10-19_velocity-stress-and-heatmaps.md) | Branch `analysis/scalar2-outputs`: velocity and Reynolds stress profiles per window (as is and / Ub, Chang et al. 2009 style), y-averaged x-z heatmaps of U, W, sigma_w, TKE with shared colour scale, GIF and MP4. Run on copies of real output in the cloud, not on the lab PC | `0abeba0` `70483dd` `bf0f9a7` |
| 2026-10-19 | [2026-10-19_particle-density-statistics.md](2026-10-19_particle-density-statistics.md) | Branch `analysis/scalar2-outputs`: reader, statistics and script for the C++ particle density outputs (counts to concentration per m^3 per snapshot, C(z), y-mean C(x) with block bands, residence time), convective vs neutral. Run on copies of real output in the cloud, not on the lab PC. Notes a possible rank-boundary jump in near-ground C | `e7260ed` `a50be0f` |
| 2026-10-20 | [2026-10-20_particle-bin-statistics-animation.md](2026-10-20_particle-bin-statistics-animation.md) | Branch `analysis/scalar2-outputs`: reducer for the raw particle binaries (TSUBAME, Python 3.9, numpy), dispersion against particle age, SGS rank-boundary check, `convective_scales` (z_i, w*), particle animations xz / xy / 3d (port of `particle_visual.m`). Tested on synthetic binaries in the cloud only, not on real data or the PC | `b858366` `4a1c79c` `6e5fdb9` |
| 2026-10-21 | [2026-10-21_explain-statistics-rule.md](2026-10-21_explain-statistics-rule.md) | CLAUDE.md: new section "Explaining statistics and figures": every figure or statistic comes with what it measures, why this statistic (purpose of the analysis first), reference expectation with citation ([U] if unchecked), and units, normalisation and sample. No code changed | `47ddbb3` |
| 2026-10-26 | [2026-10-26_run-sets.md](2026-10-26_run-sets.md) | Branch `analysis/scalar2-outputs`: named run sets in `run_sets.yaml`, `--set NAME` on seven comparison scripts, outputs in `<figures>/<set>/<topic>/` with a `runs.yaml` manifest, optional `lbm_reduced` root, 514 figures moved to `figures/flat512_conv_vs_neutral/`, CBL-scaled figure holds all runs. Tested on synthetic data in the cloud for one script; others lint-checked only | `b221977` `e36036e` `e3742d7` `03524d0` |
| 2026-10-26 | [2026-10-26_window-scatter.md](2026-10-26_window-scatter.md) | Branch `analysis/scalar2-outputs`: `compare_window_scatter` compares the run-to-run spread of the `prof*.csv` window means (U, var_u, var_w, cov_uw, flux_wt; layer 100-400 m) with each run's window-to-window change, to judge whether the 20261011 vs 20261026 gap is more than seed noise. Unit tests and synthetic smoke run only, not run on the real data | `25ca674` |
| 2026-10-28 | [2026-10-28_jakarta-map-analysis.md](2026-10-28_jakarta-map-analysis.md) | Branch `analysis/scalar2-outputs`: urban morphology library (lambda_p, H_av, lambda_f, building groups, tiles), map georeference helpers, and `scripts/jakarta-map-analysis/` (consistency checks, location fit against OSM polygons, statistics, figures). Run on the 12 m map in the cloud only, not on the PC. Map matches 2023 OSM buildings (iou 0.75), not the 2017 strip (0.42) | `74e9157` `3a6f2c9` |
| 2026-10-29 | [2026-10-29_jakarta-map-reference-comparison.md](2026-10-29_jakarta-map-reference-comparison.md) | Branch `analysis/scalar2-outputs`: `compare_reference` compares the 12 m Jakarta map with DEMNAS terrain, GHSL built-up fraction and building height (AGBH, ANBH) per 100 m pixel, and with its source rasters. Built area agrees (23.1 vs 23.7 km2), heights 35 % lower than GHSL, terrain 2.3 m below DEMNAS (cause unknown), map is a close relative of the source building raster but not the same file. Run in the cloud only, not on the PC | `92da746` |
| 2026-11-01 | [2026-11-01_cbl-scales-and-station-profiles.md](2026-11-01_cbl-scales-and-station-profiles.md) | Branch `analysis/scalar2-outputs`: z_i, w*, t* per window vs jump model, profiles in mixed-layer scaling with Lenschow 1980 and linear-flux curves, profiles at x stations with spread as error bar, run set `flat2048_long`. Run on the 512 runs only; reference formulas still [U]; particle validation not included | `7bc165d` `7d661fe` `c59274f` |
| 2026-11-01 | [2026-11-01_particle-dispersion-validation.md](2026-11-01_particle-dispersion-validation.md) | Branch `analysis/scalar2-outputs`: particle validation in convection (item 3 of the plan): per-source plume histogram in the reducer, `plot_dispersion_validation` against Willis & Deardorff / Stull ch. 19 and the unstable Prairie Grass runs, Prairie Grass reader, Monin-Obukhov fit [U]; a run in `run_sets.yaml` can be given as explicit folders (kaka's Z: drive). Synthetic data and real Prairie Grass only; not run on real particles, reducer must be rerun for the long run | `3093e32` `9589d36` `a65cf38` |
| 2026-11-01 | [2026-11-01_survival-and-near-wall-checks.md](2026-11-01_survival-and-near-wall-checks.md) | Branch `analysis/scalar2-outputs`: checks that particle losses at the domain edges do not distort the long-run dispersion figures: survivor-weighted plume (reducer first pass, `--no-survivor-pass`), survival and plume front with the first exit marked on every X figure, share above z_i, per-age z_i and w*, near-wall zoom (0-40 m). Unit tests and synthetic runs only, not run on the long-run data; reducer must be rerun on TSUBAME | `fb1c21c` `1633136` |
| 2026-11-02 | [2026-11-02_repo1-scripts-folder.md](2026-11-02_repo1-scripts-folder.md) | Branch `analysis/scalar2-outputs`: the 31 scripts for the older repo 1 runs (added 2026-06-01 to 2026-10-06) moved to `scripts/repo1_runs/` in four topic folders (pure renames, history kept); their `../figures` style paths now start from `REPO_ROOT`; new folder README. Compiled and import-checked only, scripts not run | `23ff4bb` `4425351` |
| 2026-11-02 | [2026-11-02_flat2048-long-lab-pc-paths.md](2026-11-02_flat2048-long-lab-pc-paths.md) | Branch `analysis/scalar2-outputs`: `flat2048_long` goes back to the plain string form `flat_2048x128x704/20261030_scalar2_long` (long-run data moved to the lab PC `D:/lbm_results`; the `Z:` drive is on the laptop). `run_sets` loads and its test passes; not checked on the lab PC | `d6dd4d7` |
| 2026-11-02 | [2026-11-02_xz-heatmaps-single-run.md](2026-11-02_xz-heatmaps-single-run.md) | Branch `analysis/scalar2-outputs`: `plot_xz_yav_heatmaps` writes `combined_step*.png`, `combined.gif` and `combined.mp4` only for sets with more than one run; per-case output and colour scale unchanged. Tested on a one-run set (512 convective wind output); two-run set not rechecked | `3ce8676` |
| 2026-11-11 | [2026-11-11_tile-explorer.md](2026-11-11_tile-explorer.md) | Branch `analysis/scalar2-outputs`: `box_summary` (numbers for one cut-out box from the full 2 m map: lambda_p, heights, periodic seams, AIJ checks, source count, wall-time estimate) and `explore_tiles.py` window to pick and save candidate boxes; `view_map_3d.py --box`. Synthetic map and synthetic events only, not run on the real map or a real display | `5dd6a7a` `4553092` |
| 2026-11-12 | [2026-11-12_urban-parameter-comparison.md](2026-11-12_urban-parameter-comparison.md) | Branch `analysis/scalar2-outputs`: **bug fix** `frontal_area_index` divided by dx too little (lambda_f was dx times too large; Jakarta 0.306 / 0.294 should be 0.153 / 0.147); cube arrays, street width, Macdonald 1998 and Kanda 2013 (coefficients [U]); `compare_urban_parameters.py` and `find_cutouts.py` for the 512 x 128 x 160 case. Synthetic maps only, not run on the real map | `1b7addf` `e68fef9` `345ecf1` |
| 2026-11-12 | [2026-11-12_road-sources.md](2026-11-12_road-sources.md) | Branch `analysis/scalar2-outputs`: OSM roads (as of 2024-01-01) for the Jakarta map: `road_network` library, `fetch_osm_roads.py`, `rasterize_roads.py`, `place_road_sources.py` (sources every 16 m along centrelines, all classes and main roads, elevated roads left out). Synthetic tests only, not run on the real map | `7169840` `cd30156` |
| 2026-11-16 | [2026-11-16_map-viewer-roads.md](2026-11-16_map-viewer-roads.md) | Branch `analysis/scalar2-outputs`: `view_map_3d.py` shows the Jakarta roads by class, names saved images after the map and box and writes the cut-out coordinates (image text and `<png>.yaml`); optional `map.yaml` next to the `.dat` files (first piece of the map library). Synthetic map only, not run on the real map or interactively | `c3482a6` `1d42e78` |
| 2026-11-17 | [2026-11-17_plume-height-references.md](2026-11-17_plume-height-references.md) | Branch `analysis/scalar2-outputs`: dispersion figures compare like with like: model height of the concentration maximum against Stull eq. 19.32 (left), model mean height and sigma_z against digitised Willis & Deardorff 1976 Fig. 2 (right); `peak_height_of_density`, W&D reader and data file. Unit tests and synthetic layout only, not run on real data | `6cb5226` |
| 2026-11-19 | [2026-11-19_lbm-to-vtk-converters.md](2026-11-19_lbm-to-vtk-converters.md) | Branch `feature/lbm-to-vtk`: `tools/lbm_to_vtk` package (`python -m tools.lbm_to_vtk particles / slices / map`) converts particle `.bin`, legacy CSV planes and map sets to `.vtp` / `.vti` / `.pvd` for Prometech's vis_e2e on mdx; one writer module, readers are the existing `data_loaders`. Synthetic tests only (8), not run on real data or opened in vis_e2e | `3404736` `8226c87` |
| 2026-12-01 | [2026-12-01_size-bin-comparison.md](2026-12-01_size-bin-comparison.md) | Branch `analysis/size-bins`: reducer (`scripts/reduce_size_bins.py`, numpy-only, TSUBAME) and plots (`scripts/plot_size_bins.py`) that compare the size bins (tracer, PM2.5, PM10, 30 um) of the gravity test `flat_128x128x128_gravity`; block standard errors, `-v_s t` reference. Synthetic binaries only, not run on real data | `f8d5d20` |
| 2026-12-02 | [2026-12-02_size-bin-sensitivity.md](2026-12-02_size-bin-sensitivity.md) | Branch `analysis/size-bins`: sensitivity figure `size_bins_sensitivity.png` (measured fall speed vs the 1:1 Stokes input, near-ground ratio vs v_s), `fall_speed()` fit of the mean-height gap over the first 15 s, super-particle `weight_ug` read from `particle_bins.txt`, new summary CSV columns (rho, measured speed, particles/m3, ug/m3). Synthetic binaries only, not run on real data | `e165128` |
| 2026-12-03 | [2026-12-03_size-bins-deposition.md](2026-12-03_size-bins-deposition.md) | Branch `analysis/size-bins`: reads LBM-city deposit files (`flg_ground` 1 absorb, 2 deposition velocity), `size_bins_deposition.png` with deposits along x and measured deposition velocity vs input and perfect-sink limit, `v_dep` column in the bins file, new summary columns. Synthetic data only, not run on real data; Zhang 2001 / Emerson 2020 reference [U] | `5874897`, `529ffd5` |
| 2026-12-04 | [2026-12-04_compare-size-bins.md](2026-12-04_compare-size-bins.md) | Branch `analysis/size-bins`: new `scripts/compare_size_bins.py` puts 2 to 4 size-bin runs (reflect, absorb, dry deposition) in one set of figures (colour = bin, line style = run): near-ground concentration along x, airborne fraction vs age (new statistic), mean height vs age, deposition velocity, summary CSV. Synthetic runs only, not run on real data; absorb run must be rerun first | `f3ee6f2` |
| 2026-12-04 | [2026-12-04_size-bins-metrics.md](2026-12-04_size-bins-metrics.md) | Branch `analysis/size-bins`: new `scripts/size_bins_metrics.py` (u* from `flow_control.csv`, weighted fit of near-ground enhancement vs v_s with Rouse expectation, deposition time and distance, detection limits) and `reduce_size_bins.py --split-height` (bins split by release height); released counts per bin now from `n_sources`. Synthetic data and committed summaries only, not run on real `.npz` files; fit slope 31.7 s/m vs theory 29.5 s/m with estimated u* | `6775414` |
| 2026-12-04 | [2026-12-04_split-bins-tracer-ratio.md](2026-12-04_split-bins-tracer-ratio.md) | Branch `analysis/size-bins`: **bug fix** to the `--split-height` split: ratio and gap panels, sensitivity and summary divided every bin by bin 0 (`tracer@z8`), giving ratios up to ~250 for z12 bins; now each bin uses the tracer of its own release height (`tracer_index`, `ratio_to_tracer`, `fall_speed_to_tracer`). Unsplit summary unchanged except the tracer's own fall speed (nan, was 0). Synthetic data only, not rerun on real data | `8731875` |
| 2026-12-07 | [2026-12-07_compare-size-bins-by-bin.md](2026-12-07_compare-size-bins-by-bin.md) | Branch `analysis/size-bins`: `compare_size_bins.py --by-bin` writes one folder per particle type (5 figures, colour = run) and `overview_<metric>.png` with one column per type; ratios masked where the reference has too few samples (`--min-ref-count`); deposition figure with input `v_dep`, log-law limit and Venkatram & Pleim 1999 [U]; `--zmax`. Synthetic reflect/absorb/vd data only, not run on real data | `ad33531` |

## Glossary

| Term | Meaning |
|---|---|
| LBM | Lattice Boltzmann Method, the solver in the LBM-city repo that produces the wind and particle data |
| Lattice units | The solver's internal units. A velocity of 0.02 is one CFL step. Multiply by `c_ref` to get m/s |
| `c_ref` | Velocity scale = `velocity / cfl` from the run argument `-velocity_lbm 2.0 0.02`, so 2.0 / 0.02 = 100 |
| SGS | Sub-grid scale. The turbulent velocity the particle model adds on top of the resolved (grid-scale) velocity |
| Resolved | Velocity interpolated from the LBM grid, without the SGS part |
| `flg_particle` | Solver switch in `Define_user.h`. 1 = Lagrangian stochastic model with SGS (writes `uvw_sgs*.bin`), 2 = resolved only |
| `.bin` files | Raw particle output of the solver: `index`, `position`, `uvw`, `uvw_sgs`, `velocity`, one file per rank group and output step |
| Particle ID | `source x 10000 + release number` |
| Virtual tower | A vertical wind profile read out of the y-averaged XZ plane at one x position |
| Footprint | Map of where particles that reach a sensor came from (source area) |
| Kljun / Schmid | Two analytical footprint models that the LBM footprints are compared with |
| Registry | Planned YAML file per simulation case (paths, dx, sensors, u*, z0). Designed, not implemented |
| Map set | The three map files of one case: `topography.dat`, `building.dat`, `vegetation.dat`. In a map set, building and vegetation heights are absolute (ground + object) |
| Stride | Coarsening factor of the map viewer: one drawn column covers stride x stride cells |
| Window | One 200 s averaging period of the solver statistics; steps like 25001-175001 are the window ends |
| Ub | Inflow (initial) velocity, 5 m/s in the flat runs; used to normalise the profile figures |
| Resolved TKE | 0.5 (var_u + var_v + var_w) from the grid-scale variances, no SGS part |
| Reducer | `scripts/reduce_particle_bins.py`: runs on TSUBAME, turns the raw particle `.bin` files into small `reduced.npz` and snapshot files for the PC |
| Particle age | Time since release, from the release number in the particle ID. Age in outputs x `dt_output` (0.8 s) |
| z_i, w* | Mixed-layer depth (height of minimum total heat flux) and convective velocity scale (g / theta0 x surface flux x z_i)^(1/3) |
| Rank boundary | x = 256, 512, 768 m, where the 4 GPU ranks meet and particles move between ranks over MPI |
| Editable install | `pip install -e .`: Python imports the repo folders directly, so edits take effect without reinstalling |
| Run set | Named group of runs in `run_sets.yaml` (any number, order = colour order) that a comparison script reads with `--set NAME`; outputs go to `<figures>/<set>/<topic>/` |
| Manifest | `runs.yaml` in an output folder: set, runs, data folders read, script, date and repo commit |
| Within-run change | `abs(Q_k - Q_{k-1})` of one run between consecutive windows: one window's sampling noise plus the slow trend, so an upper bound of the noise |
| Between-run spread | Max - min over the runs of a set, per window and height; `abs(a - b)` for two runs |
| lambda_p, lambda_f, H_av | Plan area fraction (built share of ground), frontal area index (wall area facing the wind per ground area), area-weighted mean building height |
| Building group | 4-connected set of building cells; the raster has no building IDs, so touching buildings merge and single cells count |
| Georef | `georef.yaml`: where a map sits on Earth (orientation, offset, scale, CRS) |
| AGBH | GHSL average gross building height: building volume / pixel area (m). Same quantity as the map's H_av |
| ANBH | GHSL average net building height: AGBH / built-up fraction, the mean height of the buildings themselves (m) |
| DEMNAS | Indonesian national digital elevation model (Badan Informasi Geospasial); used as independent terrain reference |
| GHSL | Global Human Settlement Layer (European Commission JRC): GHS-BUILT-S (built-up surface) and GHS-BUILT-H (building height), R2023A, on a 100 m World Mollweide grid |
| Explicit folders | A run in `run_sets.yaml` given as a mapping `{output, particle_postprocess, particle_reduced}` instead of `<case>/<date>_<tag>` |
| Plume histogram | `plume` entry of `reduced.npz`: (x - x_source, z) histogram weighted by 1 / S(age); gives C_y / Q of one continuous point source |
| C_y / Q | Crosswind-integrated concentration per unit release rate [s/m^2]; scaled form C_y U z_i / Q |
| X | Dimensionless time t w*/z_i (age) or distance x w*/(U z_i) in mixed-layer scaling |
| Prairie Grass | 1956 field experiment: SO2 released near the ground, sampled on arcs; used for the ground-level comparison |
| Survivor weight | n_sources / alive(age): weight that makes the plume concentration count only the particles still in the domain, as if none had left |
| First exit | First age at which particles from the most downstream upstream source can leave through the outflow; statistics right of it are biased |
| Monin-Obukhov fit | Fit of u*, theta*, L to wind and temperature profiles near the ground (Businger-Dyer forms) [U] |
| Repo 1 | The older LBM repo (`mw483/lbm-cuda-project`) whose runs (flat_3072, cube_3072, 16m approach, short roughness) the scripts in `scripts/repo1_runs/` read |
| `REPO_ROOT` | Repository root folder, from `data_loaders.local_paths`; scripts build output paths from it so they do not depend on the working directory |
| Cut-out | A small box of the Jakarta map (cells `[i0, i1, j0, j1]`, end exclusive) chosen for a simulation |
| Candidate | A saved cut-out box in `candidates.yaml` (`name`, `box`, `nz`, `note`) |
| AIJ checks | Domain rules from the AIJ CFD guideline (Tominaga et al. 2008): top at least 5 H, blockage below 3 %, at least 10 H downstream (COST: 15 H_max), at least 10 cells per building side |
| Cube array | Periodic array of square blocks (`cube_array`), aligned (grid) or staggered (every other row shifted half a pitch); pitch = block size + gap |
| W, H/W | Mean open gap between buildings along the wind (street width) and mean building height over W |
| d, z0 | Displacement height and roughness length of the urban canopy, from Macdonald et al. (1998) and Kanda et al. (2013) |
| Seam | Where one edge of a periodic box meets the opposite edge; building cells or a ground step there disturb the flow |
| Road class | 1 motorway/trunk, 2 primary/secondary, 3 tertiary/unclassified, 4 residential/living_street/service (from the OSM `highway` tag); +10 = elevated (11-14) |
| Elevated road | Bridge, flyover or OSM `layer` > 0; left out of ground sources unless `--include-elevated` |
| Overpass | The OSM query API; its `date` filter gives OSM as it was on a past date |
| Centreline source | Particle source placed every 16 m along a road's centreline, z = ground + 1 m |
| Height of maximum | Height / z_i where the concentration of a row is largest (after a 3-bin running mean); what Stull eq. 19.32 gives. Not the mean height |
| Mean particle height | Concentration-weighted mean z / z_i; what W&D 1976 Fig. 2 shows |
| l/z_i | Horizontal distance between the tank sidewalls over z_i in W&D 1976 (cases 1.9 and 4.0) |
| Super-particle weight | `weight_ug` in `particle_bins.txt`: ug of real particles one simulated particle of that bin stands for; multiplied by particles/m3 gives ug/m3 |
| Measured fall speed | Minus the slope of (mean height of a bin minus mean height of the tracer) against age over the first `--t-fit` seconds; compared with the Stokes input v_s |
| `flg_ground` | LBM-city ground condition for particles: 1 = absorb (perfect sink), 2 = deposition velocity `v_dep`; both write `deposit<rank>-<n>.bin` |
| Deposit file | `deposit<rank>-<n>.bin`: uint32 byte count, then records int32 ID, float32 x, float32 y, int32 LBM step, one per particle that reached the ground |
| Measured deposition velocity | Deposits per second x h / particles below h (h = `z_ground` = dx); compared with the input `v_dep` and the perfect-sink limit |
| Perfect-sink limit | `v_s + kappa u*/ln(z_ref/z0)`, kappa 0.4, z_ref = dx/2: the largest deposition velocity when the surface takes up every particle (no surface resistance) |
| Airborne fraction | Particles of a bin still in the box at an age / released particles that can have that age (sources per bin x (output, release) pairs). Ratio to the reflecting run isolates ground removal |
| Rouse profile | Equilibrium of settling and turbulent mixing over a reflecting ground: c ~ z^(-v_s/(kappa u*)); Rouse number = v_s/(kappa u*) |
| Near-ground enhancement | Near-ground count (z < h) of a settling bin divided by the tracer's; fitted as ln(ratio) = v_s / v* |
| Detection limit | 2 x the median standard error over the bins: the smallest fall speed or near-ground ratio the run can tell from zero |
| `--split-height` | Reducer option: splits each bin by release height of its sources (from the source number in the particle ID), e.g. `PM2.5@z8` |
| Own-height tracer | The tracer bin with the same release height (`z_source`) as a split bin; `tracer_index` picks it, and ratios and fall speeds of split bins are taken against it |
| `.pvd` | ParaView collection file: a list of VTK files with a time each, so a viewer shows them as a time series. Paths inside are relative |
| vis_e2e | Prometech's browser-based viewer on the mdx cloud; opens only VTK formats (`.vtu .vti .vtp .vtm .pvd .vtkhdf`) |
| mdx | The cloud platform where vis_e2e runs |
| VTK files | `.vtp` = points or surfaces (particles, map), `.vti` = regular image (a slice plane) |

## Inspecting the changes

```sh
cd lbm-data-postprocessing
git checkout cleanup/structure

git log --oneline main..cleanup/structure        # the 8 commits
git diff --stat main cleanup/structure           # files changed, whole branch
git diff main cleanup/structure -- data_loaders  # one folder only
git show <hash>                                  # one commit, message and diff
git show --stat <hash>                           # one commit, files only
git log -p main..cleanup/structure -- data_loaders/particle_io.py   # history of one file
git diff main cleanup/structure --find-renames --stat   # renames show up as moves
```
