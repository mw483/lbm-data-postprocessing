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
| 2026-11-27 | [2026-11-27_aij-case-h-comparison.md](2026-11-27_aij-case-h-comparison.md) | Branch `analysis/aij-caseh`: AIJ Case H wind-tunnel data (CSV copies), loader with model coordinates, AIJ normalisation, scores q/FAC2/FB/NMSE; `compare_aij_inflow` and `compare_aij_concentration` for run set `aij_caseh_wm` (LSM with the w_m fix vs the old `wm = str->u_m`); slab reader accepts decimal positions (60.8m). Synthetic data only, not run on real data | `6db0bf2` `d400eb1` `b0f9321` |
| 2026-11-27 | [2026-11-27_aij-wake-flow-ratio-maps.md](2026-11-27_aij-wake-flow-ratio-maps.md) | Branch `analysis/aij-caseh`: reader for LBM-city binary slices (`lbm_slice.py`), wake-flow comparison with the AIJ planes (u, v, w, rms, k, Han 2020 scores, difference maps), log10 model/tunnel concentration ratio maps, synthetic-file tests. Not run on real data | `8a8df42` `3a68f06` `9bb0fda` `6e5f4d6` |
| 2026-12-17 | [2026-12-17_aij-sgs-groups.md](2026-12-17_aij-sgs-groups.md) | Branch `analysis/aij-sgs-groups`: `compare_aij_concentration` scores each of the 8 LSM SGS groups of one AIJ Case H run as a run (group window names, per-run `n_sources` for Q), new `aij_conc_leaderboard.csv` and `aij_conc_lofting.csv`, run set `aij_caseh_sgs`. Synthetic tests and the 2026-11-26 points only, not run on real sweep data. Follow-up: run set on the lab PC paths with `particle_reduced`; files there not checked | `0a26b9f` `1502e8d` |
| 2026-12-24 | [2026-12-24_sgs-group-analyses.md](2026-12-24_sgs-group-analyses.md) | Branch `analysis/aij-sgs-groups`: `compare_group_heights.py` (near-ground share and height of each SGS group's particles) and `reduce_sgs_velocity.py` + `plot_sgs_velocity.py` (is the SGS velocity Gaussian, share beyond k sigma); `source_first`/`source_last` in `aij_caseh_sgs`. Synthetic data only, not run on real data or TSUBAME | `ef5ed2f` |
| 2026-12-24 | [2026-12-24_sgs-simple-plots.md](2026-12-24_sgs-simple-plots.md) | Branch `analysis/aij-sgs-groups`: two simple figures in `plot_sgs_velocity.py`: SGS velocity rms against height (m/s, far wake x/H 1.5-5) and share of very fast particles per group; old figures kept, no reducer rerun needed. Synthetic data only, not checked on real data | `04cee6c` |
| 2026-12-24 | [2026-12-24_sgs-stations-and-far-conc.md](2026-12-24_sgs-stations-and-far-conc.md) | Branch `analysis/aij-sgs-groups`: SGS velocity rms profiles at x/H stations (`sgs_rms_stations`, Okaze et al. 2021 layout) and AIJ concentration profiles at x/H 1.5, 2, 3 (`aij_conc_far`, model only beyond 1.5). Synthetic data only, not checked on real data | `982520d` |
| 2026-12-25 | [2026-12-25_aij-sgs-half-windows.md](2026-12-25_aij-sgs-half-windows.md) | Branch `analysis/aij-sgs-groups`: run sets `aij_caseh_sgs_h1` / `_h2` (the 8 SGS groups on outputs 1500-2250 and 2251-3000) as a noise check of the group differences; h1 includes the plume start-up. Set loading checked only, lab PC files not checked | `36caa74` |
| 2026-12-25 | [2026-12-25_sgs-freeze-count.md](2026-12-25_sgs-freeze-count.md) | Branch `analysis/aij-sgs-groups`: `reduce_sgs_freeze.py` + `plot_sgs_freeze.py`, share of particles whose SGS velocity is unchanged over 0.8 s, per group (check of the frozen-velocity hypothesis for G0/G4). Synthetic data only, not run on real data or TSUBAME | `a215924` |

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
| `.pvd` | ParaView collection file: a list of VTK files with a time each, so a viewer shows them as a time series. Paths inside are relative |
| vis_e2e | Prometech's browser-based viewer on the mdx cloud; opens only VTK formats (`.vtu .vti .vtp .vtm .pvd .vtkhdf`) |
| mdx | The cloud platform where vis_e2e runs |
| VTK files | `.vtp` = points or surfaces (particles, map), `.vti` = regular image (a slice plane) |
| AIJ Case H | AIJ wind-tunnel benchmark: one building 1:1:2 (H = 64 m in our case), isothermal, tracer gas from a ground source 0.25 H behind it |
| u_H, c/C0 | AIJ normalisation: u_H = approach wind at building height; c/C0 = c u_H H^2 / Q |
| Slice files | Averaged planes written by the solver (`Output/<kind>_<var><step>_<rank>.bin`, kinds xy, xz, yz), one file per variable and rank; read by `data_loaders/lbm_slice.py` |
| Air-weighted interpolation | Interpolation between cell centres that leaves out building cells (the solver writes 0 there), so points next to a wall take air values |
| log10 ratio map | Map of log10(model / tunnel) of c/C0 at the AIJ points; red = model too high, blue = too low, +-0.3 = factor 2 |
| Plane mean | Average over the whole xy plane at one height (what the solver's `prof` files hold) |
| q, FAC2, FB, NMSE | Validation scores: hit rate, share within a factor of two, fractional bias (> 0 model low), normalised mean square error |
| SGS group | One of 8 LSM SGS settings (G0-G7) of the 2026-12-17 AIJ run: 500 particles per release, own C++ window `<s>-<e>_basic_<group>`; scored as a run |
| Lofting | Plume sitting too high behind the building: model/tunnel c/C0 below 1 near the ground and above 1 in the roof band |
| w_m fix | LBM-city branch `mikael/lsm-wm-fix`: the particle LSM reads the vertical mean wind from `str->w_m` (running mean of w) instead of `str->u_m` (the mean of u, a bug that put about 0.5 U^2 into the resolved TKE k_GS and weakened the SGS model); the old line is `wm = str->u_m` in `src/Cal_Particle.cu` |
| Velocity limiter | Artificial bound on the particle SGS velocity (in sigma). The present one rejects an update beyond 2 sqrt(e) = 2.449 sigma and keeps the old velocity; "clip" sets the velocity to the bound |
| sigma (SGS) | Standard deviation of one SGS velocity component, sqrt(2e/3), with e the SGS turbulent kinetic energy |
| xi | SGS velocity standardised by the mean and rms of its group and cell: (u_s - cell mean) / cell rms |
| Tail share | Share of samples with abs(xi) > k |
| Skewness, kurtosis | Asymmetry and tail weight of a distribution; a Gaussian has 0 and 3 |
| Snapshot | Reducer file `snap_<n>.npz`: position and ID of a fixed fraction of particles at one output |
| Far wake | The region behind the building at x/H 1.5-5 from the leeward wall |
| Cell rms | Standard deviation of the stored SGS velocity of one group in one 8 x 16 x 4 m cell; stands in for the particle's sigma |
| Station | One x/H position behind the building where a vertical profile is taken |
| Frozen velocity | A particle SGS velocity component that is bit-for-bit the same at two outputs 0.8 s (100 steps) apart |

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
