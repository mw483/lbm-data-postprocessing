"""
AIJ Case H: mean concentration of the particles against the tracer gas of the wind tunnel, every run of a set.

What it measures: the time-mean concentration around and behind the building, as c/C0, at every AIJ
  measurement point (the vertical centre plane y/H = 0 and the horizontal planes z/H = 0.0625, 0.25, 0.5),
  and how close the model is to the wind tunnel there.
Why: validation of the particle dispersion (LSM, with and without the w_m fix, LBM-city mikael/lsm-wm-fix)
  against a published experiment. Passive particles without settling stand for the gas (molecular diffusion
  is negligible at these scales). Scored with FAC2, FB, NMSE and the hit rate (physics_core/validation_metrics.py),
  the standard set for dispersion models; per plane and over all points.
Reference: AIJ Case H spreadsheet (validation_data/aij_case_h/, Tominaga et al. 2008 [U]). Acceptance: Han 2020
  (flow) q > 0.66, FAC2 > 0.5, |FB| < 0.3, NMSE < 4; for urban concentrations Hanna & Chang (2012) [U]
  FAC2 >= 0.3, |FB| <= 0.67, NMSE <= 6. The wind tunnel shows c/C0 66 at the ground at x/H 0.25 falling to
  3.2 at x/H 1.5 (kaka's old run had the far peak too high).
Units and sample: K = c u_H H^2 / Q, c = particles per m^3 per snapshot from the C++ slab counts (2 m cells x
  H_AVE thick), Q = particles released per second, u_H = model plane-mean U at H over the same period as
  compare_aij_inflow.py, H = 64 m. Model values are linear interpolations between the cell centres of the slab
  (xy slab at the plane height for the horizontal planes, xz slab at y = 352 m for the vertical plane, heights
  interpolated between xz cells). The particle window is the C++ basic pass (e.g. outputs 1500-3000 = 1200-2400 s,
  from the first release; the first tens of seconds the plume is still growing, a small low bias far downwind).
  Points next to a wall take part of their value from cells inside the building (no particles there): low bias.

Run:  python scripts/compare_aij_concentration.py --set aij_caseh_wm
      python scripts/compare_aij_concentration.py --set aij_caseh_sgs     (8 LSM groups of one run, 2026-12-17)
Writes <figures>/<set>/aij_concentration/: aij_conc_points.csv, aij_conc_scores.csv, aij_conc_centreline.png,
aij_conc_scatter.png, aij_conc_vertical.png, aij_conc_ratio_map.png, aij_conc_leaderboard.csv,
aij_conc_lofting.csv, runs.yaml.

LSM groups (LBM-city mikael/lsm-sgs-groups, case aij_caseh_640x352x192_sgs): each group of one run is its own
  "run" in run_sets.yaml, with the same output folder, particle_postprocess = its "<s>-<e>_basic_<group>" folder
  and n_sources = sources per group (500); Q then counts that group's particles only.

aij_conc_leaderboard.csv: one row per run, the scores over all points and on the centre plane y0 and the
  ground plane z0.0625, sorted by NMSE over all points (lowest first).
  What: which run (SGS setting) is closest to the tunnel overall. Why: comparison between runs of the
  professor's SGS options (review 2026-12-16) on a published experiment; NMSE weights the large near-source
  values, FAC2 counts points within a factor 2, FB the mean bias (negative = model too high). Reference: the
  Han 2020 / Hanna & Chang (2012) [U] limits above. Units: c/C0, the AIJ points, the C++ window.
aij_conc_lofting.csv: model/tunnel c/C0 on the centre plane y/H = 0 at x/H 0.25, 0.5, 1.0, 1.5, averaged over
  the ground band z/H <= 0.125 and the roof band 0.5 <= z/H <= 1.125 (only points where the tunnel c/C0 >= 0.05).
  What: whether the plume sits too high behind the building (ground ratio < 1, roof ratio > 1 = lofting).
  Why: the known problem of the 2026-11-26 run (ground 0.6-0.8x from x/H 1, roof band 1.4-5x); a direct
  number for it per setting, which the overall scores mix with the near-source points. Reference: tunnel = 1;
  no published threshold. Units: ratio of c/C0, arithmetic mean of point ratios in each band.

aij_conc_ratio_map.png: where the bias sits. Each AIJ point coloured by log10(model / tunnel) (both clipped
  below at FAC2_THRESHOLD, so points where both are near zero are white), one panel per run and plane; red =
  model too high, blue = too low, +-0.3 = factor two, colours saturate at a factor 10.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

from data_loaders.aij_case_h import H_MODEL, Y_CENTRE, read_planes
from data_loaders.lbm_output import period_mean_profile
from data_loaders.local_paths import load_local_paths, particle_postprocess_dir, wind_dir
import re

from data_loaders.particle_postprocess import (WINDOW_DIR, cell_centres, list_density, read_density,
                                               read_log_settings, window_dir)
from data_loaders.run_sets import parse_set_args, set_output_dir, write_manifest
from physics_core.aij_normalise import aij_concentration, normalised_profile
from physics_core.particle_density import concentration, slab_cell_volume
from physics_core.validation_metrics import HAN2020_LIMITS, HANNA_CHANG_URBAN_LIMITS, passes, scores
from plotting_core.aij_plots import plot_point_maps

# =============================================================================
# Settings
# =============================================================================
T_START, T_END = 1200.0, 2400.0     # [s] period of the wind profile for u_H (same as compare_aij_inflow.py)
WINDOW = (1500, 3000)               # C++ basic window (outputs) when particle_postprocess is the postprocess folder
H = H_MODEL
N_SOURCES = 1000                    # particles per release (LBM-city case: sources.repeat 1000 at one point)
RELEASE_EVERY = 1                   # releases every this many outputs (generate_step / pout = 100 / 100)
POUT = 100                          # solver steps per output (-pout; not in the C++ log, which gives dT per step)
FAC2_THRESHOLD = 0.1                # c/C0: points where model and tunnel are both below count as agreeing [U]
HIT_D, HIT_W = 0.25, 0.1            # hit rate: relative 25 % or absolute 0.1 in c/C0 (W chosen here, no reference [U])
# horizontal AIJ planes -> xy slab height [m]; the vertical plane -> xz slab y [m]
XY_PLANES = {"z0.0625": 4.0, "z0.25": 16.0, "z0.5": 32.0}
XZ_PLANE = ("y0", Y_CENTRE)
CENTRELINE_PLANE = "z0.0625"        # ground-level plane for the centreline plot
PROFILE_X_H = [0.25, 0.5, 1.0, 1.5] # x/H of the vertical profiles (plane y0)
# "<s>-<e>_basic" or a group's "<s>-<e>_basic_<group>" (run_basic.sh with lsm.groups, LBM-city 2026-12-17)
WINDOW_OR_GROUP_DIR = re.compile(r"^\d+-\d+_basic(_[A-Za-z0-9_.-]+)?$")
LOFT_BANDS = {"ground": (0.0, 0.125), "roof": (0.5, 1.125)}   # z/H bands of aij_conc_lofting.csv
LOFT_MIN_OBS = 0.05                 # c/C0: tunnel points below this are left out of the ratios (noise)
LEADER_PLANES = ["all", "y0", "z0.0625"]


def particle_window(paths, run):
    """The C++ basic window folder: the run's particle_postprocess folder itself when it is a "<s>-<e>_basic"
    folder, otherwise its WINDOW subfolder."""
    folder = Path(particle_postprocess_dir(paths, run))
    return folder if WINDOW_OR_GROUP_DIR.match(folder.name) else window_dir(folder, *WINDOW)


def run_sources(run):
    """Particles per release of one run: its n_sources in run_sets.yaml (a group of a sweep run), else N_SOURCES."""
    return int(run.get("n_sources", N_SOURCES)) if isinstance(run, dict) else N_SOURCES


def leaderboard(scores_df):
    """One row per run: FAC2, FB, NMSE, q on LEADER_PLANES (columns <metric>_<plane>), sorted by NMSE_all."""
    cols = ["FAC2", "FB", "NMSE", "q"]
    d = scores_df[scores_df["plane"].isin(LEADER_PLANES)]
    wide = d.pivot(index="case", columns="plane", values=cols)
    wide.columns = [f"{m}_{p}" for m, p in wide.columns]
    order = [f"{m}_{p}" for p in LEADER_PLANES for m in cols if f"{m}_{p}" in wide.columns]
    return wide[order].sort_values("NMSE_all").reset_index()


def lofting_table(table, labels):
    """Mean model/tunnel ratio of c/C0 per run, x/H in PROFILE_X_H and z/H band (LOFT_BANDS), plane y0."""
    d = table[(table["plane"] == XZ_PLANE[0]) & (table["c_C0"] >= LOFT_MIN_OBS)]
    rows = []
    for lab in labels:
        row = {"case": lab}
        for xh in PROFILE_X_H:
            g = d[np.isclose(d["x_H"], xh)]
            for band, (z0, z1) in LOFT_BANDS.items():
                b = g[(g["z_H"] >= z0) & (g["z_H"] <= z1)]
                row[f"{band}_x{xh:g}"] = float((b[lab] / b["c_C0"]).mean()) if len(b) else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def slab_interpolator(window, family, position, settings, k_factor):
    """Linear interpolator of K over one slab: xy -> f(y, x), xz -> f(z, x), positions in m."""
    if not any(abs(p - position) < 1e-6 for p in list_density(window, family)):
        raise FileNotFoundError(f"[ERROR] no {family} slab at {position} m in {window} "
                                f"(have {list_density(window, family)}); rerun run_basic.sh with it")
    counts = read_density(window, family, position)
    c = concentration(counts, settings["n_snapshots"], slab_cell_volume(settings["dX"], settings["H_AVE"]))
    k = c * k_factor
    dx = settings["dX"]
    axes = (cell_centres(k.shape[0], dx), cell_centres(k.shape[1], dx))
    return RegularGridInterpolator(axes, k, bounds_error=False, fill_value=None)


def model_at_points(window, settings, k_factor, points):
    """Model K at the AIJ points (read_planes table) -> Series aligned with points."""
    out = pd.Series(np.nan, index=points.index)
    for plane, z in XY_PLANES.items():
        sel = points["plane"] == plane
        f = slab_interpolator(window, "xy", z, settings, k_factor)
        out[sel] = f(np.column_stack([points.loc[sel, "y"], points.loc[sel, "x"]]))
    plane, y = XZ_PLANE
    sel = points["plane"] == plane
    f = slab_interpolator(window, "xz", y, settings, k_factor)
    out[sel] = f(np.column_stack([points.loc[sel, "z"], points.loc[sel, "x"]]))
    return out


def main():
    set_name, runs = parse_set_args(__doc__)
    paths = load_local_paths()
    out_dir = set_output_dir(paths, set_name, "aij_concentration")
    aij = read_planes()
    aij = aij[aij["c_C0"].notna()].reset_index(drop=True)

    table = aij[["plane", "x_H", "y_H", "z_H", "x", "y", "z", "c_C0", "sigma_c_C0"]].copy()
    score_rows, inputs = [], {}
    for label, run in runs.items():
        prof, _ = period_mean_profile(wind_dir(paths, run), T_START, T_END)
        _, u_h = normalised_profile(prof, H)
        window = particle_window(paths, run)
        inputs[label] = window
        s = read_log_settings(window)
        dt_output = float(s["dT"]) * POUT
        q = run_sources(run) / (dt_output * RELEASE_EVERY)
        k_factor = aij_concentration(1.0, u_h, H, q)
        print(f"{label}: window {window.name}, {s['n_snapshots']} snapshots, Q = {q:.0f} /s, u_H = {u_h:.3f} m/s, "
              f"slab {s['H_AVE']} m")
        table[label] = model_at_points(window, s, k_factor, aij).to_numpy()
        for plane in ["all"] + sorted(aij["plane"].unique()):
            sel = slice(None) if plane == "all" else (aij["plane"] == plane)
            obs = np.clip(table.loc[sel, "c_C0"], 0.0, None)       # tunnel background noise can be slightly < 0
            sc = scores(obs, table.loc[sel, label], d=HIT_D, w=HIT_W, fac2_threshold=FAC2_THRESHOLD)
            ok = {f"han_{k}": v for k, v in passes(sc, HAN2020_LIMITS).items()}
            ok.update({f"urban_{k}": v for k, v in passes(sc, HANNA_CHANG_URBAN_LIMITS).items()})
            score_rows.append({"case": label, "plane": plane, **sc, **ok})

    labels = list(runs)
    table.to_csv(out_dir / "aij_conc_points.csv", index=False)
    scores_df = pd.DataFrame(score_rows)
    scores_df.to_csv(out_dir / "aij_conc_scores.csv", index=False)
    plot_centreline(table, labels, out_dir / "aij_conc_centreline.png")
    plot_scatter(table, labels, out_dir / "aij_conc_scatter.png")
    plot_vertical(table, labels, out_dir / "aij_conc_vertical.png")
    plot_point_maps(table, labels, [XZ_PLANE[0]] + list(XY_PLANES), log_ratio, out_dir / "aij_conc_ratio_map.png",
                    limit=1.0, cbar_label=r"$\log_{10}$(model / tunnel) of $c/C_0$",
                    title="AIJ Case H concentration: where the model is too high (red) or too low (blue); "
                          "+-0.3 = factor 2")
    board, loft = leaderboard(scores_df), lofting_table(table, labels)
    board.to_csv(out_dir / "aij_conc_leaderboard.csv", index=False)
    loft.to_csv(out_dir / "aij_conc_lofting.csv", index=False)
    with pd.option_context("display.width", 200, "display.float_format", "{:.3f}".format):
        print(scores_df[["case", "plane", "n", "q", "FAC2", "FB", "NMSE"]].to_string(index=False))
        print("\nLeaderboard (sorted by NMSE over all points):")
        print(board.to_string(index=False))
        print("\nModel/tunnel c/C0 on y/H = 0, ground band z/H <= 0.125 and roof band 0.5-1.125 (1 = tunnel):")
        print(loft.to_string(index=False))
    write_manifest(out_dir, set_name, runs, inputs=inputs)


def log_ratio(table, label):
    """log10(model / tunnel) of c/C0, both clipped below at FAC2_THRESHOLD (near-zero pairs give ~0)."""
    obs = np.clip(table["c_C0"].to_numpy(float), FAC2_THRESHOLD, None)
    mod = np.clip(table[label].to_numpy(float), FAC2_THRESHOLD, None)
    return np.log10(mod / obs)


def plot_centreline(table, labels, save):
    """Ground-level (z/H 0.0625) c/C0 along the centre line y/H = 0 behind the building, log scale."""
    d = table[(table["plane"] == CENTRELINE_PLANE) & (table["y_H"] == 0)].sort_values("x_H")
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(d["x_H"], d["c_C0"], "ko", label="AIJ wind tunnel")
    for lab in labels:
        ax.plot(d["x_H"], d[lab], "-", label=lab)
    ax.axvspan(-0.5, 0.0, color="0.85", label="building")
    ax.set_yscale("log")
    ax.set_xlabel("x/H")
    ax.set_ylabel(r"$c/C_0$")
    ax.set_title(f"Centre line y/H = 0, z/H = 0.0625")
    ax.grid(True, which="both", linestyle=":", alpha=0.5)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(save, dpi=200)
    plt.close(fig)
    print(f"[SUCCESS] Figure saved to: {save}")


def plot_scatter(table, labels, save):
    """Model vs tunnel c/C0 at every point, log-log, with the 1:1 and factor-of-two lines; one panel per run."""
    fig, axes = plt.subplots(1, len(labels), figsize=(4.5 * len(labels), 4.3), squeeze=False)
    lo, hi = FAC2_THRESHOLD / 10, 200.0
    for ax, lab in zip(axes[0], labels):
        for plane, g in table.groupby("plane"):
            ax.plot(np.clip(g["c_C0"], lo, None), np.clip(g[lab], lo, None), ".", label=plane, alpha=0.7)
        x = np.array([lo, hi])
        ax.plot(x, x, "k-", lw=1)
        ax.plot(x, 2 * x, "k--", lw=0.8)
        ax.plot(x, 0.5 * x, "k--", lw=0.8)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ax.set_xlabel(r"AIJ $c/C_0$"); ax.set_ylabel(r"model $c/C_0$")
        ax.set_title(lab)
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(save, dpi=200)
    plt.close(fig)
    print(f"[SUCCESS] Figure saved to: {save}")


def plot_vertical(table, labels, save):
    """Vertical c/C0 profiles in the centre plane y/H = 0 at PROFILE_X_H, model lines and tunnel points."""
    d = table[table["plane"] == XZ_PLANE[0]]
    fig, axes = plt.subplots(1, len(PROFILE_X_H), figsize=(3.2 * len(PROFILE_X_H), 4.3), sharey=True, squeeze=False)
    for ax, xh in zip(axes[0], PROFILE_X_H):
        g = d[np.isclose(d["x_H"], xh)].sort_values("z_H")
        ax.plot(g["c_C0"], g["z_H"], "ko", label="AIJ wind tunnel")
        for lab in labels:
            ax.plot(g[lab], g["z_H"], "-", label=lab)
        ax.set_xscale("log")
        ax.set_title(f"x/H = {xh:g}")
        ax.set_xlabel(r"$c/C_0$")
        ax.grid(True, which="both", linestyle=":", alpha=0.5)
    axes[0][0].set_ylabel("z/H")
    axes[0][0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(save, dpi=200)
    plt.close(fig)
    print(f"[SUCCESS] Figure saved to: {save}")


if __name__ == "__main__":
    main()
