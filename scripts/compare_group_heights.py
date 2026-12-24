"""
LSM group sweep: particle heights behind the building, per SGS setting, from the reducer snapshots.

Purpose: comparison between the SGS settings of one run (LBM-city case aij_caseh_640x352x192_sgs, 8 groups of
  500 sources at the AIJ point, same flow for all). The professor's review (2026-12-16, 2026-12-24) says the
  present limiter (reject the update and keep the old SGS velocity) makes particles collect near the wall, and
  that the cap should be as small an intervention as possible. This script asks two questions of the particles
  themselves, without the concentration grid of the C++ pass:
  1. near the wall: does a group keep more of its particles in the lowest metres (accumulation)?
  2. downstream: does a group carry its particles higher (lofting, the known AIJ problem)?
  Comparisons: G0 (present: reject at 2.449 sigma) vs G7 (clip at the same 2.449 sigma, but also de/dt along
  the path and edge e), so G0-G7 mixes the three changes; G2 (de/dt only) and G4 (edge only) show two of them
  alone, and G3 (clip at 4 sigma only) vs G0 the limiter alone (type and level together). G7 vs G6 vs G5 (all
  fixes, clip at 2.449, 3, 4 sigma): sensitivity to the cap level. G1 (no SGS): the largest change any cap
  could make.

Input: <particle_reduced>/snapshots/snap_<n>.npz of scripts/reduce_particle_bins.py (x, y, z, id of a fixed
  hash-chosen fraction of all particles, every few outputs). All groups are in the same snapshots; a particle's
  group is its source line k = ID // 10000 between source_first and source_last of the run in run_sets.yaml.
  The particle age is recomputed from the ID (release number) and the snapshot's output number with
  --release-start and --dt-output (the age stored in the snapshot depends on the reducer's --release-start).

Statistics (all per group; noise = the same statistic on the first and the second half of the snapshot times):
  group_near_ground_vs_age.csv/.png
    What: the share of a group's airborne particles of a given age that are below --z-near (default 4 m =
      z/H 0.0625, the AIJ ground plane, two cells), and their mean height, against age since release.
    Why: the source is on the ground (z = 0.1 m), so all particles start near the wall; a group that keeps more
      of them low at later ages collects them there (the professor's accumulation claim). Age, not position,
      so it is the same clock for every group.
    Reference: none published for this flow; the groups are compared with each other (G0 is the present code;
      G1 without SGS shows the resolved flow alone). Units: fraction 0-1; height / H (H = 64 m); age in s.
  group_height_vs_x.csv/.png
    What: mean height / H and the share below --z-near of the particles in each x/H bin behind the leeward
      wall (x/H = 0 at x = 544 m), all ages, all y (crosswind integrated).
    Why: lofting = the plume sits too high downstream; the AIJ tunnel and the 2026-11-26 run showed the model's
      ground concentrations 0.6-0.8x and the roof band 1.4-5x the tunnel from x/H 1 (compare_aij_concentration.py
      gives the point-by-point version; this one needs no grid and keeps the whole plume).
    Reference: no tunnel number for the mean height (the tunnel gives concentrations only); comparison between
      groups. Units: height / H, x / H; all particles in the bin, all y.
  group_z_pdf.png
    What: the height distribution (pdf of z/H, 2 m bins) in x/H windows 0-0.5, 0.5-1, 1-1.5, 1.5-3.
    Why: shows where in the column the difference between groups sits (a thin wall layer or the whole profile).
    Reference: none; comparison between groups. Units: 1/(z/H); all y, all ages.

Run:  python scripts/compare_group_heights.py --set aij_caseh_sgs
Writes <figures>/<set>/group_heights/ and runs.yaml.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from data_loaders.local_paths import load_local_paths, particle_reduced_dir
from data_loaders.run_sets import add_set_argument, get_run_set, set_output_dir, write_manifest
from physics_core.lsm_groups import group_of_id, groups_from_ranges

H = 64.0              # building height [m]
X_WALL = 544.0        # leeward wall [m] (x/H = 0)
ID_DIV = 10000
AGE_EDGES = np.array([0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512], dtype=float)   # s
X_EDGES_H = np.arange(0.0, 5.0001, 0.25)                                         # x/H
PDF_WINDOWS_H = ((0.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 3.0))                 # x/H
Z_PDF_EDGES = np.arange(0.0, 2.0 * H + 0.001, 2.0)                               # m


def parse_args(argv=None):
    p = add_set_argument(argparse.ArgumentParser(description=__doc__,
                                                 formatter_class=argparse.RawDescriptionHelpFormatter))
    p.add_argument("--z-near", type=float, default=4.0, help="near-ground height [m] (default 4 = z/H 0.0625)")
    p.add_argument("--release-start", type=int, default=1500, help="output of the first release (default 1500)")
    p.add_argument("--release-every", type=int, default=1, help="outputs between releases (default 1)")
    p.add_argument("--dt-output", type=float, default=0.8, help="seconds per output (default 0.8)")
    return p.parse_args(argv)


def run_groups(runs):
    """[(label, k_first, k_last)] from run_sets.yaml; every run needs source_first and source_last."""
    out = []
    for label, run in runs.items():
        if not isinstance(run, dict) or "source_first" not in run or "source_last" not in run:
            sys.exit(f"[ERROR] run {label}: give source_first and source_last (its line in lsm_groups.txt) "
                     f"in run_sets.yaml")
        out.append((label, run["source_first"], run["source_last"]))
    return out


def load_snapshots(folder, groups, release_start, release_every, dt_output):
    """All snapshots -> DataFrame x_H, z_H, z, age [s], time [s], group (index into groups; others dropped)."""
    files = sorted(Path(folder).glob("snap_*.npz"))
    if not files:
        sys.exit(f"[ERROR] no snap_*.npz in {folder}")
    parts, age_offsets = [], []
    for f in files:
        d = np.load(f)
        ids = d["id"].astype(np.int64)
        g = group_of_id(ids, groups, ID_DIV)
        n_rel = ids % ID_DIV - 1
        age = (int(d["output"]) - (release_start + n_rel * release_every)) * dt_output
        if ids.size:
            age_offsets.append(float(np.median(d["age"] - age)))
        keep = g >= 0
        parts.append(pd.DataFrame({"x_H": (d["x"][keep] - X_WALL) / H, "z": d["z"][keep].astype(float),
                                   "age": age[keep], "time": float(d["time"]), "group": g[keep]}))
    off = np.median(age_offsets) if age_offsets else 0.0
    if abs(off) > dt_output:
        print(f"[WARNING] the snapshots' stored age differs from the age recomputed with --release-start "
              f"{release_start} by {off:.1f} s (median); the reducer ran with another release start. "
              f"Using the recomputed age.")
    df = pd.concat(parts, ignore_index=True)
    df["z_H"] = df["z"] / H
    if (df["age"] < 0).any():
        print(f"[WARNING] {(df['age'] < 0).sum()} particles with negative age: check --release-start")
    t_mid = np.median(np.unique(df["time"]))
    df["half"] = np.where(df["time"] <= t_mid, 1, 2)
    print(f"{len(files)} snapshots, {len(df)} group particles, times {df['time'].min():.0f}-"
          f"{df['time'].max():.0f} s (halves split at {t_mid:.0f} s)")
    return df


def binned(df, col, edges, labels, z_near):
    """Per group and bin of `col`: n, mean z/H, near-ground share; for all snapshots and per half."""
    rows = []
    b = np.digitize(df[col], edges) - 1
    for gi, label in enumerate(labels):
        for i in range(len(edges) - 1):
            sel = (df["group"].to_numpy() == gi) & (b == i)
            row = {"group": label, f"{col}_lo": edges[i], f"{col}_hi": edges[i + 1]}
            for tag, s in (("", sel), ("_h1", sel & (df["half"].to_numpy() == 1)),
                           ("_h2", sel & (df["half"].to_numpy() == 2))):
                n = int(s.sum())
                row[f"n{tag}"] = n
                row[f"mean_z_H{tag}"] = float(df["z_H"].to_numpy()[s].mean()) if n else np.nan
                row[f"near_share{tag}"] = float((df["z"].to_numpy()[s] < z_near).mean()) if n else np.nan
            row["mean_z_H_noise"] = abs(row["mean_z_H_h1"] - row["mean_z_H_h2"]) / 2
            row["near_share_noise"] = abs(row["near_share_h1"] - row["near_share_h2"]) / 2
            rows.append(row)
    return pd.DataFrame(rows)


def colours(labels):
    cyc = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    return {lab: ("k" if i == 0 else cyc[(i - 1) % len(cyc)]) for i, lab in enumerate(labels)}


def plot_two(table, xcol, xlabel, labels, z_near, path, logx=False):
    """Left: near-ground share, right: mean z/H, against xcol (bin centre); band = half-split noise."""
    col = colours(labels)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for label in labels:
        t = table[(table["group"] == label) & (table["n"] > 0)]
        xc = 0.5 * (t[f"{xcol}_lo"] + t[f"{xcol}_hi"])
        if logx:
            xc = np.sqrt(np.maximum(t[f"{xcol}_lo"], 0.5) * t[f"{xcol}_hi"])
        for ax, key in zip(axes, ("near_share", "mean_z_H")):
            y, e = t[key].to_numpy(), t[f"{key}_noise"].to_numpy()
            ax.plot(xc, y, "-o", ms=3, color=col[label], label=label, lw=1.4 if label == labels[0] else 1.0)
            ax.fill_between(xc, y - e, y + e, color=col[label], alpha=0.15, lw=0)
    axes[0].set_ylabel(f"share of particles below {z_near:g} m")
    axes[1].set_ylabel("mean height z/H")
    for ax in axes:
        ax.set_xlabel(xlabel)
        ax.grid(alpha=0.3)
        if logx:
            ax.set_xscale("log")
    axes[1].legend(fontsize=8, ncol=2)
    fig.suptitle("band: half the difference between the first and second half of the snapshots (noise)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_pdf(df, labels, path):
    col = colours(labels)
    fig, axes = plt.subplots(1, len(PDF_WINDOWS_H), figsize=(3.4 * len(PDF_WINDOWS_H), 4.8), sharey=True)
    zc = 0.5 * (Z_PDF_EDGES[1:] + Z_PDF_EDGES[:-1]) / H
    for ax, (lo, hi) in zip(axes, PDF_WINDOWS_H):
        w = df[(df["x_H"] >= lo) & (df["x_H"] < hi)]
        for gi, label in enumerate(labels):
            z = w.loc[w["group"] == gi, "z"].to_numpy()
            if z.size == 0:
                continue
            h, _ = np.histogram(z, bins=Z_PDF_EDGES)
            pdf = h / (z.size * np.diff(Z_PDF_EDGES) / H)
            ax.plot(pdf, zc, color=col[label], label=label, lw=1.4 if gi == 0 else 1.0)
        ax.set_title(f"x/H {lo:g}-{hi:g}", fontsize=9)
        ax.set_xlabel("pdf of z/H")
        ax.axhline(1.0, color="0.6", lw=0.8, ls=":")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("z/H (dotted: roof)")
    axes[-1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    a = parse_args(argv)
    set_name, runs = get_run_set(a.run_set)
    paths = load_local_paths()
    ranges = run_groups(runs)
    labels = [r[0] for r in ranges]
    groups = groups_from_ranges(ranges)
    folders = {str(particle_reduced_dir(paths, run)) for run in runs.values()}
    if len(folders) != 1:
        sys.exit(f"[ERROR] the runs of set {set_name} point at {len(folders)} particle_reduced folders; this script "
                 f"expects one sweep run (all groups in one folder)")
    folder = Path(folders.pop()) / "snapshots"
    out = set_output_dir(paths, set_name, "group_heights")
    df = load_snapshots(folder, groups, a.release_start, a.release_every, a.dt_output)

    by_age = binned(df, "age", AGE_EDGES, labels, a.z_near)
    by_age.to_csv(out / "group_near_ground_vs_age.csv", index=False)
    plot_two(by_age, "age", "age since release [s]", labels, a.z_near, out / "group_near_ground_vs_age.png", logx=True)
    by_x = binned(df, "x_H", X_EDGES_H, labels, a.z_near)
    by_x.to_csv(out / "group_height_vs_x.csv", index=False)
    plot_two(by_x, "x_H", "x/H from the leeward wall", labels, a.z_near, out / "group_height_vs_x.png")
    plot_pdf(df, labels, out / "group_z_pdf.png")
    write_manifest(out, set_name, runs, inputs={"snapshots": folder})
    print(f"[SUCCESS] -> {out}")


if __name__ == "__main__":
    main()
