"""
Figures and a summary table for the size bins of a gravity run, from scripts/reduce_size_bins.py output.

Purpose: decide whether gravity changes where particles go (kaka, 2026-12-01: if PM2.5 is unchanged, the gravity
feature may not be needed for a PM2.5 study). Every comparison is a bin against the tracer bin of the same run, same
sources and same flow, so the difference is gravity plus sampling noise.

  python scripts/plot_size_bins.py --reduced <folder>/size_bins.npz --out <figure folder>

Figures (see the captions in each function):
  size_bins_height_vs_age.png   mean particle height against time since release, and the difference from the tracer
  size_bins_profiles.png        vertical concentration profiles (crosswind and along-wind averaged) and ratio to tracer
  size_bins_ground_vs_x.png     near-ground concentration along the wind and ratio to tracer
  size_bins_summary.csv         per bin: settling speed, particles in the box, near-ground count, ratios, errors
"""
import argparse
import csv
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from physics_core.size_bin_stats import age_profile, block_means, block_ratio_to_first  # noqa: E402

COLORS = ["#222222", "#1f77b4", "#ff7f0e", "#d62728", "#2ca02c", "#9467bd", "#8c564b", "#e377c2", "#ebb402"]


def load(path):
    d = np.load(path)
    out = {k: d[k] for k in d.files if not k.endswith("_json")}
    out["bins"] = json.loads(str(d["bins_json"]))
    out["meta"] = json.loads(str(d["meta_json"]))
    return out


def label(r):
    return "%s (v_s %.1e m/s)" % (r["name"], r["v_set"]) if r["v_set"] > 0 else "%s (no settling)" % r["name"]


def plot_height_vs_age(d, out, min_count):
    """What: mean height of the particles of each bin against their age (time since release), and the height of
    each bin minus the tracer's. Why: the most direct gravity signal; same release, so the gap is what gravity adds.
    Reference: in still air far from the ground the gap is exactly -v_s * age (dashed); turbulence does not change
    the mean fall, the ground reflection makes it smaller once particles reach z = 0. Sample: outputs read,
    ages with >= min_count particles."""
    c, m, _ = age_profile(d)
    dt = d["meta"]["dt_output"]
    t = np.arange(c.shape[1]) * dt
    fig, ax = plt.subplots(2, 1, figsize=(7, 7.5), sharex=True)
    for i, r in enumerate(d["bins"]):
        ok = c[i] >= min_count
        ax[0].plot(t[ok], m[i, ok], color=COLORS[i], label=label(r))
        if i > 0:
            okb = ok & (c[0] >= min_count)
            ax[1].plot(t[okb], m[i, okb] - m[0, okb], color=COLORS[i], label=r["name"])
            ax[1].plot(t[okb], -r["v_set"] * t[okb], color=COLORS[i], ls="--", lw=0.8)
    ax[0].set_ylabel("mean height z [m]")
    ax[0].legend(fontsize=8)
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_ylabel("mean z (bin) - mean z (tracer) [m]")
    ax[1].set_xlabel("time since release [s]")
    ax[1].set_title("dashed: still-air fall -v_s t", fontsize=9)
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "size_bins_height_vs_age.png"), dpi=150)
    plt.close(fig)


def plot_profiles(d, out, zmax):
    """What: particle concentration against height, averaged over the whole box and the outputs read, per bin, and
    its ratio to the tracer. Why: shows whether heavier particles gather near the ground. Reference: none for this
    short box (a Rouse profile needs a long fetch) [no reference]. Units: particles per m^3 (crosswind and along-wind
    mean, per output)."""
    meta = d["meta"]
    ze = d["z_edges"]
    zc = 0.5 * (ze[1:] + ze[:-1])
    vol = meta["lx"] * meta["ly"] * (ze[1] - ze[0])
    prof = d["xz_count"].sum(axis=1) / meta["n_outputs_read"] / vol
    k = zc <= zmax
    fig, ax = plt.subplots(1, 2, figsize=(9, 5.5), sharey=True)
    for i, r in enumerate(d["bins"]):
        ax[0].plot(prof[i, k], zc[k], color=COLORS[i], label=label(r))
        if i > 0:
            with np.errstate(invalid="ignore", divide="ignore"):
                ax[1].plot(prof[i, k] / prof[0, k], zc[k], color=COLORS[i], label=r["name"])
    ax[0].set_xlabel("concentration [particles / m^3]")
    ax[0].set_ylabel("z [m]")
    ax[0].legend(fontsize=8)
    ax[1].axvline(1, color="k", lw=0.5)
    ax[1].set_xlabel("ratio to tracer")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "size_bins_profiles.png"), dpi=150)
    plt.close(fig)
    return zc, prof


def plot_ground_vs_x(d, out, z_ground):
    """What: concentration in the lowest z_ground metres along the wind, per bin, and its ratio to the tracer.
    Why: the near-ground air is what people breathe, so this is the health-relevant quantity for PM2.5.
    Reference: none [no reference]; error bars are Poisson sqrt(N) only (particles are correlated, so the true
    noise is larger; the block errors in the summary table are the honest noise level). Units: particles per m^3."""
    meta = d["meta"]
    xe, ze = d["x_edges"], d["z_edges"]
    xc = 0.5 * (xe[1:] + xe[:-1])
    kz = ze[1:] <= z_ground + 1e-9
    n = d["xz_count"][:, :, kz].sum(axis=2)
    vol = (xe[1] - xe[0]) * meta["ly"] * (ze[1] - ze[0]) * kz.sum()
    conc = n / meta["n_outputs_read"] / vol
    fig, ax = plt.subplots(2, 1, figsize=(7, 7), sharex=True)
    for i, r in enumerate(d["bins"]):
        ax[0].plot(xc, conc[i], color=COLORS[i], label=label(r))
        if i > 0:
            with np.errstate(invalid="ignore", divide="ignore"):
                ratio = n[i] / n[0]
                err = ratio * np.sqrt(1.0 / n[i] + 1.0 / n[0])
            ax[1].errorbar(xc, ratio, yerr=err, color=COLORS[i], label=r["name"], capsize=2)
    ax[0].set_ylabel("conc. z < %g m [particles / m^3]" % z_ground)
    ax[0].legend(fontsize=8)
    ax[1].axhline(1, color="k", lw=0.5)
    ax[1].set_ylabel("ratio to tracer")
    ax[1].set_xlabel("x [m] (sources at 8-20 m)")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "size_bins_ground_vs_x.png"), dpi=150)
    plt.close(fig)


def write_summary(d, out, n_blocks):
    """Per bin, mean over the outputs read with block standard errors (n_blocks consecutive blocks):
    particles in the box, particles below z_ground, both as ratio to the tracer, and the mean height."""
    tot, tot_se = block_means(d["series_count"], n_blocks)
    gr, gr_se = block_means(d["series_ground"], n_blocks)
    rg, rg_se = block_ratio_to_first(d["series_ground"], n_blocks)
    ze = d["z_edges"]
    zc = 0.5 * (ze[1:] + ze[:-1])
    pz = d["xz_count"].sum(axis=1)
    zmean = (pz * zc).sum(axis=1) / np.maximum(pz.sum(axis=1), 1)
    path = os.path.join(out, "size_bins_summary.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["bin", "d_um", "v_set_m_s", "particles_in_box", "se", "near_ground", "se",
                    "near_ground_ratio_to_tracer", "se", "mean_z_m"])
        for i, r in enumerate(d["bins"]):
            w.writerow([r["name"], r["d_um"], "%.3e" % r["v_set"], "%.0f" % tot[i], "%.0f" % tot_se[i],
                        "%.0f" % gr[i], "%.0f" % gr_se[i], "%.4f" % rg[i], "%.4f" % rg_se[i], "%.3f" % zmean[i]])
    return path


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--reduced", required=True, help="size_bins.npz from reduce_size_bins.py")
    p.add_argument("--out", required=True, help="figure folder")
    p.add_argument("--ly", type=float, default=256.0, help="domain width in y [m] (default 256)")
    p.add_argument("--zmax", type=float, default=80.0, help="top of the profile plot [m] (default 80)")
    p.add_argument("--z-ground", type=float, default=2.0, help="near-ground layer [m] (default 2 = one cell)")
    p.add_argument("--min-count", type=int, default=1000, help="ages with fewer particles are not plotted")
    p.add_argument("--blocks", type=int, default=5, help="blocks for the standard errors (default 5)")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    d = load(a.reduced)
    d["meta"]["ly"] = a.ly
    plot_height_vs_age(d, a.out, a.min_count)
    plot_profiles(d, a.out, a.zmax)
    plot_ground_vs_x(d, a.out, a.z_ground)
    print("wrote figures and", write_summary(d, a.out, a.blocks))


if __name__ == "__main__":
    main()
