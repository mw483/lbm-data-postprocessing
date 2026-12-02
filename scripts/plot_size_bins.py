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
  size_bins_sensitivity.png     measured fall speed and near-ground ratio against v_s, all bins (needs >= 2 settling bins)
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
from physics_core.size_bin_stats import age_profile, block_means, block_ratio_to_first, fall_speed  # noqa: E402

COLORS = ["#222222", "#1f77b4", "#ff7f0e", "#d62728", "#2ca02c", "#9467bd", "#8c564b", "#e377c2", "#17becf",
          "#bcbd22", "#7f7f7f", "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5"]  # tracer first, up to 16 bins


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


def plot_sensitivity(d, out, n_blocks, t_fit, min_count):
    """What: for every bin against its settling speed v_s (log axis): (top) the fall speed measured from the run
    (slope of the mean-height gap to the tracer over the first t_fit seconds, before most particles reach the ground)
    and (bottom) the near-ground concentration relative to the tracer. Circles: rho = 1000 (diameter sweep);
    squares: other densities (density sweep). Why: a sensitivity analysis; once v_s is known, d and rho should
    not matter separately, so all bins should fall on one curve. Reference: top, the 1:1 line (Stokes + slip, the
    model's own input; a code check); bottom, no reference [no reference]. Errors: 5 time blocks (bottom)."""
    rows = [r for r in d["bins"]]
    vs = np.array([r["v_set"] for r in rows])
    rho = np.array([r["rho"] for r in rows])
    meas, meas_se = fall_speed(d["age_count"], d["age_z"], d["age_z2"], d["meta"]["dt_output"], t_fit, min_count)
    rg, rg_se = block_ratio_to_first(d["series_ground"], n_blocks)
    s = vs > 0
    if s.sum() < 2:
        return None
    fig, ax = plt.subplots(2, 1, figsize=(7, 8), sharex=True)
    for i in np.where(s)[0]:
        mk = "o" if abs(rho[i] - 1000.0) < 1e-6 else "s"
        ax[0].errorbar(vs[i], meas[i], yerr=meas_se[i], fmt=mk, color=COLORS[i], capsize=3, label=rows[i]["name"])
        ax[1].errorbar(vs[i], rg[i], yerr=rg_se[i], fmt=mk, color=COLORS[i], capsize=3, label=rows[i]["name"])
    lim = [vs[s].min() / 2, vs[s].max() * 2]
    ax[0].plot(lim, lim, "k--", lw=0.8, label="1:1 (Stokes input)")
    ax[0].set_xscale("log")
    ax[0].set_yscale("symlog", linthresh=1e-4)
    ax[0].set_ylabel("measured fall speed (first %g s) [m/s]" % t_fit)
    ax[0].legend(fontsize=7, ncol=2)
    ax[1].axhline(1, color="k", lw=0.5)
    ax[1].set_ylabel("near-ground conc. / tracer")
    ax[1].set_xlabel("settling speed v_s [m/s]")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "size_bins_sensitivity.png"), dpi=150)
    plt.close(fig)
    return meas, meas_se


def write_summary(d, out, n_blocks, z_ground_m, meas=None, meas_se=None):
    """Per bin, mean over the outputs read with block standard errors (n_blocks consecutive blocks):
    particles in the box, particles below the reducer's z_ground, both as ratio to the tracer, the mean height,
    the measured fall speed, and the near-ground concentration in particles/m^3 and, with a super-particle
    weight (weight_ug), in ug/m^3."""
    meta = d["meta"]
    tot, tot_se = block_means(d["series_count"], n_blocks)
    gr, gr_se = block_means(d["series_ground"], n_blocks)
    rg, rg_se = block_ratio_to_first(d["series_ground"], n_blocks)
    ze = d["z_edges"]
    zc = 0.5 * (ze[1:] + ze[:-1])
    pz = d["xz_count"].sum(axis=1)
    zmean = (pz * zc).sum(axis=1) / np.maximum(pz.sum(axis=1), 1)
    vol_ground = meta["lx"] * meta["ly"] * z_ground_m
    path = os.path.join(out, "size_bins_summary.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["bin", "d_um", "rho", "v_set_m_s", "fall_speed_measured_m_s", "se", "particles_in_box", "se",
                    "near_ground", "se", "near_ground_ratio_to_tracer", "se", "mean_z_m",
                    "near_ground_per_m3", "weight_ug", "near_ground_ug_m3"])
        for i, r in enumerate(d["bins"]):
            c = gr[i] / vol_ground
            wt = r.get("weight_ug", float("nan"))
            w.writerow([r["name"], r["d_um"], r["rho"], "%.3e" % r["v_set"],
                        "%.3e" % (meas[i] if meas is not None else float("nan")),
                        "%.1e" % (meas_se[i] if meas_se is not None else float("nan")),
                        "%.0f" % tot[i], "%.0f" % tot_se[i], "%.0f" % gr[i], "%.0f" % gr_se[i],
                        "%.4f" % rg[i], "%.4f" % rg_se[i], "%.3f" % zmean[i],
                        "%.4e" % c, "%.4e" % wt, "%.4e" % (c * wt)])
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
    p.add_argument("--t-fit", type=float, default=15.0,
                   help="ages [s] for the measured fall speed, before particles reach the ground (default 15)")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    d = load(a.reduced)
    d["meta"]["ly"] = a.ly
    plot_height_vs_age(d, a.out, a.min_count)
    plot_profiles(d, a.out, a.zmax)
    plot_ground_vs_x(d, a.out, a.z_ground)
    meas = plot_sensitivity(d, a.out, a.blocks, a.t_fit, a.min_count) or (None, None)
    print("wrote figures and", write_summary(d, a.out, a.blocks, d["meta"]["z_ground"], *meas))


if __name__ == "__main__":
    main()
