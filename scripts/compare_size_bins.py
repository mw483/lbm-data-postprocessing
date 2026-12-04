"""
Compare the size bins of several runs (e.g. the ground conditions reflect / absorb / dry deposition) in one set of
figures, from the size_bins.npz files of scripts/reduce_size_bins.py.

Purpose: the professor's deposition test (2026-12-02/03, kaka: "both modes so we can compare"): same flow, same
sources and same bins, only the ground condition changes, so the differences between runs are the ground condition
plus sampling noise. The first run is the reference (normally the reflecting run).

  python scripts/compare_size_bins.py --out <folder> --u-star <u*> \\
      --run reflect=<gravity run>/size_bins.npz --run absorb=<absorb run>/size_bins.npz --run vd=<vd run>/size_bins.npz

Colour = bin (as in plot_size_bins.py), line style = run (solid, dashed, dotted, dash-dot, in the order given).
Bins are matched by name; a bin missing in a run is left out of that run's lines.

Outputs (see the captions in each function):
  compare_ground_vs_x.png       near-ground concentration along x, and its ratio to the first run
  compare_airborne_vs_age.png   fraction of released particles still in the box against age, and ratio to the first run
  compare_deposition.png        deposits along x, and measured deposition velocity per bin and run vs input and theory
  compare_height_vs_age.png     mean height against age, and the difference to the first run
  compare_summary.csv           one row per run and bin
"""
import argparse
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from physics_core.size_bin_stats import age_profile, block_means, n_sources  # noqa: E402
from plot_size_bins import COLORS, aero_limit, effective_vdep, load  # noqa: E402

STYLES = ["-", "--", ":", "-."]
HATCHES = ["", "//", "..", "xx"]


def parse_runs(items):
    runs = []
    for it in items:
        if "=" not in it:
            sys.exit("[ERROR] --run needs LABEL=path/size_bins.npz, got %s" % it)
        lab, path = it.split("=", 1)
        runs.append((lab, path))
    if not 2 <= len(runs) <= len(STYLES):
        sys.exit("[ERROR] give 2 to %d runs" % len(STYLES))
    return runs


def bin_order(runs):
    """Bin names in the order of the first run, then any extra names of later runs; colour index per name."""
    names = []
    for _, d in runs:
        for r in d["bins"]:
            if r["name"] not in names:
                names.append(r["name"])
    return names


def index_of(d, name):
    for i, r in enumerate(d["bins"]):
        if r["name"] == name:
            return i
    return None


def released_per_age(d, n_releases):
    """Particles released per bin that can have each age in the outputs read, array (bins, ages): sources of the
    bin x the number of (output, release) pairs with that age. Output n holds release r (0, 1, ...) at age
    n - release_start - r; n_releases None = releases continue through the last output read."""
    m = d["meta"]
    outs = d["series_output"]
    na = d["age_count"].shape[1]
    ages = np.arange(na)
    r = outs[None, :] - m["release_start"] - ages[:, None]          # release number holding age a at output n
    ok = r >= 0
    if n_releases is not None:
        ok &= r < n_releases
    pairs = ok.sum(axis=1).astype(float)
    return np.array([n_sources(row) for row in d["bins"]], dtype=float)[:, None] * pairs[None, :]


def plot_ground_vs_x(runs, names, out, z_ground):
    """What: concentration in the lowest z_ground metres along the wind, per bin and run, and its ratio to the
    first run. Why: the near-ground air is what people breathe; the ratio shows how much a ground condition
    (absorb, dry deposition) depletes it compared with reflection. Reference: none [no reference]; with
    deposition the ratio should fall below 1 and fall further with x (longer ground contact). Units: particles
    per m^3, mean over the outputs read."""
    fig, ax = plt.subplots(2, 1, figsize=(7.5, 7.5), sharex=True)
    conc = {}
    for j, (lab, d) in enumerate(runs):
        meta = d["meta"]
        xe, ze = d["x_edges"], d["z_edges"]
        xc = 0.5 * (xe[1:] + xe[:-1])
        kz = ze[1:] <= z_ground + 1e-9
        vol = (xe[1] - xe[0]) * meta["ly"] * (ze[1] - ze[0]) * kz.sum()
        c = d["xz_count"][:, :, kz].sum(axis=2) / meta["n_outputs_read"] / vol
        conc[lab] = (xc, c)
        for name in names:
            i = index_of(d, name)
            if i is None:
                continue
            k = names.index(name)
            ax[0].plot(xc, c[i], color=COLORS[k], ls=STYLES[j], label="%s, %s" % (name, lab))
    ref_lab, ref = runs[0]
    for j, (lab, d) in enumerate(runs[1:], start=1):
        xc, c = conc[lab]
        xr, cr = conc[ref_lab]
        if len(xc) != len(xr) or not np.allclose(xc, xr):
            continue
        for name in names:
            i, i0 = index_of(d, name), index_of(ref, name)
            if i is None or i0 is None:
                continue
            with np.errstate(invalid="ignore", divide="ignore"):
                ax[1].plot(xc, c[i] / cr[i0], color=COLORS[names.index(name)], ls=STYLES[j],
                           label="%s, %s" % (name, lab))
    ax[0].set_ylabel("conc. z < %g m [particles / m^3]" % z_ground)
    ax[0].legend(fontsize=7, ncol=len(runs))
    ax[1].axhline(1, color="k", lw=0.5)
    ax[1].set_ylabel("ratio to run '%s'" % ref_lab)
    ax[1].set_xlabel("x [m]")
    ax[1].legend(fontsize=7, ncol=len(runs) - 1)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "compare_ground_vs_x.png"), dpi=150)
    plt.close(fig)


def plot_airborne_vs_age(runs, names, out, n_releases, min_released):
    """What: the fraction of released particles still in the box against time since release, per bin and run,
    and its ratio to the first run. Why: the clearest picture of deposition loss: in the reflecting run particles
    leave only through the domain faces, so the ratio to it isolates the ground removal (same flow, same sources).
    Reference: dry deposition from a well-mixed layer of depth H removes particles at the rate v_d/H, so the ratio
    should fall roughly like exp(-v_d t / H) once particles reach the ground [rough guide, H not fixed in a
    growing plume]. Units: fraction (0-1); ages with fewer than min_released released particles are not plotted."""
    fig, ax = plt.subplots(2, 1, figsize=(7.5, 7.5), sharex=True)
    frac = {}
    for j, (lab, d) in enumerate(runs):
        dt = d["meta"]["dt_output"]
        rel = released_per_age(d, n_releases)
        t = np.arange(rel.shape[1]) * dt
        ok = rel.min(axis=0) >= min_released
        with np.errstate(invalid="ignore", divide="ignore"):
            f = d["age_count"] / rel
        frac[lab] = (t, f, ok)
        for name in names:
            i = index_of(d, name)
            if i is not None:
                ax[0].plot(t[ok], f[i, ok], color=COLORS[names.index(name)], ls=STYLES[j],
                           label="%s, %s" % (name, lab))
    ref_lab, ref = runs[0]
    t0, f0, ok0 = frac[ref_lab]
    for j, (lab, d) in enumerate(runs[1:], start=1):
        t, f, ok = frac[lab]
        n = min(len(t), len(t0))
        okc = ok[:n] & ok0[:n]
        for name in names:
            i, i0 = index_of(d, name), index_of(ref, name)
            if i is None or i0 is None:
                continue
            with np.errstate(invalid="ignore", divide="ignore"):
                ax[1].plot(t[:n][okc], f[i, :n][okc] / f0[i0, :n][okc], color=COLORS[names.index(name)],
                           ls=STYLES[j], label="%s, %s" % (name, lab))
    ax[0].set_ylabel("airborne fraction (in the box)")
    ax[0].legend(fontsize=7, ncol=len(runs))
    ax[1].axhline(1, color="k", lw=0.5)
    ax[1].set_ylabel("ratio to run '%s'" % ref_lab)
    ax[1].set_xlabel("time since release [s]")
    ax[1].legend(fontsize=7, ncol=len(runs) - 1)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "compare_airborne_vs_age.png"), dpi=150)
    plt.close(fig)


def plot_height_vs_age(runs, names, out, min_count):
    """What: mean height of the particles of each bin against age, per run, and the difference to the first run.
    Why: removal at the ground takes the lowest particles away, so the airborne mean height should rise above the
    reflecting run's. Reference: none [no reference]. Units: m; ages with >= min_count particles."""
    fig, ax = plt.subplots(2, 1, figsize=(7.5, 7.5), sharex=True)
    prof = {}
    for j, (lab, d) in enumerate(runs):
        c, m, _ = age_profile(d)
        t = np.arange(c.shape[1]) * d["meta"]["dt_output"]
        prof[lab] = (t, c, m)
        for name in names:
            i = index_of(d, name)
            if i is None:
                continue
            ok = c[i] >= min_count
            ax[0].plot(t[ok], m[i, ok], color=COLORS[names.index(name)], ls=STYLES[j], label="%s, %s" % (name, lab))
    ref_lab, ref = runs[0]
    t0, c0, m0 = prof[ref_lab]
    for j, (lab, d) in enumerate(runs[1:], start=1):
        t, c, m = prof[lab]
        n = min(len(t), len(t0))
        for name in names:
            i, i0 = index_of(d, name), index_of(ref, name)
            if i is None or i0 is None:
                continue
            ok = (c[i, :n] >= min_count) & (c0[i0, :n] >= min_count)
            ax[1].plot(t[:n][ok], m[i, :n][ok] - m0[i0, :n][ok], color=COLORS[names.index(name)], ls=STYLES[j],
                       label="%s, %s" % (name, lab))
    ax[0].set_ylabel("mean height z [m]")
    ax[0].legend(fontsize=7, ncol=len(runs))
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_ylabel("mean z - mean z (run '%s') [m]" % ref_lab)
    ax[1].set_xlabel("time since release [s]")
    ax[1].legend(fontsize=7, ncol=len(runs) - 1)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "compare_height_vs_age.png"), dpi=150)
    plt.close(fig)


def plot_deposition(runs, names, out, n_blocks, u_star, z0, n_releases):
    """What: (top) deposits per metre of x per released particle, per bin and run (runs with deposit files);
    (bottom) the measured deposition velocity, deposits per second x h / particles below h, per bin: one bar per
    run (hatching = run), with the input v_dep (black marks, flg_ground 2) and the perfect-sink limit
    v_s + kappa u*/ln(z_ref/z0) (red marks, needs --u-star). Why: the comparison asked for (kaka 2026-12-03):
    the dry-deposition run must return its input (code check); the absorb run should approach the limit (theory).
    Reference: Zhang et al. 2001 with Emerson et al. 2020 coefficients (as in GEOS-Chem drydep_mod.F90) for the
    input; neutral log law with z_ref = h/2 for the limit [assumption]. Units: m^-1 per released particle; m/s.
    Errors: n_blocks time blocks."""
    dep_runs = [(j, lab, d) for j, (lab, d) in enumerate(runs) if "dep_series" in d]
    if not dep_runs:
        return
    fig, ax = plt.subplots(2, 1, figsize=(8, 8.5))
    for j, lab, d in dep_runs:
        xe = d["x_edges"]
        xc = 0.5 * (xe[1:] + xe[:-1])
        released = released_per_age(d, n_releases)[:, 0]       # per bin: all releases in the outputs read
        for name in names:
            i = index_of(d, name)
            if i is not None:
                ax[0].plot(xc, d["dep_x"][i] / (xe[1] - xe[0]) / released[i], color=COLORS[names.index(name)],
                           ls=STYLES[j], label="%s, %s" % (name, lab))
    ax[0].set_xlabel("x where deposited [m]")
    ax[0].set_ylabel("deposits per m per released particle")
    ax[0].legend(fontsize=7, ncol=len(dep_runs))
    width = 0.8 / len(runs)
    input_labelled = False
    for j, (lab, d) in enumerate(runs):
        v, se = effective_vdep(d, n_blocks)
        for name in names:
            i = index_of(d, name)
            if i is None:
                continue
            k = names.index(name)
            x = k - 0.4 + width * (j + 0.5)
            ax[1].bar(x, v[i], width, yerr=se[i], color=COLORS[k], hatch=HATCHES[j], edgecolor="k", lw=0.5,
                      capsize=2, label=lab if k == 0 else None)
            if d["bins"][i].get("v_dep", 0.0) > 0:
                ax[1].scatter(x, d["bins"][i]["v_dep"], marker="_", s=200, color="k", zorder=3,
                              label=None if input_labelled else "input v_dep (flg_ground 2)")
                input_labelled = True
    if u_star:
        h = runs[0][1]["meta"]["z_ground"]
        for name in names:
            d0 = next(d for _, d in runs if index_of(d, name) is not None)
            r = d0["bins"][index_of(d0, name)]
            k = names.index(name)
            ax[1].plot([k - 0.4, k + 0.4], [aero_limit(r["v_set"], u_star, z0, h / 2)] * 2, color="r", lw=1.5,
                       label="perfect-sink limit" if k == 0 else None)
    ax[1].set_xticks(range(len(names)))
    ax[1].set_xticklabels(names, rotation=30, fontsize=8)
    ax[1].set_yscale("symlog", linthresh=1e-4)
    ax[1].set_ylabel("deposition velocity [m/s]")
    ax[1].legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "compare_deposition.png"), dpi=150)
    plt.close(fig)


def write_summary(runs, names, out, n_blocks, u_star, z0):
    """One row per run and bin: particles in the box and below z_ground (block means and errors), mean height,
    the near-ground count relative to the first run, deposits per output, measured and input v_dep, and the
    perfect-sink limit."""
    ref_lab, ref = runs[0]
    gr0, _ = block_means(ref["series_ground"], n_blocks)
    path = os.path.join(out, "compare_summary.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "bin", "v_set_m_s", "particles_in_box", "se", "near_ground", "se",
                    "near_ground_ratio_to_" + ref_lab, "mean_z_m", "deposits_per_output", "v_dep_measured_m_s", "se",
                    "v_dep_input_m_s", "perfect_sink_limit_m_s"])
        for lab, d in runs:
            tot, tot_se = block_means(d["series_count"], n_blocks)
            gr, gr_se = block_means(d["series_ground"], n_blocks)
            v, vse = effective_vdep(d, n_blocks)
            ze = d["z_edges"]
            zc = 0.5 * (ze[1:] + ze[:-1])
            pz = d["xz_count"].sum(axis=1)
            zmean = (pz * zc).sum(axis=1) / np.maximum(pz.sum(axis=1), 1)
            dep = d["dep_series"].mean(axis=0) if "dep_series" in d else np.full(len(d["bins"]), np.nan)
            h = d["meta"]["z_ground"]
            for name in names:
                i, i0 = index_of(d, name), index_of(ref, name)
                if i is None:
                    continue
                r = d["bins"][i]
                ratio = gr[i] / gr0[i0] if i0 is not None and gr0[i0] > 0 else float("nan")
                lim = aero_limit(r["v_set"], u_star, z0, h / 2) if u_star else float("nan")
                w.writerow([lab, name, "%.3e" % r["v_set"], "%.0f" % tot[i], "%.0f" % tot_se[i], "%.0f" % gr[i],
                            "%.0f" % gr_se[i], "%.4f" % ratio, "%.3f" % zmean[i], "%.1f" % dep[i], "%.3e" % v[i],
                            "%.1e" % vse[i], "%.3e" % r.get("v_dep", 0.0), "%.3e" % lim])
    return path


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run", action="append", required=True, metavar="LABEL=PATH",
                   help="a run: label and size_bins.npz (repeat; the first is the reference)")
    p.add_argument("--out", required=True, help="figure folder")
    p.add_argument("--ly", type=float, default=256.0, help="domain width in y [m] (default 256)")
    p.add_argument("--z-ground", type=float, default=2.0, help="near-ground layer [m] (default 2 = one cell)")
    p.add_argument("--min-count", type=int, default=1000, help="ages with fewer particles are not plotted")
    p.add_argument("--blocks", type=int, default=5, help="blocks for the standard errors (default 5)")
    p.add_argument("--n-releases", type=int, default=None,
                   help="number of releases (read_particle_box.txt line 1); default: releases continue through "
                        "the last output read")
    p.add_argument("--u-star", type=float, default=None, help="friction velocity [m/s] for the perfect-sink limit")
    p.add_argument("--z0", type=float, default=0.01, help="roughness length [m] for that limit (default 0.01)")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    runs = []
    for lab, path in parse_runs(a.run):
        d = load(path)
        d["meta"]["ly"] = a.ly
        runs.append((lab, d))
    for lab, d in runs[1:]:
        if d["meta"]["release_start"] != runs[0][1]["meta"]["release_start"]:
            print("[WARNING] run %s has another release_start than %s: ages are still comparable" % (lab, runs[0][0]))
    names = bin_order(runs)
    plot_ground_vs_x(runs, names, a.out, a.z_ground)
    plot_airborne_vs_age(runs, names, a.out, a.n_releases, a.min_count)
    plot_height_vs_age(runs, names, a.out, a.min_count)
    plot_deposition(runs, names, a.out, a.blocks, a.u_star, a.z0, a.n_releases)
    print("wrote figures and", write_summary(runs, names, a.out, a.blocks, a.u_star, a.z0))


if __name__ == "__main__":
    main()
