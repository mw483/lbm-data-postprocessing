"""
Extra numbers from the size-bin runs that need no new simulation (kaka, 2026-12-04, for the presentation):

  1. u* of the run from Output/flow_control.csv, and the theory numbers that use it
  2. fit of the near-ground enhancement against settling speed, ratio = exp(v_s / v*), with the surface-layer
     (Rouse-type) expectation for the slope
  3. time and distance from release to deposition, and the deposited fraction, per bin (runs with deposit files)
  5. detection limit: the smallest fall speed and near-ground enhancement the run can tell from zero
  (4, airborne fraction and mean height, is compare_size_bins.py; 6, release height, is reduce_size_bins.py
  --split-height, whose output this script also takes: every bin is compared with the tracer of the same height.)

  python scripts/size_bins_metrics.py --out <folder> --flow-control <run>/Output/flow_control.csv \\
      --run reflect=<gravity>/size_bins.npz [--run sens=<gravity_sens>/size_bins.npz --run vd=<vd>/size_bins.npz]

Without --flow-control, --u-star gives u* by hand; without either, the theory columns are nan.
The enhancement fit is meant for reflecting runs (flg_ground 0): with deposition the ground removes particles, so
the equilibrium it rests on does not hold (the fit is still written, flagged in the table).

Outputs:
  metrics_fit.csv                per run: u*, fitted slope and v*, theory slope, detection limits
  metrics_bins.csv               per run and bin: settling, Rouse number, enhancement, fall speed, deposition numbers
  metrics_enhancement_fit.png    ln(near-ground ratio to tracer) against v_s, fit and theory
  metrics_deposition_time.png    time from release to deposition and where deposits land (runs with deposit files)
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
from physics_core.size_bin_stats import blocks_of, fall_speed, n_sources  # noqa: E402
from plot_size_bins import COLORS, aero_limit, load  # noqa: E402

KAPPA = 0.4
MARKERS = ["o", "s", "^", "D"]
STYLES = ["-", "--", ":", "-."]


def read_flow_control(path, t_start):
    """u* of the run over t >= t_start from Output/flow_control.csv (LBM-city flg_flow_ctrl 1): ustar_wf is the
    plan-mean wall-function friction velocity at the ground, sqrt(mean ustar_wf^2) (stress averages, not u*);
    ustar_D (total drag) and ustar_G (driving force) are given for comparison."""
    d = np.genfromtxt(path, delimiter=",", names=True)
    w = d[d["time"] >= t_start]
    if w.size == 0:
        raise ValueError("%s: no rows with time >= %g" % (path, t_start))
    return {"u_star": float(np.sqrt(np.mean(w["ustar_wf"] ** 2))), "u_star_D": float(np.mean(w["ustar_D"])),
            "u_star_G": float(np.mean(w["ustar_G"])), "rows": int(w.size),
            "t_range": "%g-%g s" % (w["time"].min(), w["time"].max())}


def tracer_of(rows, i):
    """Index of the tracer (v_set = 0) bin matching bin i: same release height when bins were split, else the
    first tracer bin; None if the run has no tracer."""
    z = rows[i].get("z_source")
    tr = [j for j, r in enumerate(rows) if r["v_set"] == 0]
    same = [j for j in tr if rows[j].get("z_source") == z]
    return (same or tr or [None])[0]


def near_ground_ratio(d, i, j, n_blocks):
    """Near-ground count of bin i over tracer bin j: mean and standard error over n_blocks time blocks."""
    b = blocks_of(d["series_ground"], n_blocks)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = b[:, i] / b[:, j]
    return r.mean(), r.std(ddof=1) / np.sqrt(n_blocks)


def fit_through_origin(x, y, se):
    """Weighted least squares y = b x (no intercept): b, standard error (scaled by sqrt(chi2/dof) when > 1), chi2/dof."""
    ok = np.isfinite(y) & np.isfinite(se) & (se > 0)
    x, y, w = x[ok], y[ok], 1.0 / se[ok] ** 2
    if x.size < 2:
        return np.nan, np.nan, np.nan
    b = np.sum(w * x * y) / np.sum(w * x * x)
    se_b = 1.0 / np.sqrt(np.sum(w * x * x))
    chi2 = np.sum(w * (y - b * x) ** 2) / (x.size - 1)
    return b, se_b * max(1.0, np.sqrt(chi2)), chi2


def tracer_mean_height(d, j):
    ze = d["z_edges"]
    zc = 0.5 * (ze[1:] + ze[:-1])
    pz = d["xz_count"][j].sum(axis=0)
    return float((pz * zc).sum() / max(pz.sum(), 1))


def deposition_numbers(d, i, x_source):
    """Deposited fraction (deposits / particles released in the outputs read), and time and distance from release to
    deposition: mean, median, 10 and 90 % of the age histogram (ages up to the reducer's --max-age), mean x of the
    deposits minus the mean source x."""
    nan = dict(dep_fraction=np.nan, t_mean=np.nan, t_median=np.nan, t_p10=np.nan, t_p90=np.nan, dist_mean=np.nan)
    if "dep_series" not in d:
        return nan
    meta = d["meta"]
    released = meta["n_outputs_read"] * meta.get("stride", 1) * n_sources(d["bins"][i])
    h = d["dep_age"][i]
    if h.sum() == 0:
        return dict(nan, dep_fraction=0.0)
    t = (np.arange(h.size) + 0.5) * meta["dt_output"]
    cdf = np.cumsum(h) / h.sum()
    xe = d["x_edges"]
    xc = 0.5 * (xe[1:] + xe[:-1])
    hx = d["dep_x"][i]
    return dict(dep_fraction=d["dep_series"][:, i].sum() / released, t_mean=float((h * t).sum() / h.sum()),
                t_median=float(np.interp(0.5, cdf, t)), t_p10=float(np.interp(0.1, cdf, t)),
                t_p90=float(np.interp(0.9, cdf, t)), dist_mean=float((hx * xc).sum() / hx.sum() - x_source))


def run_metrics(lab, d, u_star, z0, n_blocks, t_fit, min_count, x_source):
    """Per-bin numbers and the fit for one run."""
    rows = d["bins"]
    meta = d["meta"]
    h = meta["z_ground"]
    dt_out = meta["dt_output"]
    per_bin = []
    for i, r in enumerate(rows):
        j = tracer_of(rows, i)
        rec = dict(run=lab, bin=r["name"], v_set=r["v_set"], v_dep=r.get("v_dep", 0.0))
        if j is None or j == i:
            rec.update(ratio=1.0 if j == i else np.nan, ratio_se=0.0, fall=np.nan, fall_se=np.nan)
        else:
            rec["ratio"], rec["ratio_se"] = near_ground_ratio(d, i, j, n_blocks)
            sub = [j, i]
            f, fse = fall_speed(d["age_count"][sub], d["age_z"][sub], d["age_z2"][sub], dt_out, t_fit, min_count)
            rec["fall"], rec["fall_se"] = f[1], fse[1]
        rec["rouse"] = r["v_set"] / (KAPPA * u_star) if u_star else np.nan
        rec["sink_limit"] = aero_limit(r["v_set"], u_star, z0, h / 2) if u_star else np.nan
        rec["removal_time"] = h / rec["v_dep"] if rec["v_dep"] > 0 else np.nan
        rec.update(deposition_numbers(d, i, x_source))
        per_bin.append(rec)
    s = np.array([i for i, r in enumerate(rows) if r["v_set"] > 0 and np.isfinite(per_bin[i]["ratio"])])
    vs = np.array([rows[i]["v_set"] for i in s])
    ratio = np.array([per_bin[i]["ratio"] for i in s])
    rse = np.array([per_bin[i]["ratio_se"] for i in s])
    with np.errstate(invalid="ignore", divide="ignore"):
        y, yse = np.log(ratio), rse / ratio
    b, b_se, chi2 = fit_through_origin(vs, y, yse) if s.size else (np.nan, np.nan, np.nan)
    j0 = tracer_of(rows, 0)
    zbar = tracer_mean_height(d, j0) if j0 is not None else np.nan
    z1 = h / 2
    fall_se = np.array([r["fall_se"] for r in per_bin if np.isfinite(r["fall_se"])])
    ratio_se = np.array([r["ratio_se"] for r in per_bin if r["ratio_se"] > 0])
    det_ratio = 2 * np.median(ratio_se) if ratio_se.size else np.nan
    fit = dict(run=lab, deposit_files=bool("dep_series" in d), slope_s_per_m=b, slope_se=b_se, chi2_dof=chi2,
               v_star_m_s=1.0 / b if b and np.isfinite(b) and b > 0 else np.nan,
               tracer_mean_z_m=zbar, z1_m=z1,
               theory_slope_s_per_m=np.log(zbar / z1) / (KAPPA * u_star) if u_star else np.nan,
               implied_z2_m=z1 * np.exp(b * KAPPA * u_star) if u_star and np.isfinite(b) else np.nan,
               detect_fall_m_s=2 * np.median(fall_se) if fall_se.size else np.nan,
               detect_ratio=det_ratio,
               detect_vs_from_ratio_m_s=np.log(1 + det_ratio) / b if np.isfinite(b) and b > 0 else np.nan)
    fit["note"] = "deposition run: enhancement fit not meaningful" if "dep_series" in d else ""
    return per_bin, fit, (vs, ratio, rse)


def plot_fit(results, out, u_star):
    """What: log of the near-ground concentration (z < h) of each settling bin divided by the tracer's, against its
    settling speed, per run, with the fitted line ln(ratio) = v_s / v* through the origin and the surface-layer
    expectation. Why: one law for all sizes (densities and diameters together): if it holds, any particle (PM10,
    pollen) is predicted from v_s alone. Reference: with a reflecting ground, settling balances turbulent mixing and
    c(z) ~ z^(-v_s/(kappa u*)) (Rouse profile), so ratio = (z2/z1)^(v_s/(kappa u*)) between a near-ground height z1
    (h/2) and a plume height z2 (here the tracer's mean height) [rough guide: the plume is not in equilibrium].
    Units: v_s m/s; ratio of particles per output in the layer, n time blocks for the errors."""
    fig, ax = plt.subplots(figsize=(7, 5))
    vmax = 0
    for j, (lab, (_, fit, (vs, ratio, rse))) in enumerate(results):
        if not vs.size:
            continue
        with np.errstate(invalid="ignore", divide="ignore"):
            ax.errorbar(vs, np.log(ratio), yerr=rse / ratio, fmt=MARKERS[j], color="C%d" % j, capsize=3,
                        label="%s (bins)" % lab)
        vmax = max(vmax, vs.max())
        x = np.linspace(0, vs.max() * 1.05, 50)
        if np.isfinite(fit["slope_s_per_m"]):
            ax.plot(x, fit["slope_s_per_m"] * x, color="C%d" % j, ls="-",
                    label="%s fit: v* = %.3g m/s" % (lab, fit["v_star_m_s"]))
        if u_star and np.isfinite(fit["theory_slope_s_per_m"]) and not fit["deposit_files"]:
            ax.plot(x, fit["theory_slope_s_per_m"] * x, color="C%d" % j, ls="--",
                    label="%s theory ln(z2/z1)/(kappa u*), z2 = %.1f m" % (lab, fit["tracer_mean_z_m"]))
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("settling speed v_s [m/s]")
    ax.set_ylabel("ln(near-ground conc. / tracer)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "metrics_enhancement_fit.png"), dpi=150)
    plt.close(fig)


def plot_deposition_time(runs, out, x_source):
    """What: (top) distribution of the time from release to deposition per bin, as a fraction of that bin's deposits
    per second; (bottom) cumulative fraction of deposits against distance downwind of the mean source x. Why: how
    far and how long each size travels before it reaches the ground for good (PM2.5 far, coarse near).
    Reference: for a plume of depth H the removal time is about H/v_d [rough guide]. Units: 1/s; m.
    Ages beyond the reducer's --max-age are not counted."""
    dep = [(j, lab, d) for j, (lab, d) in enumerate(runs) if "dep_series" in d]
    if not dep:
        return
    fig, ax = plt.subplots(2, 1, figsize=(7.5, 7.5))
    for j, lab, d in dep:
        dt = d["meta"]["dt_output"]
        xe = d["x_edges"]
        xc = 0.5 * (xe[1:] + xe[:-1])
        for i, r in enumerate(d["bins"]):
            h = d["dep_age"][i]
            if h.sum() == 0:
                continue
            t = (np.arange(h.size) + 0.5) * dt
            ax[0].plot(t, h / h.sum() / dt, color=COLORS[i % len(COLORS)], ls=STYLES[j], label="%s, %s" % (r["name"], lab))
            hx = d["dep_x"][i]
            ax[1].plot(xc - x_source, np.cumsum(hx) / hx.sum(), color=COLORS[i % len(COLORS)], ls=STYLES[j],
                       label="%s, %s" % (r["name"], lab))
    ax[0].set_xlabel("time from release to deposition [s]")
    ax[0].set_ylabel("fraction of deposits per s")
    ax[0].legend(fontsize=7)
    ax[1].set_xlabel("distance downwind of the mean source x [m]")
    ax[1].set_ylabel("cumulative fraction of deposits")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "metrics_deposition_time.png"), dpi=150)
    plt.close(fig)


def write_csv(path, recs):
    if not recs:
        return
    keys = list(recs[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(keys)
        for r in recs:
            w.writerow(["%.4g" % v if isinstance(v, float) else v for v in (r[k] for k in keys)])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run", action="append", required=True, metavar="LABEL=PATH",
                   help="a run: label and size_bins.npz (repeat, up to 4)")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--flow-control", default=None, help="Output/flow_control.csv of the run (gives u*)")
    p.add_argument("--t-start", type=float, default=900.0, help="u* averaged over t >= this [s] (default 900)")
    p.add_argument("--u-star", type=float, default=None, help="u* by hand [m/s] (instead of --flow-control)")
    p.add_argument("--z0", type=float, default=0.01, help="roughness length [m] (default 0.01)")
    p.add_argument("--blocks", type=int, default=5, help="time blocks for the errors (default 5)")
    p.add_argument("--t-fit", type=float, default=15.0, help="ages [s] for the fall speed (default 15)")
    p.add_argument("--min-count", type=int, default=1000, help="ages with fewer particles are skipped")
    p.add_argument("--x-source", type=float, default=14.0, help="mean source x [m] (default 14: sources 8-20 m)")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    u_star = a.u_star
    if a.flow_control:
        fc = read_flow_control(a.flow_control, a.t_start)
        u_star = fc["u_star"]
        print("u* (wall function) = %.4f m/s over %s (%d rows); total drag %.4f, driving force %.4f"
              % (fc["u_star"], fc["t_range"], fc["rows"], fc["u_star_D"], fc["u_star_G"]))
    runs = []
    for it in a.run:
        if "=" not in it:
            sys.exit("[ERROR] --run needs LABEL=path/size_bins.npz, got %s" % it)
        lab, path = it.split("=", 1)
        runs.append((lab, load(path)))
    if len(runs) > len(MARKERS):
        sys.exit("[ERROR] at most %d runs" % len(MARKERS))
    results, bins_all, fits = [], [], []
    for lab, d in runs:
        per_bin, fit, pts = run_metrics(lab, d, u_star, a.z0, a.blocks, a.t_fit, a.min_count, a.x_source)
        fit["u_star_m_s"] = u_star if u_star else np.nan
        results.append((lab, (per_bin, fit, pts)))
        bins_all += per_bin
        fits.append(fit)
    write_csv(os.path.join(a.out, "metrics_bins.csv"), bins_all)
    write_csv(os.path.join(a.out, "metrics_fit.csv"), fits)
    plot_fit(results, a.out, u_star)
    plot_deposition_time(runs, a.out, a.x_source)
    for f in fits:
        print("%s: v* = %.3g m/s (slope %.3g +- %.2g s/m, chi2/dof %.2g), theory slope %.3g s/m, detection: fall "
              "%.2g m/s, ratio %.3g %s" % (f["run"], f["v_star_m_s"], f["slope_s_per_m"], f["slope_se"], f["chi2_dof"],
                                         f["theory_slope_s_per_m"], f["detect_fall_m_s"], f["detect_ratio"], f["note"]))
    print("wrote", a.out)


if __name__ == "__main__":
    main()
