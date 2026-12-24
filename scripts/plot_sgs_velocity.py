"""
LSM group sweep: plots of the standardised SGS velocity distribution written by scripts/reduce_sgs_velocity.py.

Purpose, method and limits: see the docstring of scripts/reduce_sgs_velocity.py (professor 2026-12-24: the SGS
  velocity should stay Gaussian; the limiter should touch ~0.1 % of the particles, not ~1 %).

Figures, in --out (default: the folder of the npz); sgs_rms_profile and sgs_fast_share are the simple ones
to show, the others are for our interpretation:
  sgs_xi_pdf_<region>.png
    What: pdf of xi = (u_s - cell mean) / cell rms per component (u, v, w), one line per group, log scale, with
      the standard Gaussian (black dashed) and the cut levels 2.449 (present limit) and 3.29 (0.1 %) dotted.
    Why: a Gaussian is a parabola on this log scale; a cut-off, a pile-up at the cap or heavy tails show at once.
    Reference: standard normal (the model's increments are Gaussian; Thomson 1987 [U]). Units: dimensionless; pdf per
      unit xi; sample = the reducer's outputs and region.
  sgs_tail_share.png
    What: share of particles with |xi| > k against k, per group, rows = regions, columns = components; the
      Gaussian share erfc(k / sqrt 2) as the black curve; error bars = the two halves of the outputs.
    Why: the share beyond k is what a cap at k sigma would touch; the professor's target is ~0.1 % (k = 3.29).
      Groups that clip only at 4 sigma (G3, G5) show the would-be share at lower k.
    Reference: Gaussian 4.6 %, 1.4 %, 0.27 %, 0.10 %, 0.006 % at k = 2, 2.449, 3, 3.29, 4. Units: fraction; k in
      cell rms.
  sgs_rms_profile.png / .csv  (main figure, kaka 2026-12-24: raw quantity, read like a wind profile)
    What: the typical size of the random (SGS) velocity, rms of u_s, v_s, w_s [m/s] = sqrt(mean of u_s^2) over
      the particles of a group at that height (those with all three SGS components exactly 0 are left out: G1), against height, in the far wake (x/H --profile-x, default 1.5-5,
      y = the reducer box). One line per group (G0 thick black), roof height dotted.
    Why: a limiter that removes energy shows as a lower line than the group without it; a setting that adds
      energy (e.g. de/dt along the path) as a higher one. The limiter's purpose is to touch the velocities as
      little as possible, so a good setting should not move this profile.
    Reference: none published for this flow (the model's own target is sigma = sqrt(2e/3), e not saved);
      comparison between groups. Units: m/s; height in m; 4 m layers (reducer cells); all outputs read.
  sgs_rms_stations.png / .csv  (Okaze et al. 2021 style; kaka 2026-12-24)
    What: the same rms of the SGS velocity [m/s], as vertical profiles at x/H stations behind the building
      (--stations, default 0.25 0.5 1 1.5 2 3; each 16 m wide = two reducer cells), drawn side by side over the
      building outline, each profile offset to its station with a common speed scale bar; y = the cells within
      --profile-y-half of the centre plane (default 16 m). Groups --station-groups (default G0, G3, G5, G7).
    Why: shows where along the wake each setting carries more or less SGS energy, in the layout used for
      wind profiles in AIJ LES papers (Okaze et al. 2021, their velocity and k figures [U]).
    Reference: none for the SGS velocity (the tunnel measures the total flow); comparison between groups.
      Units: m/s (scale bar), x/H and z/H; outputs read by the reducer.
  sgs_fast_share.png / .csv
    What: per group, the % of particles in --share-region (default far_wake) whose --share-component (default
      w) SGS velocity differs from its neighbourhood mean by more than 3 times the typical value there (mean and
      rms of its 8x16x4 m cell; cells with fewer than the reducer's --min-count particles left out). Horizontal line: 0.27 %, what a bell curve (Gaussian) gives. Error bars: the two halves of the run.
    Why: one number per group for "how often are particles very fast"; a perfect bell curve sits on the line.
    Reference: Gaussian 0.27 % beyond 3 sigma. Caveat: the cell rms is not the particle's own sigma (e varies
      inside the cell), which raises every bar; compare the bars with each other, not only with the line.
  sgs_velocity_summary.csv: the reducer's table again (skewness, kurtosis, shares beyond k, zero share).

Run:  python scripts/plot_sgs_velocity.py --npz <folder>/sgs_velocity/sgs_velocity.npz
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.reduce_sgs_velocity import COMPONENTS, write_summary   # noqa: E402

MARK_K = (2.449, 3.29)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--npz", required=True, help="sgs_velocity.npz of reduce_sgs_velocity.py")
    p.add_argument("--out", default=None, help="output folder (default: the folder of the npz)")
    p.add_argument("--skip-group", action="append", default=[], help="group name to leave out (repeat)")
    p.add_argument("--profile-x", type=float, nargs=2, default=(1.5, 5.0), help="x/H range of the rms profile")
    p.add_argument("--x-wall", type=float, default=544.0, help="leeward wall x [m] (x/H = 0)")
    p.add_argument("--H", type=float, default=64.0, help="building height [m]")
    p.add_argument("--stations", type=float, nargs="+", default=(0.25, 0.5, 1.0, 1.5, 2.0, 3.0),
                   help="x/H of the station profiles")
    p.add_argument("--station-width", type=float, default=16.0, help="x width of a station [m] (default 16)")
    p.add_argument("--profile-y-half", type=float, default=16.0, help="station profiles: |y - 352| below this [m]")
    p.add_argument("--station-groups", nargs="+", default=("G0_present", "G3_clip4", "G5_all_clip4", "G7_all_clip245"),
                   help="groups in the station figure (names; unknown names are skipped)")
    p.add_argument("--share-region", default="far_wake", help="region of the fast-particle bar chart")
    p.add_argument("--share-component", default="w", choices=COMPONENTS, help="component of the bar chart")
    return p.parse_args(argv)


def colours(names):
    cyc = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    return {n: ("k" if i == 0 else cyc[(i - 1) % len(cyc)]) for i, n in enumerate(names)}


def plot_pdf(d, names, keep, ri, path):
    edges = d["xi_edges"]
    xc, w = 0.5 * (edges[1:] + edges[:-1]), np.diff(edges)
    col = colours(names)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), sharey=True)
    gauss = np.exp(-0.5 * xc ** 2) / math.sqrt(2 * math.pi)
    for i, ax in enumerate(axes):
        for gi in keep:
            h = d["hist"][:, gi, ri, i, :].sum(axis=0)
            total = d["moments"][:, gi, ri, i, 0].sum()
            if total <= 0:
                continue
            pdf = np.where(h > 0, h / (total * w), np.nan)
            ax.plot(xc, pdf, color=col[names[gi]], lw=1.4 if gi == 0 else 1.0, label=names[gi])
        ax.plot(xc, gauss, "k--", lw=1.0, label="Gaussian")
        for k in MARK_K:
            for s in (-1, 1):
                ax.axvline(s * k, color="0.5", ls=":", lw=0.8)
        ax.set_yscale("log")
        ax.set_ylim(1e-7, 1.0)
        ax.set_xlim(-6, 6)
        ax.set_xlabel(f"xi = ({COMPONENTS[i]}_s - cell mean) / cell rms")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("pdf")
    axes[-1].legend(fontsize=7)
    fig.suptitle(f"region {d['region_names'][ri]}; dotted: |xi| = 2.449 (present limit), 3.29 (0.1 %)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_tail(d, names, keep, path):
    k = d["k_list"]
    regions = d["region_names"]
    col = colours(names)
    kk = np.linspace(1.5, 5.5, 100)
    gauss = np.array([math.erfc(v / math.sqrt(2)) for v in kk])
    fig, axes = plt.subplots(len(regions), 3, figsize=(13, 3.0 * len(regions)), sharex=True, sharey=True,
                             squeeze=False)
    for ri in range(len(regions)):
        for i in range(3):
            ax = axes[ri, i]
            for gi in keep:
                cnt = d["moments"][:, gi, ri, i, 0]
                if cnt.sum() <= 0:
                    continue
                share = d["tail"][:, gi, ri, i, :].sum(axis=0) / cnt.sum()
                halves = d["tail"][:, gi, ri, i, :] / np.where(cnt > 0, cnt, np.nan)[:, None]
                err = np.abs(halves[0] - halves[1]) / 2
                ax.errorbar(k, np.where(share > 0, share, np.nan), yerr=err, fmt="-o", ms=3, capsize=2,
                            color=col[names[gi]], lw=1.4 if gi == 0 else 1.0, label=names[gi])
            ax.plot(kk, gauss, "k--", lw=1.0, label="Gaussian")
            ax.axhline(1e-3, color="0.5", ls=":", lw=0.8)
            ax.set_yscale("log")
            ax.set_ylim(1e-7, 0.2)
            ax.grid(alpha=0.3)
            if ri == 0:
                ax.set_title(f"component {COMPONENTS[i]}", fontsize=9)
            if i == 0:
                ax.set_ylabel(f"{regions[ri]}\nshare |xi| > k")
            if ri == len(regions) - 1:
                ax.set_xlabel("k (cell rms)")
    axes[0, -1].legend(fontsize=7)
    fig.suptitle("dotted: 0.1 % (professor's target); bars: half the difference between the two halves", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def rms_profile(d, x_range_h, x_wall, h, y_range=None):
    """{group index: (z centres [m], rms [3] per z [m/s], n per z)} over the cells with x/H in x_range_h
    (cell centre) and, if given, y centre in y_range [m]."""
    nx, ny, nz = (int(v) for v in d["grid_n"])
    lo, dd = d["grid_lo"], d["grid_d"]
    xc_h = (lo[0] + (np.arange(nx) + 0.5) * dd[0] - x_wall) / h
    yc = lo[1] + (np.arange(ny) + 0.5) * dd[1]
    zc = lo[2] + (np.arange(nz) + 0.5) * dd[2]
    sel_x = (xc_h >= x_range_h[0]) & (xc_h < x_range_h[1])
    sel_y = np.ones(ny, bool) if y_range is None else (yc > y_range[0]) & (yc < y_range[1])
    n = d["cell_n"].reshape(-1, nz, ny, nx)                               # flat = i + nx (j + ny k)
    mean = np.nan_to_num(d["cell_mean"]).reshape(-1, nz, ny, nx, 3)
    rms = np.nan_to_num(d["cell_rms"]).reshape(-1, nz, ny, nx, 3)
    sq = (rms ** 2 + mean ** 2) * n[..., None]                            # sum of u_s^2 per cell
    out = {}
    for g in range(n.shape[0]):
        nn = n[g][:, sel_y][:, :, sel_x].sum(axis=(1, 2))
        s2 = sq[g][:, sel_y][:, :, sel_x, :].sum(axis=(1, 2))
        with np.errstate(invalid="ignore", divide="ignore"):
            out[g] = (zc, np.sqrt(s2 / nn[:, None]), nn)
    return out


def plot_rms_profile(d, names, keep, x_range_h, x_wall, h, out):
    prof = rms_profile(d, x_range_h, x_wall, h)
    col = colours(names)
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.8), sharey=True)
    rows = []
    for gi in keep:
        zc, r, nn = prof[gi]
        ok = nn > 0
        if not ok.any() or not np.nanmax(r[ok]) > 0:
            continue
        for i, ax in enumerate(axes):
            ax.plot(r[ok, i], zc[ok], "-o", ms=2.5, color=col[names[gi]], lw=2.0 if gi == 0 else 1.0,
                    label=names[gi])
        rows += [{"group": names[gi], "z": z, "n": int(c), "rms_u": a, "rms_v": b, "rms_w": w}
                 for z, c, (a, b, w) in zip(zc[ok], nn[ok], r[ok])]
    for i, ax in enumerate(axes):
        ax.axhline(h, color="0.5", ls=":", lw=0.8)
        ax.set_xlabel(f"rms of {COMPONENTS[i]}_sgs [m/s]")
        ax.set_xlim(left=0)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("height z [m] (dotted: roof)")
    axes[-1].legend(fontsize=7)
    fig.suptitle(f"typical random (SGS) velocity against height, x/H {x_range_h[0]:g}-{x_range_h[1]:g} behind the building",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "sgs_rms_profile.png", dpi=150)
    plt.close(fig)
    with open(out / "sgs_rms_profile.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["group", "z", "n", "rms_u", "rms_v", "rms_w"])
        w.writeheader()
        w.writerows(rows)


def nice_scale(v):
    """The smallest round number (1, 2 or 5 x 10^n) not below v, so no profile is wider than the scale bar."""
    if not v > 0:
        return 1.0
    e = math.floor(math.log10(v))
    m = v / 10 ** e
    return (1 if m <= 1 else 2 if m <= 2 else 5 if m <= 5 else 10) * 10 ** e


def plot_rms_stations(d, names, groups, stations, width, y_half, x_wall, h, out, y_centre=352.0):
    """Okaze-style figure: rms profiles at x/H stations, offset along x/H over the building outline."""
    col = colours(names)
    keep = [names.index(g) for g in groups if g in names]
    prof = {xs: rms_profile(d, (xs - 0.5 * width / h, xs + 0.5 * width / h), x_wall, h,
                            (y_centre - y_half, y_centre + y_half)) for xs in stations}
    rmax = max((np.nanmax(prof[xs][gi][1]) for xs in stations for gi in keep
                if np.isfinite(prof[xs][gi][1]).any()), default=0.0)
    gap = min(np.diff(sorted(stations))) if len(stations) > 1 else 0.5
    scale = nice_scale(rmax)                                  # m/s drawn as 0.8 x the smallest station gap
    unit = 0.8 * gap / scale
    fig, axes = plt.subplots(3, 1, figsize=(10, 9.5), sharex=True)
    rows = []
    for i, ax in enumerate(axes):
        ax.add_patch(plt.Rectangle((-0.5, 0.0), 0.5, 1.0, color="0.8", zorder=0))
        for xs in stations:
            ax.axvline(xs, color="0.75", lw=0.6, zorder=1)
            for gi in keep:
                zc, r, nn = prof[xs][gi]
                ok = nn > 0
                ax.plot(xs + r[ok, i] * unit, zc[ok] / h, "-", color=col[names[gi]], lw=1.8 if gi == 0 else 1.1,
                        label=names[gi] if xs == stations[0] else None)
                if i == 0:
                    rows += [{"group": names[gi], "x_H": xs, "z": z, "n": int(c), "rms_u": a, "rms_v": b, "rms_w": w}
                             for z, c, (a, b, w) in zip(zc[ok], nn[ok], r[ok])]
        x0 = stations[0]
        ax.plot([x0, x0 + scale * unit], [1.9, 1.9], "k-", lw=1.5)
        ax.text(x0, 1.93, f"0 - {scale:g} m/s", fontsize=8, va="bottom")
        ax.set_ylim(0, 2.05)
        ax.set_ylabel(f"z/H  ({COMPONENTS[i]}_sgs rms)")
        ax.grid(alpha=0.2)
    axes[-1].set_xlabel("x/H (0 = leeward wall; profiles start at their station line)")
    axes[-1].set_xlim(-0.75, max(stations) + gap)
    axes[0].legend(fontsize=7, ncol=len(keep), loc="upper right")
    fig.suptitle(f"typical random (SGS) velocity behind the building, |y - centre| < {y_half:g} m", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "sgs_rms_stations.png", dpi=150)
    plt.close(fig)
    with open(out / "sgs_rms_stations.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["group", "x_H", "z", "n", "rms_u", "rms_v", "rms_w"])
        w.writeheader()
        w.writerows(rows)


def plot_fast_share(d, names, keep, region, component, out, k=3.0):
    regions = [str(r) for r in d["region_names"]]
    if region not in regions:
        print(f"[WARNING] region {region} not in the npz ({', '.join(regions)}); no sgs_fast_share.png")
        return
    ri, ci = regions.index(region), COMPONENTS.index(component)
    qi = int(np.argmin(np.abs(d["k_list"] - k)))
    col = colours(names)
    labels, val, err = [], [], []
    for gi in keep:
        cnt = d["moments"][:, gi, ri, ci, 0]
        if cnt.sum() <= 0:
            continue
        t = d["tail"][:, gi, ri, ci, qi]
        labels.append(names[gi])
        val.append(100 * t.sum() / cnt.sum())
        halves = 100 * t / np.where(cnt > 0, cnt, np.nan)
        err.append(abs(halves[0] - halves[1]) / 2)
    gauss = 100 * math.erfc(k / math.sqrt(2))
    fig, ax = plt.subplots(figsize=(max(4.5, 1.2 + 0.9 * len(labels)), 4.4))
    ax.bar(range(len(labels)), val, yerr=err, capsize=3, color=[col[l] for l in labels])
    ax.axhline(gauss, color="k", ls="--", lw=1.0)
    ax.text(-0.4, gauss, f"bell curve {gauss:.2f} %", va="bottom", ha="left", fontsize=8)
    ax.set_ylim(0, 1.15 * max(max(v + e for v, e in zip(val, err)), gauss))
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
    ax.set_ylabel(f"% of particles with |{component}_sgs| > {k:g} x typical")
    ax.set_title(f"very fast particles, {region}", fontsize=10)
    ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    fig.savefig(out / "sgs_fast_share.png", dpi=150)
    plt.close(fig)
    with open(out / "sgs_fast_share.csv", "w", encoding="utf-8") as f:
        f.write(f"group,region,component,k,percent,noise_percent,gaussian_percent\n")
        for l, v, e in zip(labels, val, err):
            f.write(f"{l},{region},{component},{k:g},{v:.4f},{e:.4f},{gauss:.4f}\n")


def main(argv=None):
    a = parse_args(argv)
    npz = Path(a.npz)
    out = Path(a.out) if a.out else npz.parent
    out.mkdir(parents=True, exist_ok=True)
    d = dict(np.load(npz, allow_pickle=False))
    names = [str(n) for n in d["group_names"]]
    keep = [i for i, n in enumerate(names) if n not in a.skip_group]
    meta = json.loads(str(d["meta"]))
    print(f"outputs {meta['first_read']}-{meta['last_read']} ({meta['outputs_read']} read), groups {', '.join(names)}")
    for ri, rname in enumerate(d["region_names"]):
        plot_pdf(d, names, keep, ri, out / f"sgs_xi_pdf_{rname}.png")
    plot_tail(d, names, keep, out / "sgs_tail_share.png")
    plot_rms_profile(d, names, keep, a.profile_x, a.x_wall, a.H, out)
    plot_fast_share(d, names, keep, a.share_region, a.share_component, out)
    plot_rms_stations(d, names, [g for g in a.station_groups if g not in a.skip_group], list(a.stations),
                      a.station_width, a.profile_y_half, a.x_wall, a.H, out)
    regions = [(str(r), *v) for r, v in zip(d["region_names"], d["regions"])]
    write_summary(out / "sgs_velocity_summary.csv", np.array(names), regions, d["moments"], d["tail"],
                  d["n_zero"], d["n_all"], d["n_skipped"])
    print(f"[SUCCESS] -> {out}")


if __name__ == "__main__":
    main()
