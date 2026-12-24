"""
LSM group sweep: plots of the standardised SGS velocity distribution written by scripts/reduce_sgs_velocity.py.

Purpose, method and limits: see the docstring of scripts/reduce_sgs_velocity.py (professor 2026-12-24: the SGS
  velocity should stay Gaussian; the limiter should touch ~0.1 % of the particles, not ~1 %).

Figures, in --out (default: the folder of the npz):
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
  sgs_velocity_summary.csv: the reducer's table again (skewness, kurtosis, shares beyond k, zero share).

Run:  python scripts/plot_sgs_velocity.py --npz <folder>/sgs_velocity/sgs_velocity.npz
"""
import argparse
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
    regions = [(str(r), *v) for r, v in zip(d["region_names"], d["regions"])]
    write_summary(out / "sgs_velocity_summary.csv", np.array(names), regions, d["moments"], d["tail"],
                  d["n_zero"], d["n_all"], d["n_skipped"])
    print(f"[SUCCESS] -> {out}")


if __name__ == "__main__":
    main()
