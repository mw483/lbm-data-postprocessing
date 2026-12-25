"""
LSM group sweep: plots of the frozen-SGS-velocity share written by scripts/reduce_sgs_freeze.py.

Purpose, method: see the docstring of scripts/reduce_sgs_freeze.py (a particle's SGS velocity component that is
  bit-for-bit the same 0.8 s later had every update in between rejected).

Figures, in --out (default: the folder of the npz):
  sgs_freeze_profile.png / .csv
    What: % of particles whose SGS velocity did not change between two outputs 0.8 s apart, against height,
      one row per x/H window behind the building (--windows, default 0-1.5 near wake, 1.5-5 far wake), one
      column per component (u, v, w), one line per group (G0 thick black).
    Why: shows where the velocities get stuck; read like a wind profile.
    Reference: 0 for a scheme without freezing; comparison between groups. Units: %; height in m (4 m bins).
  sgs_freeze_share.png
    What: one bar per group, % of all particle pairs in the reducer's bins (default x/H -1 to 12, z < 192 m) with a frozen --component (default w).
    Why: one headline number per setting. Reference: 0. Units: %.

Run:  python scripts/plot_sgs_freeze.py --npz <folder>/sgs_freeze/sgs_freeze.npz
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COMPONENTS = ("u", "v", "w")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--npz", required=True, help="sgs_freeze.npz of reduce_sgs_freeze.py")
    p.add_argument("--out", default=None, help="output folder (default: the folder of the npz)")
    p.add_argument("--windows", type=float, nargs="+", default=(0.0, 1.5, 1.5, 5.0),
                   help="x/H windows as pairs lo hi lo hi ... (must lie on the reducer's x edges)")
    p.add_argument("--component", default="w", choices=COMPONENTS + ("all",), help="component of the bar chart")
    p.add_argument("--zmax", type=float, default=128.0, help="top of the profile plot [m] (default 128 = 2H)")
    return p.parse_args(argv)


def colours(names):
    cyc = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    return {n: ("k" if i == 0 else cyc[(i - 1) % len(cyc)]) for i, n in enumerate(names)}


def window_bins(xe, lo, hi):
    """Indices of the reducer x bins inside [lo, hi]; exits when lo/hi are not bin edges."""
    if not (np.isclose(xe, lo).any() and np.isclose(xe, hi).any()):
        sys.exit(f"[ERROR] window {lo:g}-{hi:g}: not on the reducer's x/H edges {list(xe)}")
    return np.where((xe[:-1] >= lo - 1e-9) & (xe[1:] <= hi + 1e-9))[0]


def main(argv=None):
    a = parse_args(argv)
    npz = Path(a.npz)
    out = Path(a.out) if a.out else npz.parent
    out.mkdir(parents=True, exist_ok=True)
    d = np.load(npz, allow_pickle=False)
    names = [str(n) for n in d["group_names"]]
    kinds = [str(k) for k in d["kinds"]]
    xe, ze = d["x_edges_h"], d["z_edges"]
    zc = 0.5 * (ze[1:] + ze[:-1])
    pairs, frozen = d["n_pairs"], d["frozen"]
    live = [i for i in range(len(names)) if pairs[i].sum() > 0]      # G1 (SGS off) has no live pairs
    col = colours(names)
    windows = list(zip(a.windows[0::2], a.windows[1::2]))

    fig, axes = plt.subplots(len(windows), 3, figsize=(11, 4.2 * len(windows)), sharey=True, squeeze=False)
    rows = []
    for r, (lo, hi) in enumerate(windows):
        b = window_bins(xe, lo, hi)
        for c, comp in enumerate(COMPONENTS):
            ax = axes[r, c]
            k = kinds.index(comp)
            for gi in live:
                n = pairs[gi][b].sum(axis=0)
                f = frozen[k, gi][b].sum(axis=0)
                ok = (n > 0) & (zc <= a.zmax)
                share = 100 * f[ok] / n[ok]
                ax.plot(share, zc[ok], "-o", ms=2.5, color=col[names[gi]], lw=2.0 if gi == 0 else 1.0,
                        label=names[gi])
                rows += [{"group": names[gi], "x_H_lo": lo, "x_H_hi": hi, "component": comp, "z": z,
                          "pairs": int(nn), "frozen_percent": s} for z, nn, s in zip(zc[ok], n[ok], share)]
            ax.axhline(64.0, color="0.5", ls=":", lw=0.8)
            ax.set_xlim(left=0)
            ax.grid(alpha=0.3)
            if r == 0:
                ax.set_title(f"{comp}_sgs", fontsize=10)
            if r == len(windows) - 1:
                ax.set_xlabel("% of particles with unchanged SGS velocity over 0.8 s")
        axes[r, 0].set_ylabel(f"height z [m], x/H {lo:g}-{hi:g}\n(dotted: roof)")
    axes[0, -1].legend(fontsize=7)
    fig.suptitle("frozen SGS velocity: every update in 0.8 s (100 steps) rejected", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "sgs_freeze_profile.png", dpi=150)
    plt.close(fig)
    with open(out / "sgs_freeze_profile.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["group", "x_H_lo", "x_H_hi", "component", "z", "pairs", "frozen_percent"])
        w.writeheader()
        w.writerows(rows)

    k = kinds.index(a.component)
    val = [100 * frozen[k, gi].sum() / pairs[gi].sum() for gi in live]
    fig, ax = plt.subplots(figsize=(max(4.5, 1.2 + 0.9 * len(live)), 4.2))
    ax.bar(range(len(live)), val, color=[col[names[gi]] for gi in live])
    for i, v in enumerate(val):
        ax.text(i, v, f"{v:.2g}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(live)))
    ax.set_xticklabels([names[gi] for gi in live], rotation=35, ha="right", fontsize=8)
    ax.set_ylabel(f"% of particles with unchanged {a.component}_sgs over 0.8 s")
    ax.set_title("frozen SGS velocity, all reducer bins (x/H -1 to 12, z < 192 m by default)", fontsize=9)
    ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    fig.savefig(out / "sgs_freeze_share.png", dpi=150)
    plt.close(fig)
    print(f"[SUCCESS] -> {out}")


if __name__ == "__main__":
    main()
