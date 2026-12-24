"""
LSM group sweep: distribution of the stored SGS velocity per group, reduced from the raw particle binaries.

Runs where the binaries are (TSUBAME); needs only Python 3.9 and numpy:
  cd lbm-data-postprocessing
  python3 -m scripts.reduce_sgs_velocity --bin-dir <..._particle_aij_caseh_640x352x192_sgs> \
      --groups <LBM-city>/cases/aij_caseh_640x352x192_sgs/particle_position/lsm_groups.txt \
      --out <folder>/sgs_velocity
Then copy --out to the PC and run scripts/plot_sgs_velocity.py on it.

Purpose (professor, 2026-12-24): the SGS model is right if the SGS velocity stays Gaussian over time; the velocity
  limiter is artificial and should touch as few particles as possible (~0.1 % instead of the ~1 % of the present
  2 sqrt(e) = 2.449 sigma limit). The solver does not save e at the particle, so sigma = sqrt(2e/3) of a particle
  is unknown here. This script estimates it from the data: the rms of the stored SGS velocity of the same group
  in a small cell (default 8 m x 16 m x 4 m in x, y, z) over the whole window, and standardises every particle
  with its cell: xi = (u_s - cell mean) / cell rms, per component.

What it measures, per group and region and component (u, v, w):
  - the histogram of xi (-8 to 8, bins of 0.1), against the standard Gaussian;
  - skewness and kurtosis of xi (Gaussian: 0 and 3);
  - the share of particles with |xi| > k, k = 2, 2.449, 3, 3.29, 4, 5 (Gaussian: 4.6 %, 1.4 %, 0.27 %, 0.10 %,
    0.006 %, 6e-5 %);
  - the share of particles whose three SGS components are exactly 0 (G1 = SGS off; others: not yet updated);
    they are left out of the statistics above.
Why: the shape answers "Gaussian or not"; the tail shares are what a cap at k sigma would touch. Groups G3/G5 clip
  only at 4 sigma, so their share beyond 2.449, 3 and 3.29 is close to what the limiter at that level would hit;
  G0 (reject at 2.449 sigma) and G7 (clip at 2.449 sigma) should show their cut-off.
Limits (state them with the numbers): sigma still varies inside a cell and in time, and a mix of Gaussians of
  different sigma has heavier tails (kurtosis > 3) than each of them; smaller cells reduce this but hold fewer
  particles (cells with fewer than --min-count particles are left out and counted). The stored velocity is a
  sample at the output times, not every step; for a steady process the share of time beyond k sigma is the same.
  The exact per-step limiter count needs a counter in the solver (proposed, not built).
  The solver limits each component on its own (Random_SGS_Velocity_Energy is called once per u, v, w), so
  the shares are per component; the share of particles with any component beyond k is up to 3 times larger.
  A capped group's cell rms is below its sigma (the tails are cut), so its cut-off shows a little above k in
  xi (a Gaussian clipped at 2.449 sigma has rms 0.99 sigma: the pile-up sits near xi = 2.48).
Reference: standard normal distribution (the LSM draws Gaussian increments; Thomson 1987 [U] well-mixed condition
  for Gaussian turbulence). No published value for this flow.
Units: xi is dimensionless (per cell); cell rms in m/s. Sample: outputs --first to --last every --stride, particles
  in the box --x-range/--y-range/--z-range (m); halves = first and second half of the outputs (noise estimate).

Writes into --out: sgs_velocity.npz (all accumulators + settings) and sgs_velocity_summary.csv.
"""
import argparse
import csv
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from data_loaders.particle_bin import find_ranks, load_step   # noqa: E402
from physics_core.lsm_groups import group_of_id, read_lsm_groups   # noqa: E402

K_LIST = (2.0, 2.449, 3.0, 3.29, 4.0, 5.0)
XI_EDGES = np.round(np.arange(-8.0, 8.0001, 0.1), 6)
COMPONENTS = ("u", "v", "w")
H_DEFAULT, X_WALL_DEFAULT, Y_CENTRE_DEFAULT = 64.0, 544.0, 352.0
# name: x/H lo, hi (from the leeward wall), z/H lo, hi; y = the whole --y-range
DEFAULT_REGIONS = (
    "wall_layer:0:3:0:0.0625",     # lowest 4 m behind the building (AIJ ground plane)
    "wake_low:0:1.5:0.0625:0.5",   # recirculation zone above the wall layer
    "roof_layer:0:3:0.75:1.25",    # shear layer from the roof edge
    "far_wake:1.5:5:0.0625:1",     # downstream, below roof height
    "box:-1:5:0:2",                # everything in the default box
)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bin-dir", required=True, help="folder with index<r>-<n>.bin, position<r>-<n>.bin, uvw_sgs<r>-<n>.bin")
    p.add_argument("--groups", required=True, help="lsm_groups.txt of the case (particle_position/)")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--first", type=int, default=1500, help="first output (default 1500)")
    p.add_argument("--last", type=int, default=3000, help="last output, included (default 3000)")
    p.add_argument("--stride", type=int, default=5, help="read every this many outputs (default 5 = 4 s)")
    p.add_argument("--H", type=float, default=H_DEFAULT, help="building height [m] (default 64)")
    p.add_argument("--x-wall", type=float, default=X_WALL_DEFAULT, help="leeward wall x [m], x/H = 0 (default 544)")
    p.add_argument("--x-range", type=float, nargs=2, default=None, help="box x [m] (default x_wall - H to x_wall + 5H)")
    p.add_argument("--y-range", type=float, nargs=2, default=None, help="box y [m] (default y centre 352 +- 48)")
    p.add_argument("--z-range", type=float, nargs=2, default=None, help="box z [m] (default 0 to 2H)")
    p.add_argument("--cell", type=float, nargs=3, default=(8.0, 16.0, 4.0), help="cell dx dy dz [m] (default 8 16 4)")
    p.add_argument("--min-count", type=int, default=200, help="cells with fewer particles of a group are skipped")
    p.add_argument("--region", action="append", default=None,
                   help="name:xH_lo:xH_hi:zH_lo:zH_hi (repeat; replaces the default regions)")
    a = p.parse_args(argv)
    a.x_range = a.x_range or (a.x_wall - a.H, a.x_wall + 5.0 * a.H)
    a.y_range = a.y_range or (Y_CENTRE_DEFAULT - 48.0, Y_CENTRE_DEFAULT + 48.0)
    a.z_range = a.z_range or (0.0, 2.0 * a.H)
    return a


def parse_regions(specs):
    out = []
    for s in specs:
        p = s.split(":")
        if len(p) != 5:
            sys.exit(f"[ERROR] region '{s}': give name:xH_lo:xH_hi:zH_lo:zH_hi")
        out.append((p[0], *[float(v) for v in p[1:]]))
    return out


class Grid:
    """Cells of the box; cell index of positions (-1 outside the box)."""

    def __init__(self, x_range, y_range, z_range, cell):
        self.lo = np.array([x_range[0], y_range[0], z_range[0]], dtype=float)
        hi = np.array([x_range[1], y_range[1], z_range[1]], dtype=float)
        self.d = np.asarray(cell, dtype=float)
        self.n = np.maximum(np.ceil((hi - self.lo) / self.d - 1e-9).astype(int), 1)
        self.size = int(np.prod(self.n))

    def index(self, pos):
        ijk = np.floor((pos - self.lo) / self.d).astype(np.int64)
        inside = np.all((ijk >= 0) & (ijk < self.n), axis=1)
        flat = ijk[:, 0] + self.n[0] * (ijk[:, 1] + self.n[1] * ijk[:, 2])
        return np.where(inside, flat, -1)


def read_output(bin_dir, n, groups, id_div, grid):
    """(group, cell, pos, sgs) of the particles of one output inside the box and in a group; None if missing."""
    ranks = find_ranks(bin_dir, n)
    if not ranks:
        return None
    d = load_step(bin_dir, n, fields=("index", "position", "uvw_sgs"), ranks=ranks)
    g = group_of_id(d["index"], groups, id_div)
    pos = d["position"].astype(np.float64)
    cell = grid.index(pos)
    keep = (g >= 0) & (cell >= 0)
    return g[keep], cell[keep], pos[keep], d["uvw_sgs"][keep].astype(np.float64)


def gaussian_tail(k):
    """P(|X| > k) for a standard normal X."""
    return math.erfc(k / math.sqrt(2.0))


def main(argv=None):
    a = parse_args(argv)
    id_div, groups = read_lsm_groups(a.groups)
    regions = parse_regions(a.region or DEFAULT_REGIONS)
    grid = Grid(a.x_range, a.y_range, a.z_range, a.cell)
    ng, nc, nr, nb = len(groups), grid.size, len(regions), len(XI_EDGES) - 1
    outputs = list(range(a.first, a.last + 1, a.stride))
    mid = outputs[len(outputs) // 2] if outputs else a.first
    os.makedirs(a.out, exist_ok=True)
    print(f"{ng} groups, {nc} cells ({' x '.join(str(v) for v in grid.n)}), {nr} regions, {len(outputs)} outputs",
          flush=True)

    # pass 1: per group and cell, n, sum and sum of squares of u_s (non-zero particles only)
    c_n = np.zeros((ng, nc))
    c_s1 = np.zeros((ng, nc, 3))
    c_s2 = np.zeros((ng, nc, 3))
    t0, used = time.time(), []
    for n in outputs:
        r = read_output(a.bin_dir, n, groups, id_div, grid)
        if r is None:
            print(f"[WARNING] output {n}: no index*-{n}.bin, skipped")
            continue
        g, cell, _, u = r
        nz = np.any(u != 0.0, axis=1)
        key = g[nz] * nc + cell[nz]
        c_n += np.bincount(key, minlength=ng * nc).reshape(ng, nc)
        for i in range(3):
            c_s1[:, :, i] += np.bincount(key, weights=u[nz, i], minlength=ng * nc).reshape(ng, nc)
            c_s2[:, :, i] += np.bincount(key, weights=u[nz, i] ** 2, minlength=ng * nc).reshape(ng, nc)
        used.append(n)
        if len(used) % 50 == 1:
            print(f"pass 1, output {n}: {g.size} particles in the box, {time.time() - t0:.0f} s", flush=True)
    if not used:
        sys.exit(f"[ERROR] no output between {a.first} and {a.last} in {a.bin_dir}")
    with np.errstate(invalid="ignore", divide="ignore"):
        c_mean = c_s1 / c_n[:, :, None]
        c_rms = np.sqrt(np.maximum(c_s2 / c_n[:, :, None] - c_mean ** 2, 0.0))
    c_ok = (c_n >= a.min_count)[:, :, None] & (c_rms > 0.0)

    # pass 2: standardised xi per group, region, component and half
    hist = np.zeros((2, ng, nr, 3, nb))
    out_of_range = np.zeros((2, ng, nr, 3))
    mom = np.zeros((2, ng, nr, 3, 5))          # count, sum xi, xi^2, xi^3, xi^4
    tail = np.zeros((2, ng, nr, 3, len(K_LIST)))
    n_zero = np.zeros((2, ng, nr))
    n_all = np.zeros((2, ng, nr))
    n_skipped = np.zeros((2, ng, nr, 3))       # in a cell with too few particles
    t0 = time.time()
    for j, n in enumerate(used):
        g, cell, pos, u = read_output(a.bin_dir, n, groups, id_div, grid)
        h = 0 if n < mid else 1
        xh = (pos[:, 0] - a.x_wall) / a.H
        zh = pos[:, 2] / a.H
        zero = ~np.any(u != 0.0, axis=1)
        for ri, (_, x0, x1, z0, z1) in enumerate(regions):
            inr = (xh >= x0) & (xh < x1) & (zh >= z0) & (zh < z1)
            n_all[h, :, ri] += np.bincount(g[inr], minlength=ng)
            n_zero[h, :, ri] += np.bincount(g[inr & zero], minlength=ng)
            sel = inr & ~zero
            gs, cs = g[sel], cell[sel]
            for i in range(3):
                ok = c_ok[gs, cs, i]
                n_skipped[h, :, ri, i] += np.bincount(gs[~ok], minlength=ng)
                gi = gs[ok]
                xi = (u[sel][ok, i] - c_mean[gi, cs[ok], i]) / c_rms[gi, cs[ok], i]
                b = np.digitize(xi, XI_EDGES) - 1
                inb = (b >= 0) & (b < nb)
                hist[h, :, ri, i, :] += np.bincount(gi[inb] * nb + b[inb], minlength=ng * nb).reshape(ng, nb)
                out_of_range[h, :, ri, i] += np.bincount(gi[~inb], minlength=ng)
                for p in range(5):
                    mom[h, :, ri, i, p] += np.bincount(gi, weights=xi ** p, minlength=ng)
                for q, k in enumerate(K_LIST):
                    tail[h, :, ri, i, q] += np.bincount(gi[np.abs(xi) > k], minlength=ng)
        if j % 50 == 0:
            print(f"pass 2, output {n}: {time.time() - t0:.0f} s", flush=True)

    names = np.array([g["name"] for g in groups])
    meta = {k: (list(v) if isinstance(v, (tuple, list)) else v) for k, v in vars(a).items()}
    meta.update({"outputs_read": len(used), "first_read": used[0], "last_read": used[-1], "half_split_output": mid,
                 "grid_n": grid.n.tolist(), "id_div": id_div, "groups": groups})
    np.savez_compressed(
        os.path.join(a.out, "sgs_velocity.npz"), meta=json.dumps(meta), group_names=names,
        region_names=np.array([r[0] for r in regions]), regions=np.array([r[1:] for r in regions]),
        k_list=np.array(K_LIST), xi_edges=XI_EDGES, hist=hist, out_of_range=out_of_range, moments=mom,
        tail=tail, n_zero=n_zero, n_all=n_all, n_skipped=n_skipped,
        cell_n=c_n, cell_mean=c_mean, cell_rms=c_rms, grid_lo=grid.lo, grid_d=grid.d, grid_n=grid.n,
    )
    write_summary(os.path.join(a.out, "sgs_velocity_summary.csv"), names, regions, mom, tail, n_zero, n_all,
                  n_skipped)
    print(f"[SUCCESS] {len(used)} outputs -> {a.out}")


def summary_rows(names, regions, mom, tail, n_zero, n_all, n_skipped):
    """One row per group, region, component: moments and tail shares of xi (both halves and each half)."""
    rows = []
    for gi, gname in enumerate(names):
        for ri, reg in enumerate(regions):
            for i, c in enumerate(COMPONENTS):
                row = {"group": gname, "region": reg[0], "component": c}
                for tag, sl in (("", slice(None)), ("_h1", slice(0, 1)), ("_h2", slice(1, 2))):
                    m = mom[sl, gi, ri, i, :].sum(axis=0)
                    cnt = m[0]
                    row[f"n{tag}"] = int(cnt)
                    if tag == "":
                        na = n_all[:, gi, ri].sum()
                        row["zero_share"] = n_zero[:, gi, ri].sum() / na if na else np.nan
                        row["skipped_share"] = n_skipped[:, gi, ri, i].sum() / na if na else np.nan
                    if cnt > 0:
                        mu = m[1] / cnt
                        var = m[2] / cnt - mu ** 2
                        m3 = m[3] / cnt - 3 * mu * m[2] / cnt + 2 * mu ** 3
                        m4 = m[4] / cnt - 4 * mu * m[3] / cnt + 6 * mu ** 2 * m[2] / cnt - 3 * mu ** 4
                        row[f"skew{tag}"] = m3 / var ** 1.5 if var > 0 else np.nan
                        row[f"kurt{tag}"] = m4 / var ** 2 if var > 0 else np.nan
                    else:
                        row[f"skew{tag}"] = row[f"kurt{tag}"] = np.nan
                    for q, k in enumerate(K_LIST):
                        t = tail[sl, gi, ri, i, q].sum()
                        row[f"beyond_{k:g}{tag}"] = t / cnt if cnt > 0 else np.nan
                rows.append(row)
    return rows


def write_summary(path, names, regions, mom, tail, n_zero, n_all, n_skipped):
    rows = summary_rows(names, regions, mom, tail, n_zero, n_all, n_skipped)
    ref = {"group": "gaussian", "region": "", "component": "", "skew": 0.0, "kurt": 3.0}
    ref.update({f"beyond_{k:g}": gaussian_tail(k) for k in K_LIST})
    rows.append(ref)
    fields = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


if __name__ == "__main__":
    main()
