"""
LSM group sweep: share of particles whose SGS velocity did not change at all between two outputs ("frozen").

Runs where the binaries are (TSUBAME); needs only Python 3.9 and numpy:
  cd lbm-data-postprocessing
  python3 -m scripts.reduce_sgs_freeze --bin-dir <..._particle_aij_caseh_640x352x192_sgs> \
      --groups <LBM-city>/cases/aij_caseh_640x352x192_sgs/particle_position/lsm_groups.txt \
      --out <folder>/sgs_freeze
Then copy --out to the PC and run scripts/plot_sgs_freeze.py on it.

What it measures: for pairs of consecutive outputs n and n+1 (0.8 s = 100 solver steps apart), the particles
  present at both (matched by ID) whose stored SGS velocity component is bit-for-bit the same at both times,
  per group, x bin and height bin (position at output n), per component and for all three at once.
Why: the solver adds a Gaussian random kick to every SGS component at every step, so after 100 steps an
  unchanged value means that every one of those 100 updates was rejected (the present limiter, cap 0: an update
  beyond 2 sqrt(e) is thrown away with its decay term). Clipping (cap 1) does not give equal values, because the
  clip limit follows e at the particle, which changes as it moves. So the share answers directly, with no
  normalisation, whether SGS velocities get stuck ("frozen velocity", professor's review 2026-12-16, item 3).
  Exception: Random_SGS_Velocity_Energy returns a zero increment wherever the interpolated e is exactly 0
  (under any limiter); in the fluid that needs all eight surrounding cells at e = 0 (e.g. the never-filled halo
  at the upper domain faces), so it should be rare here, but it is not separated in the count. A wall or ground
  reflection flips a velocity sign, so a frozen particle that reflects is not counted (undercount).
  Expected if the freeze explains the large SGS rms of G0/G4: a large share for G0/G4, about 0 for the others.
Reference: none (a code check); a correct scheme should give 0. Particles whose three SGS components are 0 at
  both outputs (G1 = SGS off) are left out and counted separately.
Units and sample: share of particle pairs (fraction); outputs --first to --last, a pair every --stride outputs;
  bins: x/H from the leeward wall (--x-edges-h), height (--dz up to --zmax); all y.

Writes into --out: sgs_freeze.npz (counts) and sgs_freeze_summary.csv (share per group, whole domain).
"""
import argparse
import csv
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from data_loaders.particle_bin import find_ranks, load_step   # noqa: E402
from physics_core.lsm_groups import group_of_id, read_lsm_groups   # noqa: E402

KINDS = ("u", "v", "w", "all")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bin-dir", required=True, help="folder with index<r>-<n>.bin, position<r>-<n>.bin, uvw_sgs<r>-<n>.bin")
    p.add_argument("--groups", required=True, help="lsm_groups.txt of the case (particle_position/)")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--first", type=int, default=1500, help="first output of a pair (default 1500)")
    p.add_argument("--last", type=int, default=2999, help="last first-output of a pair (default 2999)")
    p.add_argument("--stride", type=int, default=10, help="a pair every this many outputs (default 10)")
    p.add_argument("--H", type=float, default=64.0, help="building height [m] (default 64)")
    p.add_argument("--x-wall", type=float, default=544.0, help="leeward wall x [m], x/H = 0 (default 544)")
    p.add_argument("--x-edges-h", type=float, nargs="+", default=(-1.0, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 12.0),
                   help="x/H bin edges (default -1 0 0.5 1 1.5 2 3 5 12)")
    p.add_argument("--dz", type=float, default=4.0, help="height bin [m] (default 4)")
    p.add_argument("--zmax", type=float, default=192.0, help="top of the height bins [m] (default 192)")
    return p.parse_args(argv)


def read(bin_dir, n):
    ranks = find_ranks(bin_dir, n)
    if not ranks:
        return None
    return load_step(bin_dir, n, fields=("index", "position", "uvw_sgs"), ranks=ranks)


def match(a, b):
    """Indices (ia, ib) of the IDs present at both outputs."""
    _, ia, ib = np.intersect1d(a["index"], b["index"], assume_unique=False, return_indices=True)
    return ia, ib


def main(argv=None):
    a = parse_args(argv)
    id_div, groups = read_lsm_groups(a.groups)
    ng = len(groups)
    xe = np.asarray(a.x_edges_h, dtype=float)
    ze = np.arange(0.0, a.zmax + 1e-9, a.dz)
    nx, nz = len(xe) - 1, len(ze) - 1
    shape = (ng, nx, nz)
    n_pairs = np.zeros(shape)
    n_zero = np.zeros(shape)
    frozen = np.zeros((len(KINDS),) + shape)
    os.makedirs(a.out, exist_ok=True)
    used, t0 = [], time.time()
    for n in range(a.first, a.last + 1, a.stride):
        d0, d1 = read(a.bin_dir, n), read(a.bin_dir, n + 1)
        if d0 is None or d1 is None:
            print(f"[WARNING] outputs {n}/{n + 1}: missing files, skipped")
            continue
        i0, i1 = match(d0, d1)
        g = group_of_id(d0["index"][i0], groups, id_div)
        pos = d0["position"][i0].astype(np.float64)
        bx = np.digitize((pos[:, 0] - a.x_wall) / a.H, xe) - 1
        bz = np.digitize(pos[:, 2], ze) - 1
        ok = (g >= 0) & (bx >= 0) & (bx < nx) & (bz >= 0) & (bz < nz)
        u0, u1 = d0["uvw_sgs"][i0][ok], d1["uvw_sgs"][i1][ok]
        key = (g[ok] * nx + bx[ok]) * nz + bz[ok]
        size = ng * nx * nz
        zero = np.all(u0 == 0.0, axis=1) & np.all(u1 == 0.0, axis=1)
        n_zero += np.bincount(key[zero], minlength=size).reshape(shape)
        live = ~zero
        n_pairs += np.bincount(key[live], minlength=size).reshape(shape)
        same = (u0 == u1)[live]
        for k in range(3):
            frozen[k] += np.bincount(key[live][same[:, k]], minlength=size).reshape(shape)
        frozen[3] += np.bincount(key[live][np.all(same, axis=1)], minlength=size).reshape(shape)
        used.append(n)
        if len(used) % 20 == 1:
            print(f"pair {n}/{n + 1}: {i0.size} matched particles, {time.time() - t0:.0f} s", flush=True)
    if not used:
        sys.exit(f"[ERROR] no output pairs between {a.first} and {a.last} in {a.bin_dir}")
    names = np.array([g["name"] for g in groups])
    meta = {k: (list(v) if isinstance(v, (tuple, list)) else v) for k, v in vars(a).items()}
    meta.update({"pairs_read": len(used), "first_pair": used[0], "last_pair": used[-1], "groups": groups})
    np.savez_compressed(os.path.join(a.out, "sgs_freeze.npz"), meta=json.dumps(meta), group_names=names,
                        kinds=np.array(KINDS), x_edges_h=xe, z_edges=ze, n_pairs=n_pairs, n_zero=n_zero,
                        frozen=frozen)
    with open(os.path.join(a.out, "sgs_freeze_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["group", "pairs", "zero_pairs"] + [f"frozen_share_{k}" for k in KINDS])
        for gi, name in enumerate(names):
            tot = n_pairs[gi].sum()
            w.writerow([name, int(tot), int(n_zero[gi].sum())]
                       + [frozen[k, gi].sum() / tot if tot else "" for k in range(len(KINDS))])
    print(f"[SUCCESS] {len(used)} pairs -> {a.out}")


if __name__ == "__main__":
    main()
