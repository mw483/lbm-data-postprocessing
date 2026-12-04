"""
Reduce the raw particle binaries of a gravity run (LBM-city flg_gravity = 1) to per-size-bin statistics.

Purpose: compare the size bins (tracer, PM2.5, PM10, ...) of one run. The C++ basic post-processing and
reduce_particle_bins.py add all bins together, so they cannot show a gravity effect.

Runs where the binaries are (TSUBAME interactive node, or the PC through rclone); needs Python 3.9 and numpy:
  cd lbm-data-postprocessing
  python3 scripts/reduce_size_bins.py --bin-dir <..._particle_flat_128x128x128_gravity> \
      --bins <LBM-city>/cases/flat_128x128x128_gravity/particle_position/particle_bins.txt \
      --out <folder>/size_bins_reduced
Defaults fit flat_128x128x128_gravity (release from output 1125, 256 m box, outputs 1250-1800).
Writes <out>/size_bins.npz (physics_core/size_bin_stats.py accumulators + bin table + settings), a few MB.
With deposit<rank>-<n>.bin files in --bin-dir (LBM-city flg_ground = 1 or 2) it also counts the deposits per bin,
per output, along x and against age at deposition.
Then on the PC: python scripts/plot_size_bins.py --reduced <out>/size_bins.npz --out <figure folder>
With --split-height <case>/particle_position/particle_position.txt every bin is split by the release height of its
sources (particle IDs give the source), e.g. PM2.5@z8 and PM2.5@z12; all plot scripts take the result unchanged.
"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from data_loaders.particle_bin import find_ranks, load_step  # noqa: E402
from physics_core.size_bin_stats import (  # noqa: E402
    add_deposits, add_output, bin_lookup, bin_of, new_acc, new_deposit_acc, read_bins_file, read_deposits,
    split_by_source_height,
)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bin-dir", required=True, help="folder with index<r>-<n>.bin, position<r>-<n>.bin")
    p.add_argument("--bins", required=True, help="particle_position/particle_bins.txt of the case")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--first", type=int, default=1250,
                   help="first output read (default 1250 = 100 s after the first release, steady plume)")
    p.add_argument("--last", type=int, default=1800, help="last output, included (default 1800)")
    p.add_argument("--stride", type=int, default=1, help="read every this many outputs (default 1)")
    p.add_argument("--release-start", type=int, default=1125, help="output of the first release (default 1125)")
    p.add_argument("--dt-output", type=float, default=0.8, help="seconds per output (default 0.8)")
    p.add_argument("--max-age", type=int, default=200, help="age bins in outputs (default 200 = 160 s)")
    p.add_argument("--lx", type=float, default=256.0, help="domain length in x [m] (default 256)")
    p.add_argument("--lz", type=float, default=256.0, help="domain height [m] (default 256)")
    p.add_argument("--dx-x", type=float, default=8.0, help="x bin of the concentration map [m] (default 8)")
    p.add_argument("--dz", type=float, default=1.0, help="z bin of the concentration map [m] (default 1)")
    p.add_argument("--z-ground", type=float, default=2.0,
                   help="near-ground layer for the time series [m] (default 2 = dx, the deposition layer)")
    p.add_argument("--steps-per-output", type=int, default=100, help="LBM steps per output (pout, default 100)")
    p.add_argument("--split-height", default=None, metavar="PARTICLE_POSITION_TXT",
                   help="split every bin by the release height of its sources, read from this "
                        "particle_position.txt (bins become e.g. PM2.5@z8, PM2.5@z12)")
    return p.parse_args()


def main():
    a = parse_args()
    os.makedirs(a.out, exist_ok=True)
    id_div, rows = read_bins_file(a.bins)
    lut = bin_lookup(rows)
    if a.split_height:
        rows, lut = split_by_source_height(rows, a.split_height)
        print("split by release height: %s" % ", ".join(r["name"] for r in rows))
    outputs = [n for n in range(a.first, a.last + 1, a.stride) if find_ranks(a.bin_dir, n)]
    if not outputs:
        sys.exit("[ERROR] no index*-<n>.bin between %d and %d in %s" % (a.first, a.last, a.bin_dir))
    missing = len(range(a.first, a.last + 1, a.stride)) - len(outputs)
    if missing:
        print("[WARNING] %d outputs missing, skipped" % missing)
    acc = new_acc(len(rows), a.max_age, np.arange(0.0, a.lx + a.dx_x, a.dx_x), np.arange(0.0, a.lz + a.dz, a.dz),
                  len(outputs))
    dep_files = sorted(glob.glob(os.path.join(a.bin_dir, "deposit*-*.bin")))
    dep = new_deposit_acc(len(rows), len(outputs), acc["x_edges"], a.max_age) if dep_files else None
    if dep is not None:
        print("deposit files found (flg_ground = 1, 2): %d" % len(dep_files))
    t0 = time.time()
    for i, n in enumerate(outputs):
        d = load_step(a.bin_dir, n, fields=("index", "position"))
        ids, pos = d["index"].astype(np.int64), d["position"].astype(np.float64)
        b = bin_of(ids, lut, id_div)
        age = n - (a.release_start + (ids % id_div - 1))
        add_output(acc, i, n, b, age, pos[:, 0], pos[:, 2], a.z_ground)
        if dep is not None:      # deposits since the previous read output (stride outputs), all ranks
            parts = [read_deposits(p) for m in range(n - a.stride + 1, n + 1)
                     for p in glob.glob(os.path.join(a.bin_dir, "deposit*-%d.bin" % m))]
            if parts:
                r = np.concatenate(parts)
                rid = r["id"].astype(np.int64)
                dage = r["step"] // a.steps_per_output - (a.release_start + (rid % id_div - 1))
                add_deposits(dep, i, bin_of(rid, lut, id_div), r["x"].astype(np.float64), dage, acc["x_edges"])
        if i % 50 == 0:
            print("output %d: %d particles, %.0f s" % (n, ids.size, time.time() - t0), flush=True)
    meta = dict(vars(a), id_div=id_div, n_outputs_read=len(outputs), deposits=dep is not None)
    if dep is not None:
        acc.update(dep)
    np.savez_compressed(os.path.join(a.out, "size_bins.npz"), bins_json=json.dumps(rows), meta_json=json.dumps(meta),
                        **{k: v for k, v in acc.items() if isinstance(v, np.ndarray)})
    print("wrote %s (%d outputs, %.0f s)" % (os.path.join(a.out, "size_bins.npz"), len(outputs), time.time() - t0))


if __name__ == "__main__":
    main()
