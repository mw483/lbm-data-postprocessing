"""
Reader for the binary slice files of LBM-city (Output/<kind>_<var><step>_<rank>.bin, kinds xy, xy_ag, xz, yz,
xz_yav and the *_ins_* instantaneous ones), the format of LBM-city src/sliceOutput.h (professor's main, 2026-10):

    LBMCITY_SLICE 1
    variable = um ... time = <s> ... offset_xyz = ox oy oz ... dx = 2 ... axes = z y x ...
    shape = nslice n0 n1 ... first = <centre of the first cell along n0, n1 [m]> ... slice_cell = ... slice_pos = ...
    END
    float32 little-endian (nslice, n0, n1), C order

One file holds every slice of one variable on one rank; averaged files are time means over one window.
Same logic as LBM-city postprocess/read_slice.py (read, join), with numpy only and cell-centre coordinates.
"""
import re
from pathlib import Path

import numpy as np

_FILE = re.compile(r"^(?P<prefix>.+?)(?P<step>\d{8})_(?P<rank>\d{4})\.bin$")


def read_slice(path):
    """(meta dict of strings, float32 array (nslice, n0, n1)) of one file."""
    raw = Path(path).read_bytes()
    end = raw.index(b"\nEND\n") + len(b"\nEND\n")
    lines = raw[:end].decode().splitlines()
    if lines[0] != "LBMCITY_SLICE 1":
        raise ValueError(f"[ERROR] {path}: not an LBM-city slice file ({lines[0]!r})")
    meta = {}
    for line in lines[1:-1]:
        key, value = line.split("=", 1)
        meta[key.strip()] = value.split("#", 1)[0].strip()
    ns, n0, n1 = (int(n) for n in meta["shape"].split())
    data = np.frombuffer(raw, dtype="<f4", offset=end)
    if data.size != ns * n0 * n1:
        raise ValueError(f"[ERROR] {path}: {data.size} values, header says {ns} x {n0} x {n1}")
    return meta, data.reshape(ns, n0, n1)


def _ints(meta, key):
    return [int(v) for v in meta[key].split()]


def list_slice_steps(folder, prefix):
    """Sorted steps of the files <prefix><step>_<rank>.bin, e.g. prefix 'xz_um'."""
    steps = set()
    for p in Path(folder).glob(f"{prefix}*.bin"):
        m = _FILE.match(p.name)
        if m and m["prefix"] == prefix:
            steps.add(int(m["step"]))
    return sorted(steps)


def join_slices(folder, prefix, step):
    """Every rank of one variable and step on the global grid of the slice plane.

    Returns {"pos": slice positions [m] (sorted), "cell": slice cells, "axes": (slice, slow, fast),
    "c0", "c1": cell-centre coordinates [m] along the slow and the fast axis, "data": array
    (nslice, n0, n1) with NaN where no rank wrote, "time": [s], "window": [s] or None}.
    """
    files = sorted(Path(folder).glob(f"{prefix}{int(step):08d}_[0-9][0-9][0-9][0-9].bin"))
    if not files:
        raise FileNotFoundError(f"[ERROR] no files {prefix}{int(step):08d}_*.bin in {folder}")
    parts = [read_slice(p) for p in files]
    meta0 = parts[0][0]
    axes = meta0["axes"].split()
    dx = float(meta0["dx"])

    def off(meta, axis):
        return _ints(meta, "offset_xyz")["xyz".index(axis)]

    n0 = max(off(m, axes[1]) + d.shape[1] for m, d in parts)
    n1 = max(off(m, axes[2]) + d.shape[2] for m, d in parts)
    cells = sorted({c for m, _ in parts for c in _ints(m, "slice_cell")})
    pos = {}
    out = np.full((len(cells), n0, n1), np.nan, dtype=np.float32)
    for meta, data in parts:
        o0, o1 = off(meta, axes[1]), off(meta, axes[2])
        mpos = [float(v) for v in meta["slice_pos"].split()]
        for s, cell in enumerate(_ints(meta, "slice_cell")):
            pos[cell] = mpos[s]
            block = out[cells.index(cell), o0:o0 + data.shape[1], o1:o1 + data.shape[2]]
            np.copyto(block, data[s], where=~np.isnan(data[s]))
    first0, first1 = (float(v) for v in meta0["first"].split())
    c0 = first0 - off(meta0, axes[1]) * dx + dx * np.arange(n0)
    c1 = first1 - off(meta0, axes[2]) * dx + dx * np.arange(n1)
    return {"pos": np.array([pos[c] for c in cells]), "cell": cells, "axes": tuple(axes), "c0": c0, "c1": c1,
            "data": out, "time": float(meta0["time"]), "window": float(meta0["window"]) if "window" in meta0 else None}


def period_mean_slices(folder, kind, variables, t_start, t_end):
    """Mean of averaged slices over the windows that end in (t_start, t_end] [s].

    kind 'xy', 'xz' or 'yz'; variables e.g. ['um', 'uu']. Equal-length window means average to the period mean
    of the raw moments (take central moments afterwards). Returns the join_slices dict of the first variable
    with "data" replaced by {variable: array}, plus "times" (the window end times used).
    """
    steps = list_slice_steps(folder, f"{kind}_{variables[0]}")
    acc, used, base = {v: None for v in variables}, [], None
    for step in steps:
        first = join_slices(folder, f"{kind}_{variables[0]}", step)
        if not (t_start + 1e-6 < first["time"] <= t_end + 1e-3):
            continue
        base = base or first
        used.append(first["time"])
        for v in variables:
            d = first["data"] if v == variables[0] else join_slices(folder, f"{kind}_{v}", step)["data"]
            acc[v] = d.astype(np.float64) if acc[v] is None else acc[v] + d
    if not used:
        raise FileNotFoundError(f"[ERROR] no {kind}_{variables[0]} window in {folder} ends in ({t_start}, {t_end}] s")
    out = dict(base)
    out["data"] = {v: a / len(used) for v, a in acc.items()}
    out["times"] = used
    return out
