"""
Statistics per particle size bin (gravity runs, LBM-city flg_gravity = 1, case.yaml particles.bins).

The case writes the same source set once per bin, so bin i owns a block of source numbers
k = particle ID // 10000 (particle_position/particle_bins.txt gives the blocks and settling speeds).
All bins start at the same places in the same flow, so a difference from the tracer bin is the effect of gravity
plus sampling noise. Every accumulator is numpy-only (it runs on TSUBAME with Python 3.9 + numpy).

Accumulators (all indexed by bin first):
  age:    count, sum z, sum z^2 against particle age [outputs]      -> mean height and spread vs time since release
  xz:     count histogram over x (dx_x) and z (dz)                    -> concentration map, profiles, near-ground
  series: count and near-ground count (z < z_ground) per output read -> block standard errors (noise level)
"""
import numpy as np

ID_BASE = 10000


# column name in the "# k_first k_last ..." header line of particle_bins.txt -> key in the bin dicts
_COLUMN_KEYS = {"k_first": "k_first", "k_last": "k_last", "v_set[m/s]": "v_set", "v_dep[m/s]": "v_dep",
                "d[um]": "d_um", "d_ae[um]": "d_um", "rho_p[kg/m3]": "rho", "tau_p[s]": "tau_p", "Re_p": "re_p",
                "weight_ug": "weight_ug", "name": "name"}
# files written before the column header named every column (2026-11-30 / 2026-12-02 layouts)
_OLD_LAYOUTS = {8: ["k_first", "k_last", "v_set", "d_um", "rho", "tau_p", "re_p", "name"],
                9: ["k_first", "k_last", "v_set", "d_um", "rho", "tau_p", "re_p", "weight_ug", "name"]}


def read_bins_file(path):
    """particle_bins.txt -> (id_div, list of dicts with k_first, k_last, v_set, v_dep, d_um, rho, weight_ug, name).
    Columns are taken from the "# k_first k_last ..." header line (LBM-city tools/lbmcase); older files without
    v_dep are read by their column count. Missing values are nan (v_dep 0)."""
    rows, id_div, n, keys = [], None, None, None
    with open(path) as f:
        for line in f:
            s = line.split()
            if not s:
                continue
            if s[0] == "#" and len(s) > 1 and s[1] == "k_first":
                keys = [_COLUMN_KEYS.get(c, c) for c in s[1:]]
                continue
            if s[0].startswith("#"):
                continue
            if n is None:
                n, id_div = int(s[0]), int(s[1])
                continue
            cols = keys if keys and len(keys) == len(s) else _OLD_LAYOUTS.get(len(s))
            if cols is None:
                raise ValueError("%s: cannot read bin line %r" % (path, line.strip()))
            r = {"v_dep": 0.0, "d_um": float("nan"), "rho": float("nan"), "weight_ug": float("nan")}
            for key, val in zip(cols, s):
                r[key] = val if key == "name" else (int(val) if key in ("k_first", "k_last") else float(val))
            rows.append(r)
    if n is None or len(rows) != n:
        raise ValueError("%s: header says %s bins, found %d" % (path, n, len(rows)))
    return id_div, rows


# deposit<rank>-<output>.bin (LBM-city flg_ground = 1, 2): uint32 byte count, then these records
DEPOSIT_DTYPE = np.dtype([("id", "<i4"), ("x", "<f4"), ("y", "<f4"), ("step", "<i4")])


def read_deposits(path):
    """Records of one deposit file (ID, x, y [m], LBM step), checked against the byte-count header."""
    with open(path, "rb") as f:
        size = int(np.fromfile(f, dtype=np.uint32, count=1)[0])
        rec = np.fromfile(f, dtype=DEPOSIT_DTYPE)
    if rec.nbytes != size:
        raise ValueError("%s: header says %d bytes, file holds %d" % (path, size, rec.nbytes))
    return rec


def new_deposit_acc(n_bins, n_outputs, x_edges, max_age):
    return {"dep_series": np.zeros((n_outputs, n_bins)),
            "dep_x": np.zeros((n_bins, len(x_edges) - 1)),
            "dep_age": np.zeros((n_bins, max_age))}


def add_deposits(acc, i_out, b, x, age, x_edges):
    """Deposits written at one output: bin b, x [m], age at deposition [outputs] (b = -1 ignored)."""
    nb, na = acc["dep_age"].shape
    ok = b >= 0
    acc["dep_series"][i_out] = np.bincount(b[ok], minlength=nb)[:nb]
    h, _, _ = np.histogram2d(b[ok], x[ok], bins=[np.arange(nb + 1) - 0.5, x_edges])
    acc["dep_x"] += h
    a = ok & (age >= 0) & (age < na)
    acc["dep_age"] += np.bincount(b[a] * na + age[a], minlength=nb * na).reshape(nb, na)


def bin_lookup(rows):
    """Array lut[k] = bin index (-1 for sources in no bin), for k = 0 .. max k_last + 1."""
    kmax = max(r["k_last"] for r in rows)
    lut = np.full(kmax + 2, -1, dtype=np.int64)
    for i, r in enumerate(rows):
        lut[r["k_first"]:r["k_last"] + 1] = i
    return lut


def n_sources(row):
    """Sources of a bin: n_sources when the bin was split (split_by_source_height), else k_last - k_first + 1."""
    return int(row.get("n_sources", row["k_last"] - row["k_first"] + 1))


def split_by_source_height(rows, position_file):
    """Split every bin by the release height of its sources (column 3 of particle_position.txt, line k = source k):
    bin "PM2.5" with sources at 8 and 12 m becomes "PM2.5@z8" and "PM2.5@z12". Returns (new rows, lut[k] = new bin
    index); the new rows keep the bin's values plus z_source and n_sources. Bin order: by bin, then by height."""
    z = np.loadtxt(position_file, usecols=2, ndmin=1)
    kmax = max(r["k_last"] for r in rows)
    if z.size < kmax:
        raise ValueError("%s has %d sources, the bins need %d" % (position_file, z.size, kmax))
    lut = np.full(kmax + 2, -1, dtype=np.int64)
    new = []
    for r in rows:
        ks = np.arange(r["k_first"], r["k_last"] + 1)
        zk = np.round(z[ks - 1], 3)
        for h in np.unique(zk):
            row = dict(r, name="%s@z%g" % (r["name"], h), z_source=float(h), n_sources=int((zk == h).sum()))
            lut[ks[zk == h]] = len(new)
            new.append(row)
    return new, lut


def tracer_index(rows, i):
    """Index of the tracer (v_set = 0) bin that bin i is compared with: the tracer of the same release height when
    the bins were split (split_by_source_height), else the first tracer; None if there is no tracer."""
    z = rows[i].get("z_source")
    tr = [j for j, r in enumerate(rows) if r["v_set"] == 0]
    same = [j for j in tr if rows[j].get("z_source") == z]
    return (same or tr or [None])[0]


def ratio_to_tracer(series, rows, n_blocks):
    """Per bin: ratio of its column to the column of its tracer (tracer_index) per time block, then mean and
    standard error over the blocks (as block_ratio_to_first, but split bins use the tracer of their own height)."""
    b = blocks_of(series, n_blocks)
    ref = [tracer_index(rows, i) for i in range(len(rows))]
    out, se = np.full(len(rows), np.nan), np.full(len(rows), np.nan)
    for i, j in enumerate(ref):
        if j is None:
            continue
        with np.errstate(invalid="ignore", divide="ignore"):
            r = b[:, i] / b[:, j]
        out[i], se[i] = r.mean(), r.std(ddof=1) / np.sqrt(n_blocks)
    return out, se


def fall_speed_to_tracer(acc, rows, dt_output, t_fit, min_count=1000):
    """fall_speed of every bin against its own tracer (tracer_index); nan for tracers and bins without one."""
    out, se = np.full(len(rows), np.nan), np.full(len(rows), np.nan)
    for i in range(len(rows)):
        j = tracer_index(rows, i)
        if j is None or j == i:
            continue
        sub = [j, i]
        f, fse = fall_speed(acc["age_count"][sub], acc["age_z"][sub], acc["age_z2"][sub], dt_output, t_fit, min_count)
        out[i], se[i] = f[1], fse[1]
    return out, se


def bin_of(ids, lut, id_div=ID_BASE):
    k = np.asarray(ids, dtype=np.int64) // id_div
    return np.where((k >= 0) & (k < lut.size), lut[np.clip(k, 0, lut.size - 1)], -1)


def new_acc(n_bins, max_age, x_edges, z_edges, n_outputs):
    return {
        "n_bins": n_bins, "x_edges": np.asarray(x_edges, float), "z_edges": np.asarray(z_edges, float),
        "age_count": np.zeros((n_bins, max_age)), "age_z": np.zeros((n_bins, max_age)),
        "age_z2": np.zeros((n_bins, max_age)),
        "xz_count": np.zeros((n_bins, len(x_edges) - 1, len(z_edges) - 1)),
        "series_count": np.zeros((n_outputs, n_bins)), "series_ground": np.zeros((n_outputs, n_bins)),
        "series_output": np.zeros(n_outputs, dtype=np.int64),
    }


def add_output(acc, i_out, output, b, age, x, z, z_ground):
    """One output: bin b, age [outputs], position x, z [m] of every particle (b = -1 or age < 0 ignored)."""
    nb, na = acc["n_bins"], acc["age_count"].shape[1]
    ok = b >= 0
    a = (b >= 0) & (age >= 0) & (age < na)
    flat = b[a] * na + age[a]
    acc["age_count"] += np.bincount(flat, minlength=nb * na).reshape(nb, na)
    acc["age_z"] += np.bincount(flat, weights=z[a], minlength=nb * na).reshape(nb, na)
    acc["age_z2"] += np.bincount(flat, weights=z[a] ** 2, minlength=nb * na).reshape(nb, na)
    h, _ = np.histogramdd(np.column_stack([b[ok], x[ok], z[ok]]),
                          bins=[np.arange(nb + 1) - 0.5, acc["x_edges"], acc["z_edges"]])
    acc["xz_count"] += h
    acc["series_output"][i_out] = output
    acc["series_count"][i_out] = np.bincount(b[ok], minlength=nb)[:nb]
    g = ok & (z < z_ground)
    acc["series_ground"][i_out] = np.bincount(b[g], minlength=nb)[:nb]


def fall_speed(age_count, age_z, age_z2, dt_output, t_fit, min_count=1000):
    """Effective settling speed [m/s] of each bin from the mean-height gap to bin 0 (tracer):
    minus the least-squares slope (through the origin) of mean z(bin) - mean z(tracer) against age over
    0 < age <= t_fit [s]. Before particles reach the ground this equals v_s (still-air expectation).
    Returns (speed, standard error); the error treats the two bins and the ages as independent samples
    (sigma_z / sqrt(n) per age), a rough guide only: the bins share the flow and particles are counted at many
    outputs, which work in opposite directions. nan where fewer than 3 ages have >= min_count in both bins."""
    with np.errstate(invalid="ignore", divide="ignore"):
        m = age_z / age_count
        var_mean = np.maximum(age_z2 / age_count - m ** 2, 0.0) / age_count
    t = np.arange(age_count.shape[1]) * dt_output
    out, se = np.full(age_count.shape[0], np.nan), np.full(age_count.shape[0], np.nan)
    for i in range(age_count.shape[0]):
        ok = (t > 0) & (t <= t_fit) & (age_count[i] >= min_count) & (age_count[0] >= min_count)
        if ok.sum() >= 3:
            g = m[i, ok] - m[0, ok]
            st2 = (t[ok] ** 2).sum()
            out[i] = -(t[ok] * g).sum() / st2
            se[i] = np.sqrt((t[ok] ** 2 * (var_mean[i, ok] + var_mean[0, ok])).sum()) / st2
    return out, se


def age_profile(acc):
    """(count, mean z, std z) per bin and age; nan where no particle."""
    c = acc["age_count"]
    with np.errstate(invalid="ignore", divide="ignore"):
        m = acc["age_z"] / c
        s = np.sqrt(np.maximum(acc["age_z2"] / c - m ** 2, 0.0))
    return c, m, s


def blocks_of(series, n_blocks):
    """Means of n_blocks consecutive blocks of a per-output series (rows = outputs); trailing outputs dropped."""
    n = series.shape[0] // n_blocks * n_blocks
    if n_blocks < 2 or n == 0:
        raise ValueError("need >= 2 blocks and >= n_blocks outputs (%d outputs, %d blocks)" % (series.shape[0], n_blocks))
    return series[:n].reshape(n_blocks, -1, *series.shape[1:]).mean(axis=1)


def block_means(series, n_blocks):
    """Mean and standard error of the mean over n_blocks consecutive blocks (time-correlated outputs are
    averaged within a block first, so the error is not the too-small per-output one)."""
    b = blocks_of(series, n_blocks)
    return b.mean(axis=0), b.std(axis=0, ddof=1) / np.sqrt(n_blocks)


def block_ratio_to_first(series, n_blocks):
    """Ratio of each column to column 0 per block (ratio of block means), then mean and standard error."""
    b = blocks_of(series, n_blocks)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = b / b[:, :1]
    return r.mean(axis=0), r.std(axis=0, ddof=1) / np.sqrt(n_blocks)
