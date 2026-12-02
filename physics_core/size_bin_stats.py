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


def read_bins_file(path):
    """particle_bins.txt -> (id_div, list of dicts {k_first, k_last, v_set, d_um, rho, name})."""
    rows, id_div, n = [], None, None
    with open(path) as f:
        for line in f:
            s = line.split()
            if not s or s[0].startswith("#"):
                continue
            if n is None:
                n, id_div = int(s[0]), int(s[1])
                continue
            rows.append({"k_first": int(s[0]), "k_last": int(s[1]), "v_set": float(s[2]),
                         "d_um": float(s[3]) if len(s) > 3 else float("nan"),
                         "rho": float(s[4]) if len(s) > 4 else float("nan"),
                         "weight_ug": float(s[7]) if len(s) > 8 else float("nan"),
                         "name": s[-1] if len(s) > 7 else "bin%d" % len(rows)})
    if n is None or len(rows) != n:
        raise ValueError("%s: header says %s bins, found %d" % (path, n, len(rows)))
    return id_div, rows


def bin_lookup(rows):
    """Array lut[k] = bin index (-1 for sources in no bin), for k = 0 .. max k_last + 1."""
    kmax = max(r["k_last"] for r in rows)
    lut = np.full(kmax + 2, -1, dtype=np.int64)
    for i, r in enumerate(rows):
        lut[r["k_first"]:r["k_last"] + 1] = i
    return lut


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
