"""
LSM groups of a sweep run (LBM-city mikael/lsm-sgs-groups): which particle belongs to which SGS setting.

The solver reads particle_position/lsm_groups.txt of the case:
    # comment lines
    n_groups id_div box
    k_first k_last dedt cap cap_sigma sgs edge [name]     (one line per group)
Source line k of a particle = particle ID // id_div (1-based, as particle_position.txt). A particle belongs to
the group with k_first <= k <= k_last; sources outside every group run the present scheme (group -1 here).
"""
import numpy as np

GROUP_COLUMNS = ("k_first", "k_last", "dedt", "cap", "cap_sigma", "sgs", "edge")


def read_lsm_groups(path):
    """lsm_groups.txt -> (id_div, [dict(name, k_first, k_last, dedt, cap, cap_sigma, sgs, edge)])."""
    lines = []
    with open(path, "r", encoding="utf-8") as f:
        for raw in f:
            s = raw.split("#", 1)[0].strip()
            if s:
                lines.append(s.split())
    if not lines or len(lines[0]) < 2:
        raise ValueError(f"[ERROR] {path}: no 'n_groups id_div box' header line")
    n, id_div = int(lines[0][0]), int(lines[0][1])
    if len(lines) - 1 != n:
        raise ValueError(f"[ERROR] {path}: header says {n} groups, file has {len(lines) - 1} group lines")
    groups = []
    for i, p in enumerate(lines[1:]):
        if len(p) < len(GROUP_COLUMNS):
            raise ValueError(f"[ERROR] {path}: group line {i + 1} has {len(p)} values, needs {len(GROUP_COLUMNS)}")
        g = {"name": p[len(GROUP_COLUMNS)] if len(p) > len(GROUP_COLUMNS) else f"G{i}"}
        for c, v in zip(GROUP_COLUMNS, p):
            g[c] = float(v) if c == "cap_sigma" else int(v)
        groups.append(g)
    return id_div, groups


def groups_from_ranges(ranges):
    """[(name, k_first, k_last)] -> group list in the read_lsm_groups form (settings unknown = None)."""
    return [{"name": n, "k_first": int(a), "k_last": int(b), **{c: None for c in GROUP_COLUMNS[2:]}}
            for n, a, b in ranges]


def group_of_source(k, groups):
    """Group index (0-based, order of groups) of every source line k; -1 outside every group."""
    k = np.asarray(k, dtype=np.int64)
    out = np.full(k.shape, -1, dtype=np.int64)
    for i, g in enumerate(groups):
        out[(k >= g["k_first"]) & (k <= g["k_last"])] = i
    return out


def group_of_id(ids, groups, id_div=10000):
    """Group index of every particle ID (k = ID // id_div)."""
    return group_of_source(np.asarray(ids, dtype=np.int64) // int(id_div), groups)
