"""LSM group sweep analyses (2026-12-24): lsm_groups reader, group heights (snapshots), SGS velocity reducer."""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from physics_core.lsm_groups import group_of_id, groups_from_ranges, read_lsm_groups

ROOT = Path(__file__).resolve().parents[1]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


GROUPS_TXT = """# comment
2 10000 0
# k_first k_last dedt cap cap_sigma sgs edge name
1 3 0 0 0 1 0 A_gauss
4 6 1 1 2.449 1 1 B_clip
"""


def test_read_lsm_groups(tmp_path):
    p = tmp_path / "lsm_groups.txt"
    p.write_text(GROUPS_TXT)
    id_div, g = read_lsm_groups(p)
    assert id_div == 10000 and [x["name"] for x in g] == ["A_gauss", "B_clip"]
    assert g[1]["cap_sigma"] == pytest.approx(2.449) and g[1]["dedt"] == 1
    ids = np.array([10001, 30005, 40001, 60002, 70001])
    assert group_of_id(ids, g).tolist() == [0, 0, 1, 1, -1]
    p.write_text("3 10000 0\n1 3 0 0 0 1 0 A\n")
    with pytest.raises(ValueError):
        read_lsm_groups(p)


def test_group_heights_binning(tmp_path):
    cgh = _load("compare_group_heights")
    groups = groups_from_ranges([("low", 1, 1), ("high", 2, 2)])
    rng = np.random.default_rng(0)
    for j, out in enumerate((1600, 1610, 1620, 1630)):
        rel = rng.integers(1, 100, 400)
        src = np.where(np.arange(400) < 200, 1, 2)
        ids = src * 10000 + rel
        z = np.where(src == 1, 1.0, 20.0)
        np.savez(tmp_path / f"snap_{out:05d}.npz", x=np.full(400, 600.0, np.float32), y=np.zeros(400, np.float32),
                 z=z.astype(np.float32), age=np.zeros(400, np.float32), id=ids.astype(np.int32),
                 output=np.array(out), time=np.array(out * 0.8), n_total=np.array(400))
    df = cgh.load_snapshots(tmp_path, groups, 1500, 1, 0.8)
    assert set(df["half"]) == {1, 2}
    t = cgh.binned(df, "x_H", cgh.X_EDGES_H, ["low", "high"], 4.0)
    row = t[(t["n"] > 0)].set_index("group")
    assert row.loc["low", "near_share"] == 1.0 and row.loc["high", "near_share"] == 0.0
    assert row.loc["high", "mean_z_H"] == pytest.approx(20.0 / 64.0)
    # age recomputed from the ID: release 1 (first) leaves at output 1500, so it is 130 outputs old at 1630
    assert df["age"].max() <= (1630 - 1500) * 0.8 + 1e-6 and df["age"].min() >= (1600 - 1598) * 0.8 - 1e-6


def _write_bin(path, arr):
    arr = np.ascontiguousarray(arr)
    with open(path, "wb") as f:
        np.array([arr.nbytes], dtype=np.uint32).tofile(f)
        arr.tofile(f)


def test_reduce_sgs_velocity_gaussian_and_clip(tmp_path):
    rsv = _load("reduce_sgs_velocity")
    (tmp_path / "lsm_groups.txt").write_text(GROUPS_TXT)
    bins = tmp_path / "bins"
    bins.mkdir()
    rng = np.random.default_rng(1)
    n = 40000
    for out in range(1500, 1520):
        src = rng.integers(1, 7, n)
        ids = (src * 10000 + rng.integers(1, 20, n)).astype(np.int32)
        pos = np.column_stack([rng.uniform(544, 640, n), rng.uniform(340, 364, n), rng.uniform(0, 64, n)])
        sigma = 0.05 + 0.01 * np.floor(pos[:, 2] / 4.0)            # sigma constant within each 4 m cell
        u = rng.standard_normal((n, 3)) * sigma[:, None]
        clip = src >= 4
        u[clip] = np.clip(u[clip], -2.449 * sigma[clip, None], 2.449 * sigma[clip, None])
        _write_bin(bins / f"index0-{out}.bin", ids)
        _write_bin(bins / f"position0-{out}.bin", pos.astype(np.float32))
        _write_bin(bins / f"uvw_sgs0-{out}.bin", u.astype(np.float32))
    out_dir = tmp_path / "red"
    rsv.main(["--bin-dir", str(bins), "--groups", str(tmp_path / "lsm_groups.txt"), "--out", str(out_dir),
              "--first", "1500", "--last", "1519", "--stride", "1", "--min-count", "50"])
    s = pd.read_csv(out_dir / "sgs_velocity_summary.csv")
    box = s[(s["region"] == "box")].set_index(["group", "component"])
    a = box.loc[("A_gauss", "w")]
    assert a["kurt"] == pytest.approx(3.0, abs=0.1)
    assert a["beyond_3"] == pytest.approx(math.erfc(3 / math.sqrt(2)), rel=0.25)
    b = box.loc[("B_clip", "w")]
    assert b["beyond_3"] == 0.0 and b["kurt"] < 2.9           # a clipped Gaussian has light tails
    assert s[s["group"] == "gaussian"]["beyond_3.29"].iloc[0] == pytest.approx(1.0e-3, rel=0.01)

    psv = _load("plot_sgs_velocity")
    psv.main(["--npz", str(out_dir / "sgs_velocity.npz"), "--out", str(tmp_path / "fig"), "--profile-x", "0", "1.5",
              "--share-region", "box", "--stations", "0.25", "0.5", "1", "--station-groups", "A_gauss", "B_clip"])
    st = pd.read_csv(tmp_path / "fig" / "sgs_rms_stations.csv")
    one = st[(st["group"] == "A_gauss") & (st["x_H"] == 0.5) & (st["z"] == 2.0)].iloc[0]
    assert one["rms_v"] == pytest.approx(0.05, rel=0.1)
    prof = pd.read_csv(tmp_path / "fig" / "sgs_rms_profile.csv")
    low = prof[(prof["group"] == "A_gauss") & (prof["z"] == 2.0)].iloc[0]
    assert low["rms_w"] == pytest.approx(0.05, rel=0.03)            # sigma 0.05 m/s in the lowest 4 m layer
    top = prof[(prof["group"] == "A_gauss") & (prof["z"] == 62.0)].iloc[0]
    assert top["rms_u"] == pytest.approx(0.05 + 0.01 * 15, rel=0.03)
    share = pd.read_csv(tmp_path / "fig" / "sgs_fast_share.csv").set_index("group")
    assert share.loc["A_gauss", "percent"] == pytest.approx(0.27, rel=0.3)
    assert share.loc["B_clip", "percent"] == 0.0
    assert (tmp_path / "fig" / "sgs_tail_share.png").exists()
    assert (tmp_path / "fig" / "sgs_xi_pdf_box.png").exists()


def test_reduce_sgs_freeze(tmp_path):
    """A group whose SGS velocity is copied unchanged to the next output counts as frozen; a re-drawn one not."""
    rfz = _load("reduce_sgs_freeze")
    (tmp_path / "lsm_groups.txt").write_text(GROUPS_TXT)
    bins = tmp_path / "bins"
    bins.mkdir()
    rng = np.random.default_rng(2)
    n = 2000
    src = rng.integers(1, 7, n)
    ids = (src * 10000 + rng.integers(1, 9999, n)).astype(np.int32)
    ids = np.unique(ids)
    src = ids // 10000
    m = ids.size
    pos = np.column_stack([rng.uniform(560, 700, m), rng.uniform(300, 400, m), rng.uniform(0, 100, m)])
    u0 = rng.standard_normal((m, 3)).astype(np.float32)
    frozen_w = (src >= 4) & (np.arange(m) % 2 == 0)       # group B: half the particles keep w
    for out, u in ((1500, u0), (1501, None)):
        if u is None:
            u = rng.standard_normal((m, 3)).astype(np.float32)
            u[frozen_w, 2] = u0[frozen_w, 2]
        order = rng.permutation(m)                          # files list particles in another order
        _write_bin(bins / f"index0-{out}.bin", ids[order])
        _write_bin(bins / f"position0-{out}.bin", pos[order].astype(np.float32))
        _write_bin(bins / f"uvw_sgs0-{out}.bin", u[order])
    rfz.main(["--bin-dir", str(bins), "--groups", str(tmp_path / "lsm_groups.txt"), "--out", str(tmp_path / "fz"),
              "--first", "1500", "--last", "1500", "--stride", "1"])
    s = pd.read_csv(tmp_path / "fz" / "sgs_freeze_summary.csv").set_index("group")
    assert s.loc["A_gauss", "frozen_share_w"] == 0.0 and s.loc["A_gauss", "frozen_share_u"] == 0.0
    expect = frozen_w[src >= 4].mean()
    assert s.loc["B_clip", "frozen_share_w"] == pytest.approx(expect, abs=1e-9)
    assert s.loc["B_clip", "frozen_share_all"] == 0.0
    pfz = _load("plot_sgs_freeze")
    pfz.main(["--npz", str(tmp_path / "fz" / "sgs_freeze.npz"), "--windows", "0", "1.5", "1.5", "3"])
    prof = pd.read_csv(tmp_path / "fz" / "sgs_freeze_profile.csv")
    assert (prof[(prof["group"] == "A_gauss")]["frozen_percent"] == 0).all()
    assert (tmp_path / "fz" / "sgs_freeze_share.png").exists()
