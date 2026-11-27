"""LBM-city binary slices (data_loaders/lbm_slice.py) and the AIJ wake-flow comparison on synthetic files."""
import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")

from data_loaders.aij_case_h import read_planes
from data_loaders.lbm_slice import join_slices, list_slice_steps, period_mean_slices, read_slice
from plotting_core.aij_plots import plot_point_maps

DX = 2.0


def write_slice(folder, kind, var, step, rank, data, *, time, offset, first, axes, cells, pos):
    """One slice file as LBM-city src/sliceOutput.h writes it."""
    ns, n0, n1 = data.shape
    head = "\n".join([
        "LBMCITY_SLICE 1",
        f"variable = {var}",
        f"time = {time}   # s",
        "window = 100",
        f"offset_xyz = {offset[0]} {offset[1]} {offset[2]}",
        f"dx = {DX}",
        f"axes = {axes}",
        f"shape = {ns} {n0} {n1}",
        f"first = {first[0]} {first[1]}",
        "slice_cell = " + " ".join(str(c) for c in cells),
        "slice_pos = " + " ".join(str(p) for p in pos),
        "END", ""])
    (folder / f"{kind}_{var}{step:08d}_{rank:04d}.bin").write_bytes(
        head.encode() + np.ascontiguousarray(data, dtype="<f4").tobytes())


def test_read_join_and_period_mean(tmp_path):
    # xz slice, 2 ranks split in x (4 + 4 cells), 3 z cells; value = x + 10 * window index
    for w, step in enumerate([1001, 2001, 3001]):
        for rank, ox in enumerate([0, 4]):
            x = (ox + np.arange(4)) * DX + 1.0
            d = np.broadcast_to(x + 10 * w, (1, 3, 4)).copy()
            write_slice(tmp_path, "xz", "um", step, rank, d, time=100.0 * (w + 1), offset=(ox, 5, 0),
                        first=(1.0, ox * DX + 1.0), axes="y z x", cells=[176], pos=[351.0])
    meta, d = read_slice(tmp_path / "xz_um00001001_0001.bin")
    assert meta["axes"] == "y z x" and d.shape == (1, 3, 4)
    assert list_slice_steps(tmp_path, "xz_um") == [1001, 2001, 3001]
    j = join_slices(tmp_path, "xz_um", 1001)
    assert j["data"].shape == (1, 3, 8)
    np.testing.assert_allclose(j["c1"], np.arange(8) * DX + 1.0)
    np.testing.assert_allclose(j["data"][0, 0], j["c1"])
    assert j["pos"][0] == 351.0
    m = period_mean_slices(tmp_path, "xz", ["um"], 100.0, 300.0)     # windows ending at 200, 300
    assert m["times"] == [200.0, 300.0]
    np.testing.assert_allclose(m["data"]["um"][0, 0], j["c1"] + 15.0)
    with pytest.raises(FileNotFoundError):
        period_mean_slices(tmp_path, "xz", ["um"], 300.0, 400.0)


def test_wake_flow_interpolation(tmp_path):
    import scripts.compare_aij_wake_flow as wf

    nx, ny, nz = 360, 360, 60
    x = np.arange(nx) * DX + 1.0
    y = np.arange(ny) * DX + 1.0
    z = np.arange(nz) * DX + 1.0
    # mean u = 0.01 x + 0.02 z, v = 0, w = 0.5; variance of u = 1, of v, w = 0 (uu = u^2 + 1)
    def fields(xx, zz):
        u = 0.01 * xx + 0.02 * zz
        return {"um": u, "vm": 0 * u, "wm": 0 * u + 0.5, "uu": u**2 + 1.0, "vv": 0 * u, "ww": 0 * u + 0.25}
    for w, step in enumerate([1001, 2001]):
        t = 1300.0 + 100.0 * w
        X, Z = np.meshgrid(x, z)
        for var, a in fields(X, Z).items():
            write_slice(tmp_path, "xz", var, step, 0, a[None], time=t, offset=(0, 0, 0), first=(1.0, 1.0),
                        axes="y z x", cells=[176], pos=[351.0])
        zs = np.array([3.0, 5.0, 15.0, 17.0, 31.0, 33.0])
        Xy = np.broadcast_to(x, (ny, nx))
        for var in ["um", "vm", "wm", "uu", "vv", "ww"]:
            a = np.stack([fields(Xy, zk)[var] for zk in zs])
            write_slice(tmp_path, "xy", var, step, 0, a, time=t, offset=(0, 0, 0), first=(1.0, 1.0),
                        axes="z y x", cells=[2, 3, 8, 9, 16, 17], pos=zs.tolist())
    aij = read_planes()
    u_h = 2.0
    model, notes = wf.model_at_points(tmp_path, aij, u_h)
    assert "351" in notes["y0"] and notes["windows"].startswith("2 windows")
    expected_u = (0.01 * aij["x"] + 0.02 * aij["z"]) / u_h
    # the xy planes are linear in z between the bracketing slices, so exact too
    np.testing.assert_allclose(model["u_uH"], expected_u, rtol=1e-4)
    np.testing.assert_allclose(model["w_uH"], 0.25, rtol=1e-5)
    np.testing.assert_allclose(model["urms_uH"], 0.5, rtol=1e-3)
    np.testing.assert_allclose(model["k_uH2"], 0.5 * 1.0 / u_h**2, rtol=1e-3)


def test_air_weighted_interpolation_skips_solid():
    import scripts.compare_aij_wake_flow as wf

    c = np.arange(4) * DX + 1.0
    v = np.ones((4, 4))
    v[:, 2:] = 0.0                  # solid: the solver writes 0
    raw = {"uu": v}
    f = wf.air_weighted_interpolator(c, c, v, wf.air_mask(raw))
    # between an air cell (value 1) and a solid cell: the air value, not the average 0.5
    np.testing.assert_allclose(f(np.array([[2.0, 4.0]])), [1.0])
    assert np.isnan(f(np.array([[2.0, 6.0]])))[0]      # only solid cells around


def test_point_maps_and_log_ratio(tmp_path):
    from scripts.compare_aij_concentration import FAC2_THRESHOLD, log_ratio

    aij = read_planes()
    table = aij[["plane", "x_H", "y_H", "z_H", "c_C0"]].copy()
    table["run"] = table["c_C0"] * 2.0
    r = log_ratio(table, "run")
    big = table["c_C0"] > FAC2_THRESHOLD
    np.testing.assert_allclose(r[big.to_numpy()], np.log10(2.0))
    save = tmp_path / "map.png"
    plot_point_maps(table, ["run"], ["y0", "z0.0625"], log_ratio, save, limit=1.0, cbar_label="r", title="t")
    assert save.stat().st_size > 0
