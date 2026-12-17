"""LSM group sweep helpers of scripts/compare_aij_concentration.py and run_sets option keys (2026-12-17)."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from data_loaders.run_sets import load_run_sets

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "compare_aij_concentration.py"
spec = importlib.util.spec_from_file_location("compare_aij_concentration", SCRIPT)
cac = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cac)


def test_group_window_names():
    assert cac.WINDOW_OR_GROUP_DIR.match("1500-3000_basic")
    assert cac.WINDOW_OR_GROUP_DIR.match("1500-3000_basic_G5_all_clip4")
    assert not cac.WINDOW_OR_GROUP_DIR.match("1500-3000_basicX")


def test_run_sources():
    assert cac.run_sources({"output": "a", "n_sources": 500}) == 500
    assert cac.run_sources({"output": "a"}) == cac.N_SOURCES
    assert cac.run_sources("case/20261126_tag") == cac.N_SOURCES


def test_lofting_and_leaderboard():
    rows = []
    for xh in cac.PROFILE_X_H:
        for zh, obs in ((0.05, 4.0), (0.125, 3.0), (0.5, 1.0), (1.0, 0.5), (1.5, 0.01)):
            rows.append({"plane": "y0", "x_H": xh, "z_H": zh, "c_C0": obs,
                         "lofted": obs * (0.5 if zh <= 0.125 else 2.0), "exact": obs})
    t = pd.DataFrame(rows)
    loft = cac.lofting_table(t, ["lofted", "exact"]).set_index("case")
    assert np.allclose(loft.loc["lofted", [c for c in loft.columns if c.startswith("ground")]], 0.5)
    assert np.allclose(loft.loc["lofted", [c for c in loft.columns if c.startswith("roof")]], 2.0)
    assert np.allclose(loft.loc["exact"], 1.0)   # z/H 1.5 (c/C0 0.01 < LOFT_MIN_OBS) left out
    s = pd.DataFrame([{"case": c, "plane": p, "FAC2": 0.5, "FB": 0.0, "NMSE": n, "q": 0.5}
                      for c, n in (("a", 2.0), ("b", 1.0)) for p in ("all", "y0", "z0.0625", "z0.25")])
    board = cac.leaderboard(s)
    assert list(board["case"]) == ["b", "a"]
    assert "NMSE_z0.0625" in board.columns and "NMSE_z0.25" not in board.columns


def test_run_set_option_keys(tmp_path):
    p = tmp_path / "run_sets.yaml"
    p.write_text("sets:\n  s:\n    runs:\n      g: {output: a, particle_postprocess: b, n_sources: 500}\n")
    _, sets = load_run_sets(p)
    assert sets["s"]["runs"]["g"]["n_sources"] == 500
    p.write_text("sets:\n  s:\n    runs:\n      g: {n_sources: 500}\n")
    with pytest.raises(ValueError):
        load_run_sets(p)
