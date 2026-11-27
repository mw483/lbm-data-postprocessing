"""AIJ Case H data, normalisation and the validation scores."""
import numpy as np
import pandas as pd
import pytest

from data_loaders.aij_case_h import read_inflow, read_planes
from physics_core.aij_normalise import aij_concentration, at_heights, normalised_profile, reference_velocity
from physics_core.validation_metrics import fac2, fractional_bias, hit_rate, nmse, passes, scores


def test_inflow_and_planes_in_model_coordinates():
    inflow = read_inflow()
    assert len(inflow) == 17
    assert np.allclose(inflow["x"], 544 - 2.465 * 64)                 # x/H = -2.465 -> 386.24 m
    assert inflow["z"].iloc[0] == pytest.approx(3.2)
    planes = read_planes()
    assert set(planes["plane"]) == {"y0", "z0.0625", "z0.25", "z0.5"}
    assert (planes.loc[planes["plane"] == "y0", "y"] == 352).all()
    # no measurement point inside the building (x 512-544 m, y 336-368 m, z < 64 m)
    inside = planes["x"].between(512, 544, inclusive="neither") & planes["y"].between(336, 368, inclusive="neither") \
        & (planes["z"] < 64)
    assert not inside.any()
    # ground-level centre-line peak at the source, x/H 0.25 (spreadsheet: c/C0 about 66)
    y0 = planes[(planes["plane"] == "y0") & (planes["z_H"] == 0.05)]
    assert y0.loc[y0["c_C0"].idxmax(), "x_H"] == 0.25


def test_metrics_simple_cases():
    o = np.array([1.0, 2.0, 4.0, 0.0])
    p = np.array([1.1, 5.0, 4.0, 0.0])
    assert hit_rate(o, p, d=0.25, w=0.03) == pytest.approx(0.75)      # 2.0 -> 5.0 misses; 0 = 0 hits on W
    assert fac2(o[:3], p[:3]) == pytest.approx(2 / 3)
    assert fac2(o, p, threshold=0.05) == pytest.approx(0.75)          # both zero agrees with a threshold
    assert fractional_bias([1, 1], [1, 1]) == 0
    assert fractional_bias([2, 2], [1, 1]) == pytest.approx(2 / 3)    # model low -> positive
    assert nmse([1, 1], [1, 1]) == 0
    assert np.isnan(nmse([-1, 1], [1, 1]))
    s = scores([1, 2, 3], [1, 2, 3])
    assert s["n"] == 3 and s["q"] == 1 and s["FAC2"] == 1
    assert passes(s) == {"q": True, "FAC2": True, "FB_abs": True, "NMSE": True}


def prof_table(z, u, var_u=0.25):
    """Raw prof columns for a profile with the given U and constant variances."""
    z = np.asarray(z, float)
    u = np.asarray(u, float)
    zeros = np.zeros_like(z)
    d = {"z": z, "U": u, "V": zeros, "W": zeros, "UU": u * u + var_u, "VV": zeros + 0.16, "WW": zeros + 0.09,
         "UV": zeros, "UW": zeros - 0.05, "VW": zeros, "UUU": u**3 + 3 * u * var_u, "VVV": zeros, "WWW": zeros,
         "T": zeros, "TT": zeros, "WT": zeros, "uu_SGS": zeros, "vv_SGS": zeros, "ww_SGS": zeros, "wt_MODEL": zeros}
    return pd.DataFrame(d)


def test_normalised_profile():
    z = np.arange(1, 200, 2.0)
    prof = prof_table(z, z / 32.0)                                    # U = 2 m/s at 64 m
    norm, u_h = normalised_profile(prof, 64.0)
    assert u_h == pytest.approx(2.0)
    assert reference_velocity(prof.assign(), 64.0) == pytest.approx(2.0)
    at = at_heights(norm, [1.0], ["u_uH", "urms_uH", "uw_uH2", "k_uH2"]).iloc[0]
    assert at["u_uH"] == pytest.approx(1.0)
    assert at["urms_uH"] == pytest.approx(0.5 / 2.0)
    assert at["uw_uH2"] == pytest.approx(-0.05 / 4.0)
    assert at["k_uH2"] == pytest.approx(0.5 * (0.25 + 0.16 + 0.09) / 4.0)
    # K = c u_H H^2 / Q
    assert aij_concentration(2.0, 3.0, 64.0, 1250.0) == pytest.approx(2.0 * 3.0 * 4096 / 1250)
