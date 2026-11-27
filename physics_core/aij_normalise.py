"""
Model profiles and concentrations in the AIJ normalisation (data_loaders/aij_case_h.py).

- u_H: the reference velocity, the model's plane-mean U at the building height H, interpolated between the
  cell centres. The AIJ u_H is the approach-flow u at H (sheet "inflow", x/H = -2.465); our plane mean also
  covers the wake of the building and the cube fetch (kaka 2026-11-26: the wind is not the focus, a plane
  mean is enough).
- Velocities / u_H, Reynolds stresses and k / u_H^2, height / H.
- Concentration: K = c u_H H^2 / Q with c [particles / m^3] and Q [particles / s], the AIJ c/C0.
"""
import numpy as np
import pandas as pd

from physics_core.moments import profile_moments, sigma


def reference_velocity(prof_moments, h):
    """Plane-mean U at height h [m], linear between cell centres."""
    z = prof_moments["z"].to_numpy(float)
    return float(np.interp(h, z, prof_moments["U"].to_numpy(float)))


def normalised_profile(prof_mean, h, u_h=None):
    """Raw prof table (period mean) -> (DataFrame in AIJ units, u_H).

    Columns: z_H, u_uH, v_uH, w_uH, urms_uH, vrms_uH, wrms_uH, uw_uH2 (<u'w'>), k_uH2 (resolved),
    k_sgs_uH2 (0.5 (uu_SGS + vv_SGS + ww_SGS) / u_H^2, the solver's SGS estimate, for reference only).
    The rms include the spatial variation over the plane as well as the time fluctuation (plane mean of
    <uu> minus the square of the plane mean of <u>).
    """
    m = profile_moments(prof_mean)
    u_h = reference_velocity(m, h) if u_h is None else float(u_h)
    out = pd.DataFrame({"z": m["z"], "z_H": m["z"] / h,
                        "u_uH": m["U"] / u_h, "v_uH": m["V"] / u_h, "w_uH": m["W"] / u_h,
                        "urms_uH": sigma(m["var_u"]) / u_h, "vrms_uH": sigma(m["var_v"]) / u_h,
                        "wrms_uH": sigma(m["var_w"]) / u_h, "uw_uH2": m["cov_uw"] / u_h**2,
                        "k_uH2": m["tke"] / u_h**2, "k_sgs_uH2": 0.5 * m["sgs_sum"] / u_h**2})
    return out, u_h


def at_heights(profile, z_h, columns):
    """Profile columns linearly interpolated to the heights z_H (same units as profile['z_H'])."""
    zp = profile["z_H"].to_numpy(float)
    return pd.DataFrame({"z_H": np.asarray(z_h, float),
                         **{c: np.interp(z_h, zp, profile[c].to_numpy(float)) for c in columns}})


def aij_concentration(c, u_h, h, q):
    """K = c u_H H^2 / Q: c [1/m^3], u_H [m/s], H [m], Q [1/s]."""
    return np.asarray(c, dtype=float) * float(u_h) * float(h) ** 2 / float(q)
