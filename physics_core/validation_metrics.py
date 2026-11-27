"""
Model-vs-measurement scores for validation against wind-tunnel data (AIJ Case H).

Purpose: validation of the LBM-city flow and particle concentration against the AIJ wind tunnel, scored the
way Han et al. (2020, LBM single-building and urban validation, our note literature/notes/han_2020.md) scored
their flow, so our numbers can be put next to theirs.
O = observed (wind tunnel), P = predicted (model), at the same points, both normalised the same way.

- hit rate q: share of points where the model is within a relative deviation D or an absolute deviation W
  of the measurement, |P - O| / |O| <= D or |P - O| <= W (VDI 3783-9 / Schatzmann et al. 2010 [U]; Han 2020:
  D = 0.25, W = 0.03 for u, v, w / u_H and W = 0.003 for k / u_H^2). The absolute W stops near-zero
  measurements from failing on a relative test.
- FAC2: share of points with 0.5 <= P / O <= 2 (a factor of two). Pairs where both |O| and |P| are below a
  threshold count as agreeing (Hanna & Chang 2012 [U]); pairs with only O = 0 do not.
- FB, fractional bias: (mean O - mean P) / (0.5 (mean O + mean P)); 0 is unbiased, > 0 the model is low.
- NMSE, normalised mean square error: mean((O - P)^2) / (mean O * mean P); 0 is perfect; for positive
  quantities (k, concentration) only.
Acceptance (Han 2020, from our note): q > 0.66, FAC2 > 0.5, |FB| < 0.3, NMSE < 4. For concentration in urban
areas Hanna & Chang (2012) [U] give looser limits: FAC2 >= 0.3, |FB| <= 0.67, NMSE <= 6.
"""
import numpy as np

HAN2020_LIMITS = {"q": (">", 0.66), "FAC2": (">", 0.5), "FB_abs": ("<", 0.3), "NMSE": ("<", 4.0)}
HANNA_CHANG_URBAN_LIMITS = {"FAC2": (">=", 0.3), "FB_abs": ("<=", 0.67), "NMSE": ("<=", 6.0)}   # [U]


def _pairs(obs, pred):
    o = np.asarray(obs, dtype=float)
    p = np.asarray(pred, dtype=float)
    ok = np.isfinite(o) & np.isfinite(p)
    return o[ok], p[ok]


def hit_rate(obs, pred, d=0.25, w=0.03):
    """Share of points with |P - O| / |O| <= d or |P - O| <= w (NaN pairs dropped)."""
    o, p = _pairs(obs, pred)
    if o.size == 0:
        return np.nan
    diff = np.abs(p - o)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(o != 0, diff / np.abs(o), np.inf)
    return float(np.mean((rel <= d) | (diff <= w)))


def fac2(obs, pred, threshold=0.0):
    """Share of points with 0.5 <= P / O <= 2; pairs with |O| and |P| both <= threshold count as agreeing."""
    o, p = _pairs(obs, pred)
    if o.size == 0:
        return np.nan
    both_small = (np.abs(o) <= threshold) & (np.abs(p) <= threshold) if threshold > 0 else np.zeros(o.size, bool)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(o != 0, p / o, np.nan)
    return float(np.mean(both_small | ((r >= 0.5) & (r <= 2.0))))


def fractional_bias(obs, pred):
    """(mean O - mean P) / (0.5 (mean O + mean P))."""
    o, p = _pairs(obs, pred)
    mo, mp = o.mean(), p.mean()
    return float((mo - mp) / (0.5 * (mo + mp))) if o.size and (mo + mp) != 0 else np.nan


def nmse(obs, pred):
    """mean((O - P)^2) / (mean O * mean P); NaN unless both means are positive."""
    o, p = _pairs(obs, pred)
    mo, mp = o.mean() if o.size else np.nan, p.mean() if p.size else np.nan
    return float(np.mean((o - p) ** 2) / (mo * mp)) if o.size and mo > 0 and mp > 0 else np.nan


def scores(obs, pred, d=0.25, w=0.03, fac2_threshold=0.0):
    """{"n", "q", "FAC2", "FB", "NMSE"} for one quantity."""
    o, _ = _pairs(obs, pred)
    return {"n": int(o.size), "q": hit_rate(obs, pred, d, w), "FAC2": fac2(obs, pred, fac2_threshold),
            "FB": fractional_bias(obs, pred), "NMSE": nmse(obs, pred)}


def passes(score, limits=HAN2020_LIMITS):
    """{metric: True/False} for the metrics of `limits` that are in `score` and not NaN."""
    ops = {">": np.greater, ">=": np.greater_equal, "<": np.less, "<=": np.less_equal}
    out = {}
    for key, (op, limit) in limits.items():
        name = "FB" if key == "FB_abs" else key
        v = score.get(name, np.nan)
        if v is not None and np.isfinite(v):
            out[key] = bool(ops[op](abs(v) if key == "FB_abs" else v, limit))
    return out
