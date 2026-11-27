"""
AIJ Case H: the model's wind around and behind the building against the wind tunnel, every run of a set.

What it measures: the time-mean wind (u, v, w / u_H), its fluctuation (u_rms, v_rms, w_rms / u_H) and the
  turbulent kinetic energy (k / u_H^2) at every AIJ measurement point (vertical centre plane y/H = 0 and the
  horizontal planes z/H = 0.0625, 0.25, 0.5), and how close the model is to the wind tunnel there.
Why: validation against a published experiment, as the step between compare_aij_inflow.py (the approach flow)
  and compare_aij_concentration.py (the gas). The particles only follow the wind (one-way coupling), so where
  the concentration is wrong this shows whether the wake flow that carries the gas is wrong there too (e.g.
  too strong an updraft behind the building lifts too much gas to roof level, a too small side recirculation
  spreads too little gas along the side walls). Scored with the hit rate q, FAC2, FB and NMSE as Han et al.
  (2020) scored their LBM against the same kind of data (physics_core/validation_metrics.py). For the
  components that change sign (v, w, and u in the recirculation) only the hit rate means something: FAC2, FB
  and NMSE assume positive values.
Reference: AIJ Case H spreadsheet (validation_data/aij_case_h/, Tominaga et al. 2008 [U]): the tunnel shows
  reversed flow (u < 0) behind the leeward wall near the ground and the side recirculation beside the
  building. Acceptance (Han 2020, our note): q > 0.66, FAC2 > 0.5, |FB| < 0.3, NMSE < 4; hit-rate tolerances
  D = 0.25, W = 0.03 for velocities, 0.003 for k (as compare_aij_inflow.py).
Units and sample: velocities / u_H, k / u_H^2, positions / H (H = 64 m); u_H = model plane-mean U at H over the
  same period (as the other two scripts). The model values come from the solver's averaged slices
  (Output/<kind>_<var><step>_<rank>.bin, raw time means <u>, <uu>, ... per 100 s window over the air cells),
  averaged over the windows ending in (T_START, T_END], then central moments, so the rms are pure time rms at
  each cell (unlike the plane-mean rms of compare_aij_inflow.py). k is the resolved part only (the xz slices
  have no SGS estimate; the SGS share at 2 m cells is small away from the walls [U]). Planes:
  - y0: the xz slice at y = 351 m (cell centre of jout 176; the centre line is 352 m, the cell face, so the
    slice is 1 m = 0.016 H off it),
  - z0.0625, z0.25, z0.5: the xy slices bracketing 4, 16, 32 m (cell centres 3/5, 15/17, 31/33 m), linear in z.
  In each slice the values are linear between the cell centres, weighted by air cells only (cells inside the
  building are left out, so the points next to a wall take the nearest air values).

Run:  python scripts/compare_aij_wake_flow.py --set aij_caseh_wm
Writes <figures>/<set>/aij_wake_flow/: aij_wake_points.csv, aij_wake_scores.csv, aij_wake_vertical.png,
aij_wake_scatter.png, aij_wake_diff_<quantity>.png, runs.yaml.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

from data_loaders.aij_case_h import H_MODEL, Y_CENTRE, read_planes
from data_loaders.lbm_output import period_mean_profile
from data_loaders.lbm_slice import period_mean_slices
from data_loaders.local_paths import load_local_paths, wind_dir
from data_loaders.run_sets import parse_set_args, set_output_dir, write_manifest
from physics_core.aij_normalise import normalised_profile
from physics_core.moments import covariance, sigma
from physics_core.validation_metrics import HAN2020_LIMITS, passes, scores
from plotting_core.aij_plots import plot_point_maps

# =============================================================================
# Settings
# =============================================================================
T_START, T_END = 1200.0, 2400.0     # [s] averaging period (same as compare_aij_inflow.py, kaka 2026-11-27)
H = H_MODEL
RAW = ["um", "vm", "wm", "uu", "vv", "ww"]      # raw slice moments needed
XY_PLANES = {"z0.0625": 4.0, "z0.25": 16.0, "z0.5": 32.0}   # AIJ plane -> height [m]
XZ_PLANE = ("y0", Y_CENTRE)         # AIJ plane -> y [m] (the nearest xz slice is taken)
XZ_MAX_OFFSET = 2.0                 # [m] refuse an xz slice further than this from XZ_PLANE[1]
# (column, axis label, hit-rate absolute tolerance W)
QUANTITIES = [
    ("u_uH", r"$u/u_H$", 0.03),
    ("v_uH", r"$v/u_H$", 0.03),
    ("w_uH", r"$w/u_H$", 0.03),
    ("urms_uH", r"$u_{rms}/u_H$", 0.03),
    ("vrms_uH", r"$v_{rms}/u_H$", 0.03),
    ("wrms_uH", r"$w_{rms}/u_H$", 0.03),
    ("k_uH2", r"$k/u_H^2$", 0.003),
]
D_REL = 0.25                        # hit-rate relative tolerance (Han 2020)
PROFILE_X_H = [-0.25, 0.25, 0.5, 1.0, 1.5]      # x/H of the vertical profiles in y0 (-0.25: over the roof)
PROFILE_QUANTITIES = ["u_uH", "w_uH", "k_uH2"]
MAP_QUANTITIES = {"u_uH": 0.3, "w_uH": 0.15, "k_uH2": 0.03}  # difference maps and their colour limits


def air_weighted_interpolator(c0, c1, values, air):
    """f(p0, p1): linear between cell centres over the air cells only (normalised convolution:
    interp(values * air) / interp(air)); NaN where no air cell is among the four neighbours."""
    num = RegularGridInterpolator((c0, c1), np.where(air, values, 0.0), bounds_error=False, fill_value=None)
    den = RegularGridInterpolator((c0, c1), air.astype(float), bounds_error=False, fill_value=None)

    def f(points):
        w = den(points)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(w > 1e-6, num(points) / w, np.nan)
    return f


def air_mask(raw):
    """Air cells: the solver writes 0 for every moment inside a building (mean over air cells)."""
    return np.isfinite(raw["uu"]) & (raw["uu"] > 0)


def central(raw_at):
    """Raw moments at points -> mean velocities and rms (m/s) and k (m^2/s^2)."""
    var = {c: covariance(raw_at[c + c], raw_at[c + "m"], raw_at[c + "m"]) for c in "uvw"}
    return {"u": raw_at["um"], "v": raw_at["vm"], "w": raw_at["wm"],
            "urms": sigma(var["u"]), "vrms": sigma(var["v"]), "wrms": sigma(var["w"]),
            "k": 0.5 * (var["u"] + var["v"] + var["w"])}


def raw_xz(folder, points):
    """Raw moments at the y0 points from the xz slice nearest to XZ_PLANE[1]."""
    sl = period_mean_slices(folder, "xz", RAW, T_START, T_END)
    s = int(np.argmin(np.abs(sl["pos"] - XZ_PLANE[1])))
    if abs(sl["pos"][s] - XZ_PLANE[1]) > XZ_MAX_OFFSET:
        raise ValueError(f"[ERROR] nearest xz slice is at y = {sl['pos'][s]} m, not near {XZ_PLANE[1]} m")
    air = air_mask({v: a[s] for v, a in sl["data"].items()})
    xy = np.column_stack([points["z"], points["x"]])           # xz slice axes: (y), z, x
    out = {v: air_weighted_interpolator(sl["c0"], sl["c1"], a[s], air)(xy) for v, a in sl["data"].items()}
    return out, sl["pos"][s], sl["times"]


def raw_xy(sl, z, points):
    """Raw moments at points of one horizontal plane, linear in z between the two xy slices around z."""
    pos = sl["pos"]
    order = np.argsort(pos)
    pos_s = pos[order]
    if not (pos_s[0] <= z <= pos_s[-1]):
        raise ValueError(f"[ERROR] no xy slices around z = {z} m (have {pos_s.tolist()})")
    hi = int(np.clip(np.searchsorted(pos_s, z), 1, len(pos_s) - 1))
    lo = hi - 1
    a = (z - pos_s[lo]) / (pos_s[hi] - pos_s[lo])
    yx = np.column_stack([points["y"], points["x"]])            # xy slice axes: (z), y, x
    vals = {}
    for i, wgt in ((order[lo], 1.0 - a), (order[hi], a)):
        air = air_mask({v: d[i] for v, d in sl["data"].items()})
        for v, d in sl["data"].items():
            part = air_weighted_interpolator(sl["c0"], sl["c1"], d[i], air)(yx)
            vals[v] = vals.get(v, 0.0) + wgt * part
    return vals, (pos_s[lo], pos_s[hi])


def model_at_points(folder, aij, u_h):
    """Model quantities in AIJ units at every AIJ point -> DataFrame aligned with aij, plus a note per plane."""
    out = pd.DataFrame(index=aij.index, columns=[q for q, _, _ in QUANTITIES], dtype=float)
    notes = {}

    def put(sel, raw_at):
        c = central(raw_at)
        for name in "uvw":
            out.loc[sel, f"{name}_uH"] = c[name] / u_h
            out.loc[sel, f"{name}rms_uH"] = c[name + "rms"] / u_h
        out.loc[sel, "k_uH2"] = c["k"] / u_h**2

    sel = aij["plane"] == XZ_PLANE[0]
    raw, y_used, times = raw_xz(folder, aij[sel])
    put(sel, raw)
    notes[XZ_PLANE[0]] = f"xz slice y = {y_used:g} m"
    sl = period_mean_slices(folder, "xy", RAW, T_START, T_END)
    for plane, z in XY_PLANES.items():
        sel = aij["plane"] == plane
        raw, (z0, z1) = raw_xy(sl, z, aij[sel])
        put(sel, raw)
        notes[plane] = f"xy slices z = {z0:g}/{z1:g} m"
    notes["windows"] = f"{len(times)} windows ending {times[0]:.0f}-{times[-1]:.0f} s"
    return out, notes


def main():
    set_name, runs = parse_set_args(__doc__)
    paths = load_local_paths()
    out_dir = set_output_dir(paths, set_name, "aij_wake_flow")
    aij = read_planes()
    cols = [q for q, _, _ in QUANTITIES]
    table = aij[["plane", "x_H", "y_H", "z_H", "x", "y", "z"] + cols].copy()

    score_rows, labels = [], list(runs)
    for label, run in runs.items():
        folder = wind_dir(paths, run)
        prof, _ = period_mean_profile(folder, T_START, T_END)
        _, u_h = normalised_profile(prof, H)
        model, notes = model_at_points(folder, aij, u_h)
        print(f"{label}: u_H = {u_h:.3f} m/s; " + "; ".join(f"{k}: {v}" for k, v in notes.items()))
        for q in cols:
            table[f"{label}:{q}"] = model[q].to_numpy()
        for plane in ["all"] + sorted(aij["plane"].unique()):
            sel = slice(None) if plane == "all" else (aij["plane"] == plane)
            for q, _, w in QUANTITIES:
                obs, mod = table.loc[sel, q], table.loc[sel, f"{label}:{q}"]
                ok = obs.notna() & mod.notna()
                sc = scores(obs[ok], mod[ok], d=D_REL, w=w)
                han = {f"pass_{k}": v for k, v in passes(sc, HAN2020_LIMITS).items()}
                score_rows.append({"case": label, "plane": plane, "quantity": q, "n_missing": int((~ok).sum()),
                                   **sc, **han})

    table.to_csv(out_dir / "aij_wake_points.csv", index=False)
    scores_df = pd.DataFrame(score_rows)
    scores_df.to_csv(out_dir / "aij_wake_scores.csv", index=False)
    plot_vertical(table, labels, out_dir / "aij_wake_vertical.png")
    plot_scatter(table, labels, out_dir / "aij_wake_scatter.png")
    planes = [XZ_PLANE[0]] + list(XY_PLANES)
    label_of = {q: lab for q, lab, _ in QUANTITIES}
    for q, lim in MAP_QUANTITIES.items():
        plot_point_maps(table, labels, planes, lambda t, lab, q=q: t[f"{lab}:{q}"] - t[q],
                        out_dir / f"aij_wake_diff_{q}.png", limit=lim,
                        cbar_label=f"model - tunnel, {label_of[q]}",
                        title=f"AIJ Case H wake flow: model - wind tunnel ({T_START:.0f}-{T_END:.0f} s); "
                              "red = model higher; open circles: no model value")
    with pd.option_context("display.width", 160, "display.float_format", "{:.3f}".format):
        print(scores_df[["case", "plane", "quantity", "n", "q", "FAC2", "FB", "NMSE"]].to_string(index=False))
    write_manifest(out_dir, set_name, runs, inputs={k: wind_dir(paths, r) for k, r in runs.items()})


def plot_vertical(table, labels, save):
    """Vertical profiles in the centre plane y/H = 0 at PROFILE_X_H: tunnel points, model lines (at the AIJ
    heights); one row per quantity of PROFILE_QUANTITIES."""
    d = table[table["plane"] == XZ_PLANE[0]]
    label_of = {q: lab for q, lab, _ in QUANTITIES}
    fig, axes = plt.subplots(len(PROFILE_QUANTITIES), len(PROFILE_X_H),
                             figsize=(2.9 * len(PROFILE_X_H), 3.0 * len(PROFILE_QUANTITIES)),
                             sharey=True, squeeze=False)
    for r, q in enumerate(PROFILE_QUANTITIES):
        for c, xh in enumerate(PROFILE_X_H):
            ax = axes[r][c]
            g = d[np.isclose(d["x_H"], xh)].sort_values("z_H")
            ax.plot(g[q], g["z_H"], "ko", ms=4, label="AIJ wind tunnel")
            for lab in labels:
                ax.plot(g[f"{lab}:{q}"], g["z_H"], "-", lw=1.5, label=lab)
            ax.axhline(1.0, color="0.6", lw=0.8, ls="--")
            if q != "k_uH2":
                ax.axvline(0.0, color="0.6", lw=0.8)
            ax.set_xlabel(label_of[q])
            if r == 0:
                ax.set_title(f"x/H = {xh:g}")
            ax.grid(True, linestyle=":", alpha=0.5)
        axes[r][0].set_ylabel("z/H")
    axes[0][0].legend(frameon=False, fontsize=8)
    fig.suptitle("AIJ Case H, centre plane y/H = 0 (dashed: roof height)", fontsize=10)
    fig.tight_layout()
    fig.savefig(save, dpi=200)
    plt.close(fig)
    print(f"[SUCCESS] Figure saved to: {save}")


def plot_scatter(table, labels, save):
    """Model vs tunnel at every point for u, w, u_rms and k, coloured by plane; one row per run."""
    qs = ["u_uH", "w_uH", "urms_uH", "k_uH2"]
    label_of = {q: lab for q, lab, _ in QUANTITIES}
    fig, axes = plt.subplots(len(labels), len(qs), figsize=(3.3 * len(qs), 3.3 * len(labels)), squeeze=False)
    for r, lab in enumerate(labels):
        for c, q in enumerate(qs):
            ax = axes[r][c]
            for plane, g in table.groupby("plane"):
                ax.plot(g[q], g[f"{lab}:{q}"], ".", ms=4, alpha=0.7, label=plane)
            v = np.concatenate([table[q].to_numpy(float), table[f"{lab}:{q}"].to_numpy(float)])
            lo, hi = np.nanmin(v), np.nanmax(v)
            ax.plot([lo, hi], [lo, hi], "k-", lw=1)
            ax.set_xlabel(f"AIJ {label_of[q]}")
            ax.set_ylabel(f"model {label_of[q]}")
            ax.set_title(lab, fontsize=9)
            ax.grid(True, linestyle=":", alpha=0.5)
    axes[0][0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(save, dpi=200)
    plt.close(fig)
    print(f"[SUCCESS] Figure saved to: {save}")


if __name__ == "__main__":
    main()
