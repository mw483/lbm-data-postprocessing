"""
AIJ Case H: the model's approach-flow profile against the wind tunnel's (sheet "inflow"), every run of a run set.

What it measures: the mean wind and turbulence profile the building sees, u/u_H, u_rms/u_H, v_rms/u_H,
  w_rms/u_H, <u'w'>/u_H^2 and k/u_H^2 against height z/H, and how close each is to the wind tunnel.
Why: validation against a published wind-tunnel experiment (AIJ Case H, Tominaga et al. 2008 [U]); the
  concentration test (compare_aij_concentration.py) only means something if the boundary layer that carries
  the gas is the right one. Scored with the hit rate q, FAC2, FB and NMSE as Han et al. (2020) scored their
  LBM against the same kind of data (physics_core/validation_metrics.py).
Reference: AIJ sheet "inflow", 17 heights at x/H = -2.465, y/H = 0 (x = 386 m in our case). Acceptance
  (Han 2020, our note): q > 0.66, FAC2 > 0.5, |FB| < 0.3, NMSE < 4.
Units and sample: velocities / u_H, stresses and k / u_H^2, height / H (H = 64 m); u_H = model plane-mean U at
  H. The model profile is the mean of the solver's prof*.csv (each a mean over the whole xy plane and over a
  100 s window) over the windows ending in (T_START, T_END], so its rms include the spatial variation over
  the plane (building wake, cube fetch) as well as the time fluctuation: expect them somewhat above a pure
  time rms at x/H = -2.465 (kaka 2026-11-26 chose the plane mean; the wind is not the focus).

Run:  python scripts/compare_aij_inflow.py --set aij_caseh_wm
Writes <figures>/<set>/aij_inflow/: aij_inflow_profiles.png, aij_inflow_points.csv (model at the AIJ heights),
aij_inflow_scores.csv, runs.yaml.
"""
import pandas as pd

from data_loaders.aij_case_h import H_MODEL, read_inflow
from data_loaders.lbm_output import period_mean_profile
from data_loaders.local_paths import load_local_paths, wind_dir
from data_loaders.run_sets import parse_set_args, set_output_dir, write_manifest
from physics_core.aij_normalise import at_heights, normalised_profile
from physics_core.validation_metrics import HAN2020_LIMITS, passes, scores
from plotting_core.profile_plots import plot_profile_grid

# =============================================================================
# Settings
# =============================================================================
T_START, T_END = 1200.0, 2400.0     # [s] averaging period: windows ending after T_START up to T_END (kaka 2026-11-27)
H = H_MODEL                         # building height [m]
ZMAX_H = 3.0                        # top of the plots, z/H (the inflow sheet goes to z/H = 3)
# (column, axis label, hit-rate absolute tolerance W; Han 2020: 0.03 for velocities, 0.003 for k)
QUANTITIES = [
    ("u_uH", r"$u/u_H$", 0.03),
    ("urms_uH", r"$u_{rms}/u_H$", 0.03),
    ("vrms_uH", r"$v_{rms}/u_H$", 0.03),
    ("wrms_uH", r"$w_{rms}/u_H$", 0.03),
    ("uw_uH2", r"$\langle u'w'\rangle/u_H^2$", 0.003),
    ("k_uH2", r"$k/u_H^2$", 0.003),
]
D_REL = 0.25                        # hit-rate relative tolerance (Han 2020)
# AIJ column compared with a model column, where the names differ. The sheet has two shear stresses:
# "uwR/uH^2" (about +0.02 at z/H 1) and "uw_wR/uH^2" (about -0.013); the second has the sign of <u'w'> in a
# boundary layer, so it is used. Which probe each comes from is not documented in the sheet [U].
AIJ_COLUMN = {"uw_uH2": "uw_w_uH2"}


def main():
    set_name, runs = parse_set_args(__doc__)
    paths = load_local_paths()
    out_dir = set_output_dir(paths, set_name, "aij_inflow")
    aij = read_inflow()
    cols = [q for q, _, _ in QUANTITIES]

    profiles = {}
    points, score_rows = [], []
    for label, run in runs.items():
        prof, times = period_mean_profile(wind_dir(paths, run), T_START, T_END)
        norm, u_h = normalised_profile(prof, H)
        print(f"{label}: {len(times)} windows ending {times[0]:.0f}-{times[-1]:.0f} s, u_H = {u_h:.3f} m/s")
        profiles[label] = norm[norm["z_H"] <= ZMAX_H + 0.5].rename(columns={"z_H": "z", "z": "z_m"})
        at = at_heights(norm, aij["z_H"], cols + ["k_sgs_uH2"])
        points.append(at.assign(case=label, u_H=u_h))
        for q, _, w in QUANTITIES:
            s = scores(aij[AIJ_COLUMN.get(q, q)], at[q], d=D_REL, w=w)
            ok = passes(s, HAN2020_LIMITS)
            score_rows.append({"case": label, "quantity": q, **s, **{f"pass_{k}": v for k, v in ok.items()}})

    table = pd.DataFrame(score_rows)
    table.to_csv(out_dir / "aij_inflow_scores.csv", index=False)
    aij_out = pd.DataFrame({"z_H": aij["z_H"], **{q: aij[AIJ_COLUMN.get(q, q)] for q in cols}}).assign(case="AIJ")
    pd.concat([aij_out] + points, ignore_index=True).to_csv(out_dir / "aij_inflow_points.csv", index=False)

    refs = {q: (aij[AIJ_COLUMN.get(q, q)].to_numpy(), aij["z_H"].to_numpy(), "AIJ wind tunnel") for q in cols}
    rows = [[(q, lab) for q, lab, _ in QUANTITIES[:3]], [(q, lab) for q, lab, _ in QUANTITIES[3:]]]
    save = out_dir / "aij_inflow_profiles.png"
    plot_profile_grid(profiles, rows, save, ylabel="z/H", zmax=ZMAX_H, references=refs,
                      title=f"AIJ Case H approach flow: model plane mean ({T_START:.0f}-{T_END:.0f} s) "
                            f"vs wind tunnel x/H = -2.465")
    print(f"[SUCCESS] Figure saved to: {save}")
    with pd.option_context("display.width", 160, "display.float_format", "{:.3f}".format):
        print(table[["case", "quantity", "n", "q", "FAC2", "FB", "NMSE"]].to_string(index=False))
    write_manifest(out_dir, set_name, runs, inputs={k: wind_dir(paths, r) for k, r in runs.items()})


if __name__ == "__main__":
    main()
