"""
AIJ Case H (one 1:1:2 building, isothermal, tracer gas from a ground source behind it): the wind-tunnel data
and its position in our LBM-city case (LBM-city cases/aij_caseh_640x352x192*).

Data: validation_data/aij_case_h/*.csv, made from the AIJ spreadsheet CaseHIso_1_1_2.xlsx by
tools/aij_xlsx_to_csv.py (values unchanged). All quantities are normalised as in the spreadsheet:
velocities by u_H (approach-flow u at the building height H), concentration by C0 = c_gas q / (u_H H^2), so
c/C0 = c u_H H^2 / Q for a release of Q per second (the AIJ normalisation; kaka's plan 2026-11-24).
Coordinates: x/H = 0 at the leeward wall of the building, y/H = 0 on its centre line, z/H = 0 at the ground;
the building spans x/H -0.5 to 0 and y/H -0.25 to 0.25 (from the measurement layout, no points inside it);
the source is on the ground at x/H = 0.25, y/H = 0.

Our case (LBM-city make_map.py of aij_caseh_640x352x192_flow): H = 64 m (32 cells of 2 m), the leeward wall at
x = 544 m, the centre line at y = 352 m, so x = 544 + 64 x/H, y = 352 + 64 y/H, z = 64 z/H [m].
"""
from pathlib import Path

import pandas as pd

DATA_DIR = Path(__file__).resolve().parents[1] / "validation_data" / "aij_case_h"
PLANES = {"y0": "plane_y0.csv", "z0.0625": "plane_z0.0625.csv", "z0.25": "plane_z0.25.csv",
          "z0.5": "plane_z0.5.csv"}

# Our LBM-city case
H_MODEL = 64.0          # building height [m]
X_LEEWARD = 544.0       # x of the leeward wall [m]
Y_CENTRE = 352.0        # y of the building centre line [m]


def to_model(df, h=H_MODEL, x0=X_LEEWARD, y0=Y_CENTRE):
    """Add model coordinates x, y, z [m] from the normalised x_H, y_H, z_H columns (a copy)."""
    out = df.copy()
    out["x"] = x0 + h * out["x_H"]
    out["y"] = y0 + h * out["y_H"]
    out["z"] = h * out["z_H"]
    return out


def read_inflow(data_dir=DATA_DIR):
    """Approach-flow profile at x/H = -2.465, y/H = 0: 17 heights z/H 0.05-3, velocities / u_H, k / u_H^2.

    Columns: z_H, u_uH, v_uH, w_uH, urms_uH, vrms_uH, wrms_uH, uw_uH2 (<u'w'>), uv_uH2, k_uH2, ... plus x, y, z [m].
    """
    return to_model(pd.read_csv(Path(data_dir) / "inflow.csv"))


def read_planes(planes=None, data_dir=DATA_DIR):
    """Measurement points of the planes (keys of PLANES; default all) in one table with a 'plane' column.

    Each point has mean velocities (u_uH ...), rms, k_uH2 and, where measured, the mean concentration c_C0 and
    its standard deviation sigma_c_C0 (empty for about 5 % of the points). Plus x, y, z [m].
    """
    frames = [pd.read_csv(Path(data_dir) / PLANES[p]).assign(plane=p) for p in (planes or PLANES)]
    df = pd.concat(frames, ignore_index=True).dropna(subset=["x_H", "y_H", "z_H"]).reset_index(drop=True)
    return to_model(df)
