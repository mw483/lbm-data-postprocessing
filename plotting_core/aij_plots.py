"""
Maps of the AIJ Case H measurement points (data_loaders/aij_case_h.py), shared by scripts/compare_aij_*.py.

plot_point_maps: one panel per run (rows) and plane (columns), each AIJ point a dot coloured by a value
(e.g. log10 model/tunnel, or model - tunnel), with a diverging colour map centred on 0 and the outline of the
building. Horizontal planes are drawn in (x/H, y/H), the vertical centre plane y0 in (x/H, z/H).
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

# Building of Case H in AIJ units: x/H -0.5 to 0 (0 = leeward wall), y/H -0.25 to 0.25, z/H 0 to 1
BUILDING_X = (-0.5, 0.0)
BUILDING_Y = (-0.25, 0.25)
BUILDING_Z = (0.0, 1.0)
PLANE_TITLES = {"y0": "y/H = 0 (vertical)", "z0.0625": "z/H = 0.0625", "z0.25": "z/H = 0.25", "z0.5": "z/H = 0.5"}


def plot_point_maps(table, labels, planes, value, save, *, limit, cbar_label, title, cmap="RdBu_r"):
    """table: one row per point with plane, x_H, y_H, z_H; value(table, label) -> array aligned with table.
    Colours are clipped to +-limit; NaN points are drawn as open grey circles."""
    fig, axes = plt.subplots(len(labels), len(planes), figsize=(3.6 * len(planes), 2.9 * len(labels)),
                             squeeze=False, constrained_layout=True)
    mappable = None
    for r, lab in enumerate(labels):
        v_all = np.asarray(value(table, lab), dtype=float)
        for c, plane in enumerate(planes):
            ax = axes[r][c]
            sel = (table["plane"] == plane).to_numpy()
            vertical = plane == "y0"
            x = table.loc[sel, "x_H"].to_numpy()
            y = table.loc[sel, "z_H" if vertical else "y_H"].to_numpy()
            v = v_all[sel]
            ok = np.isfinite(v)
            ax.scatter(x[~ok], y[~ok], s=14, facecolors="none", edgecolors="0.6", linewidths=0.8)
            mappable = ax.scatter(x[ok], y[ok], c=np.clip(v[ok], -limit, limit), s=18, cmap=cmap,
                                  vmin=-limit, vmax=limit, edgecolors="0.3", linewidths=0.3)
            by = BUILDING_Z if vertical else BUILDING_Y
            ax.add_patch(Rectangle((BUILDING_X[0], by[0]), BUILDING_X[1] - BUILDING_X[0], by[1] - by[0],
                                   facecolor="0.85", edgecolor="0.3", lw=0.8, zorder=0))
            ax.plot(0.25, 0.0, marker="*", color="k", ms=7, zorder=3)      # source, ground at x/H 0.25
            ax.set_aspect("equal")
            ax.set_xlabel("x/H")
            ax.set_ylabel("z/H" if vertical else "y/H")
            ax.set_title(f"{lab}: {PLANE_TITLES.get(plane, plane)}", fontsize=9)
            ax.grid(True, linestyle=":", alpha=0.4)
    fig.colorbar(mappable, ax=axes, shrink=0.8, label=cbar_label, extend="both")
    fig.suptitle(title, fontsize=10)
    fig.savefig(save, dpi=200)
    plt.close(fig)
    print(f"[SUCCESS] Figure saved to: {save}")
