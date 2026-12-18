"""Post-processing plots for Phase 2 3D BYD Blade cases: mid-plane X-Z slice
and centreline temperature profile along the cell length."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_phase2 import (
    CASES, OUT_DIR, read_internal_scalar, read_internal_vector,
    mesh_time_dirs, region_field_path,
)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(13, 7.4),
                             gridspec_kw={"height_ratios": [1.25, 1.0]})
    for col, label in enumerate(["1C", "3C"]):
        case = CASES[label]
        times = mesh_time_dirs(case, "battery_cells")
        t, tname = times[-1]
        T = read_internal_scalar(region_field_path(case, tname, "battery_cells", "T"))
        C = read_internal_vector(region_field_path(case, "0", "battery_cells", "C")) * 1000.0
        V = read_internal_scalar(region_field_path(case, "0", "battery_cells", "V"))

        # X-Z mid-plane slice through thickness (Y = 6.75 mm)
        sel = np.abs(C[:, 1] - 6.75) < 0.75
        ax = axes[0, col]
        sc = ax.scatter(C[sel, 0], C[sel, 2], c=T[sel], s=5.0, cmap="turbo",
                        vmin=float(T.min()), vmax=float(T.max()), linewidths=0)
        # representative hot-core centroid = centroid of top 1% cells
        thresh = np.quantile(T, 0.99)
        hsel = T >= thresh
        vv = V[hsel]
        cen = (C[hsel] * vv[:, None]).sum(0) / vv.sum()
        ax.plot(cen[0], cen[2], marker="*", color="white", mec="black", ms=14, label="hot-core centroid")
        ax.set_title(f"{label}, t = {t:.0f} s: mid-plane slice (Y = 6.75 mm)\n"
                     f"Tmax = {T.max():.2f} K, Tmin = {T.min():.2f} K", fontsize=10)
        ax.set_xlabel("X (mm)")
        ax.set_ylabel("Z (mm)")
        ax.set_aspect("equal")
        ax.legend(fontsize=7, loc="upper right")
        cb = fig.colorbar(sc, ax=ax, shrink=0.9)
        cb.set_label("T (K)")

        # Centreline profile along X (mid-thickness, near Z = 45 mm)
        ax2 = axes[1, col]
        band = (np.abs(C[:, 1] - 6.75) < 1.5) & (np.abs(C[:, 2] - 45.0) < 5.0)
        edges = np.arange(0.0, 961.0, 20.0)
        bx, by = [], []
        for e0, e1 in zip(edges[:-1], edges[1:]):
            s = band & (C[:, 0] >= e0) & (C[:, 0] < e1)
            if s.any():
                bx.append(0.5 * (e0 + e1))
                by.append(float((T[s] * V[s]).sum() / V[s].sum()))
        ax2.plot(bx, by, "-o", ms=3, color="tab:red", label="centreline T")
        ax2.axhline(float(T.max()), color="gray", ls="--", lw=1, label=f"Tmax = {T.max():.2f} K")
        ax2.axhline(float(T.min()), color="gray", ls=":", lw=1, label=f"Tmin = {T.min():.2f} K")
        ax2.set_title(f"{label}: temperature along cell length (mid-thickness)", fontsize=10)
        ax2.set_xlabel("X (mm)")
        ax2.set_ylabel("T (K)")
        ax2.grid(alpha=0.3)
        ax2.legend(fontsize=7, loc="lower center")

    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase2_temperature_slices.png")
    fig.savefig(out, dpi=170)
    plt.close(fig)
    print("Wrote", out)


if __name__ == "__main__":
    main()
