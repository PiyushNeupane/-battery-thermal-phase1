"""Post-process Phase 2 3D BYD Blade cell OpenFOAM cases.

Reads OpenFOAM ascii volScalarField/volVectorField files directly from the
WSL case directory (via \\\\wsl.localhost\\Ubuntu\\...), computes temperature
statistics, hotspot locations, energy-balance check, CSV tables and plots.
No pandas dependency.
"""
import os
import re
import json
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WSL_ROOT = r"\\wsl.localhost\Ubuntu\home\piyush_neupne00\OpenFOAM\battery_project"
CASES = {
    "1C": os.path.join(WSL_ROOT, "phase2_3d_1C"),
    "3C": os.path.join(WSL_ROOT, "phase2_3d_3C"),
}
OUT_DIR = r"C:\Users\zxar0\OneDrive\Desktop\4thYear\Battery_papers\battery_project\phase2_results"
REGIONS = ["battery_cells", "tab_pos", "tab_neg"]
PROPS = {
    # rho [kg/m3], cp [J/kgK], k [W/mK]
    "battery_cells": dict(rho=3340.0, cp=1050.0, k=2.0),
    "tab_pos": dict(rho=2719.0, cp=871.0, k=202.4),
    "tab_neg": dict(rho=8960.0, cp=385.0, k=400.0),
}
V_BODY = 0.0011664  # m3, 960 x 90 x 13.5 mm
R_ASSUMED = 0.4e-3  # ohm
I_BY_C = {"1C": 202.0, "3C": 606.0}
Q_VOL = {k: (I ** 2 * R_ASSUMED) / V_BODY for k, I in I_BY_C.items()}
T0 = 300.0


def read_internal_scalar(path):
    with open(path, "r", errors="ignore") as fh:
        text = fh.read()
    idx = text.find("internalField")
    if idx < 0:
        raise ValueError(f"internalField not found in {path}")
    tail = text[idx:]
    m = re.search(r"internalField\s+uniform\s+([-+0-9.eE]+)\s*;", tail)
    if m:
        return np.array([float(m.group(1))])
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", tail, re.S)
    if not m:
        raise ValueError(f"Cannot parse scalar internalField in {path}")
    n = int(m.group(1))
    vals = np.array([float(x) for x in m.group(2).split()], dtype=float)
    if vals.size != n:
        raise ValueError(f"Parsed {vals.size} scalars, expected {n}: {path}")
    return vals


def read_internal_vector(path):
    with open(path, "r", errors="ignore") as fh:
        text = fh.read()
    idx = text.find("internalField")
    if idx < 0:
        raise ValueError(f"internalField not found in {path}")
    tail = text[idx:]
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;", tail, re.S)
    if not m:
        m = re.search(r"internalField\s+uniform\s+\(([^)]*)\)\s*;", tail)
        if m:
            return np.array([[float(x) for x in m.group(1).split()]])
        raise ValueError(f"Cannot parse vector internalField in {path}")
    n = int(m.group(1))
    rows = re.findall(r"\(([^()]*)\)", m.group(2))
    arr = np.array([[float(x) for x in r.split()] for r in rows], dtype=float)
    if arr.shape != (n, 3):
        raise ValueError(f"Expected {(n, 3)}, got {arr.shape} in {path}")
    return arr


def mesh_time_dirs(case_dir, region="battery_cells"):
    times = []
    for name in os.listdir(case_dir):
        if not re.fullmatch(r"[0-9]+(\.[0-9]+)?", name):
            continue
        tdir = os.path.join(case_dir, name)
        if not os.path.isdir(tdir):
            continue
        if os.path.exists(os.path.join(tdir, region, "T")) or os.path.exists(os.path.join(tdir, "T")):
            times.append((float(name), name))
    times.sort()
    return times


def region_field_path(case_dir, tname, region, field):
    p = os.path.join(case_dir, tname, region, field)
    if os.path.exists(p):
        return p
    return os.path.join(case_dir, tname, field)


def load_mesh_data(case_dir):
    data = {}
    for reg in REGIONS:
        cpath = region_field_path(case_dir, "0", reg, "C")
        vpath = region_field_path(case_dir, "0", reg, "V")
        if not os.path.exists(cpath) or not os.path.exists(vpath):
            raise FileNotFoundError(f"Missing C/V for {reg}: {cpath}, {vpath}")
        data[reg] = {"C": read_internal_vector(cpath), "V": read_internal_scalar(vpath)}
        V = data[reg]["V"]
        print(f"{os.path.basename(case_dir)} / {reg}: cells={V.size}, volume={V.sum():.9e} m3")
    return data


def analyze_case(label, case_dir, mesh_data):
    times = mesh_time_dirs(case_dir, "battery_cells")
    rows = []
    domain_rows = []
    V_b = mesh_data["battery_cells"]["V"].sum()
    heat_cap = sum(PROPS[r]["rho"] * PROPS[r]["cp"] * mesh_data[r]["V"].sum() for r in REGIONS)
    Q_total = Q_VOL[label] * V_b
    print(f"{label}: times={[t for t, _ in times]} Q_total={Q_total:.4f} W, Cth={heat_cap:.3f} J/K")

    for t, tname in times:
        T_by_reg = {}
        energy = 0.0
        cap = 0.0
        for reg in REGIONS:
            T = read_internal_scalar(region_field_path(case_dir, tname, reg, "T"))
            V = mesh_data[reg]["V"]
            C = mesh_data[reg]["C"]
            if T.size == 1:
                T = np.full(V.shape, float(T[0]))
            if T.shape != V.shape:
                raise ValueError(f"{label} {tname} {reg}: T {T.shape} vs V {V.shape}")
            T_by_reg[reg] = T
            imax = int(np.argmax(T))
            imin = int(np.argmin(T))
            Tavg = float(np.sum(T * V) / np.sum(V))
            rows.append({
                "case": label,
                "time_s": t,
                "region": reg,
                "T_min_K": float(T[imin]),
                "T_max_K": float(T[imax]),
                "T_mean_K": Tavg,
                "T_max_x_mm": float(C[imax, 0] * 1000.0),
                "T_max_y_mm": float(C[imax, 1] * 1000.0),
                "T_max_z_mm": float(C[imax, 2] * 1000.0),
                "T_min_x_mm": float(C[imin, 0] * 1000.0),
                "T_min_y_mm": float(C[imin, 1] * 1000.0),
                "T_min_z_mm": float(C[imin, 2] * 1000.0),
            })
            rc = PROPS[reg]["rho"] * PROPS[reg]["cp"]
            energy += rc * float(np.sum(T * V))
            cap += rc * float(np.sum(V))

        T_domain_mean = energy / cap
        T_expected = T0 + Q_total * t / heat_cap
        Tb = T_by_reg["battery_cells"]
        Cb = mesh_data["battery_cells"]["C"]
        Vb = mesh_data["battery_cells"]["V"]
        ib = int(np.argmax(Tb))
        # Representative hot-spot: volume-weighted centroid and X-extent of the
        # hottest plateau (all cells within 1e-6 K of battery Tmax).
        hot_sel = Tb >= Tb.max() - 1e-6
        hot_c = (Cb[hot_sel] * Vb[hot_sel, None]).sum(0) / Vb[hot_sel].sum()
        domain_rows.append({
            "case": label,
            "time_s": t,
            "T_domain_mean_K": T_domain_mean,
            "T_domain_mean_expected_K": T_expected,
            "energy_balance_error_K": T_domain_mean - T_expected,
            "battery_T_min_K": float(Tb.min()),
            "battery_T_max_K": float(Tb.max()),
            "battery_T_mean_K": float(np.sum(Tb * Vb) / V_b),
            "battery_Tmax_cell_x_mm": float(Cb[ib, 0] * 1000.0),
            "battery_Tmax_cell_y_mm": float(Cb[ib, 1] * 1000.0),
            "battery_Tmax_cell_z_mm": float(Cb[ib, 2] * 1000.0),
            "hotcore_centroid_x_mm": float(hot_c[0] * 1000.0),
            "hotcore_centroid_y_mm": float(hot_c[1] * 1000.0),
            "hotcore_centroid_z_mm": float(hot_c[2] * 1000.0),
            "hotcore_volume_fraction": float(Vb[hot_sel].sum() / V_b),
            "hotcore_x_min_mm": float(Cb[hot_sel, 0].min() * 1000.0),
            "hotcore_x_max_mm": float(Cb[hot_sel, 0].max() * 1000.0),
            "tab_pos_T_mean_K": float(np.sum(T_by_reg["tab_pos"] * mesh_data["tab_pos"]["V"]) / mesh_data["tab_pos"]["V"].sum()),
            "tab_neg_T_mean_K": float(np.sum(T_by_reg["tab_neg"] * mesh_data["tab_neg"]["V"]) / mesh_data["tab_neg"]["V"].sum()),
            "battery_deltaT_K": float(Tb.max() - Tb.min()),
        })
    return rows, domain_rows


def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    all_region = []
    all_domain = []
    for label, case_dir in CASES.items():
        if not os.path.isdir(case_dir):
            print("Missing case", case_dir)
            continue
        mesh_data = load_mesh_data(case_dir)
        dfr, dfd = analyze_case(label, case_dir, mesh_data)
        all_region.extend(dfr)
        all_domain.extend(dfd)
    write_csv(os.path.join(OUT_DIR, "phase2_region_temperature_history.csv"), all_region)
    write_csv(os.path.join(OUT_DIR, "phase2_battery_hotspot_history.csv"), all_domain)
    print("\n=== Domain / hotspot summary ===")
    for r in all_domain:
        print(f"{r['case']} t={r['time_s']:6.0f}s Tmax={r['battery_T_max_K']:.4f} "
              f"Tmean={r['battery_T_mean_K']:.4f} Tmin={r['battery_T_min_K']:.4f} "
              f"dT={r['battery_deltaT_K']:.4f} "
              f"hotcore=({r['hotcore_centroid_x_mm']:.1f},"
              f"{r['hotcore_centroid_y_mm']:.1f},{r['hotcore_centroid_z_mm']:.1f}) mm "
              f"frac={r['hotcore_volume_fraction']:.3f} "
              f"Eerr={r['energy_balance_error_K']:.2e} K")

    # Plots
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, label in zip(axes, ["1C", "3C"]):
        d = [r for r in all_domain if r["case"] == label]
        if not d:
            continue
        t = [r["time_s"] for r in d]
        ax.plot(t, [r["battery_T_max_K"] for r in d], "r-o", ms=3, label="battery max")
        ax.plot(t, [r["battery_T_mean_K"] for r in d], "k-s", ms=3, label="battery mean")
        ax.plot(t, [r["battery_T_min_K"] for r in d], "b-o", ms=3, label="battery min")
        ax.plot(t, [r["T_domain_mean_expected_K"] for r in d], "k--", lw=1, label="analytic domain mean")
        ax.plot(t, [r["tab_pos_T_mean_K"] for r in d], "g-^", ms=3, label="Al tab mean")
        ax.plot(t, [r["tab_neg_T_mean_K"] for r in d], "m-v", ms=3, label="Cu tab mean")
        ax.set_title(f"BYD Blade 202 Ah - {label} adiabatic")
        ax.set_xlabel("time (s)")
        ax.set_ylabel("temperature (K)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "phase2_temperature_history.png"), dpi=150)
    plt.close(fig)

    summary = {}
    for label in ["1C", "3C"]:
        d = [r for r in all_domain if r["case"] == label]
        if not d:
            continue
        last = d[-1]
        summary[label] = {
            "t_end_s": float(last["time_s"]),
            "battery_T_max_K": float(last["battery_T_max_K"]),
            "battery_T_mean_K": float(last["battery_T_mean_K"]),
            "battery_T_min_K": float(last["battery_T_min_K"]),
            "hotspot_mm": [float(last["hotcore_centroid_x_mm"]), float(last["hotcore_centroid_y_mm"]), float(last["hotcore_centroid_z_mm"])],
            "hottest_cell_mm": [float(last["battery_Tmax_cell_x_mm"]), float(last["battery_Tmax_cell_y_mm"]), float(last["battery_Tmax_cell_z_mm"])],
            "hotcore_volume_fraction": float(last["hotcore_volume_fraction"]),
            "hotcore_x_extent_mm": [float(last["hotcore_x_min_mm"]), float(last["hotcore_x_max_mm"])],
            "tab_pos_T_mean_K": float(last["tab_pos_T_mean_K"]),
            "tab_neg_T_mean_K": float(last["tab_neg_T_mean_K"]),
            "analytic_mean_K": float(last["T_domain_mean_expected_K"]),
            "energy_balance_error_K": float(last["energy_balance_error_K"]),
            "battery_deltaT_K": float(last["battery_deltaT_K"]),
            "Q_vol_W_m3": float(Q_VOL[label]),
        }
    with open(os.path.join(OUT_DIR, "phase2_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print("\nSummary JSON:")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
