"""Post-process the Phase 3 6-cell Blade sub-pack + cold-plate CHT cases.

Reads the OpenFOAM v2412 ascii fields of phase3_6cell_1C and phase3_6cell_3C
through \\\\wsl.localhost\\Ubuntu and computes, for every written time:

  - cells region: volume-weighted min/mean/max T, hot-spot location, zone
    A/B/C means and per-cell (six cells along Y) mean/max/min T;
  - plate region: overall, cold-plate (z < 0) and side-plate mean T;
  - coolant region: volume mean/max/min, flux-weighted outlet temperature,
    advective heat removal Q_out = cp * sum(phi_out * (T - Tin));
  - ambient convective loss q_amb = h * sum(A_f * (T_f - Ta)) over the
    `ambient` patches of the cells and plate regions;
  - electrical heat generation P_gen(t) from the same calibrated 3-zone
    q(t) table + cover source used to set up the cases;
  - stored sensible energy and a cumulative energy balance:
        E_stored(t) = int_0^t P_gen dt - int_0^t (Q_out + Q_amb) dt.

Outputs (phase3_sim/results): history CSV/JSON per case, summary_phase3.json,
energy_balance_phase3.csv, and PNG plots.
"""
import os
import re
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(HERE, "results")
WSL_ROOT = r"\\wsl.localhost\Ubuntu\home\piyush_neupne00\OpenFOAM\battery_project\phase3_sim"
CASES = {
    "1C": os.path.join(WSL_ROOT, "phase3_6cell_1C"),
    "3C": os.path.join(WSL_ROOT, "phase3_6cell_3C"),
}
CFG = {
    "1C": dict(current=400.0, q_scale=4.0, t_points=[0.0, 900.0, 1800.0, 2700.0, 3528.0, 3600.0],
               end=3600.0),
    "3C": dict(current=1200.0, q_scale=36.0, t_points=[0.0, 300.0, 600.0, 900.0, 1176.0, 1200.0],
               end=1200.0),
}
# Phase 2 calibrated heat source (W/m3 for 0.5C; identical to setup_phase3_case.py)
R_COVER_OHM = 2.169578860750657e-05
Q_ZONES = {
    "0.25": {"A": 2794.785, "B": 2711.684, "C": 2801.584},
    "0.50": {"A": 1456.748, "B": 1447.962, "C": 1469.006},
    "0.75": {"A": 3693.907, "B": 3821.335, "C": 3693.104},
    "0.98": {"A": 5768.551, "B": 8077.049, "C": 5768.955},
}
DOD_POINTS = ["0.25", "0.25", "0.50", "0.75", "0.98", "0.98"]
RHO_CELL, CP_CELL = 3340.0, 1050.0
RHO_AL, CP_AL = 2719.0, 871.0
RHO_W, CP_W = 997.0, 4180.0
T_SOLID0 = 300.15
T_COOL_IN = 298.15
H_EXT = 13.0
N_CELLS = 6
Y_EDGES = [-0.10, -0.06, -0.03, 0.0, 0.03, 0.06, 0.10]  # six cells along Y


# --------------------------------------------------------------------------
# OpenFOAM ascii parsing
# --------------------------------------------------------------------------
def read_internal_scalar(path):
    with open(path, "r", errors="ignore") as fh:
        text = fh.read()
    m = re.search(r"internalField\s+uniform\s+([-+0-9.eE]+)\s*;", text)
    if m:
        return np.array([float(m.group(1))])
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)\s*;",
                  text, re.S)
    if not m:
        raise ValueError("cannot parse internalField in " + path)
    vals = np.array(m.group(2).split(), dtype=float)
    if vals.size != int(m.group(1)):
        raise ValueError(f"scalar count {vals.size} != {m.group(1)} in {path}")
    return vals


def read_internal_vector(path):
    with open(path, "r", errors="ignore") as fh:
        text = fh.read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;",
                  text, re.S)
    if not m:
        m = re.search(r"internalField\s+uniform\s+\(([^)]*)\)\s*;", text)
        if m:
            return np.array([[float(x) for x in m.group(1).split()]])
        raise ValueError("cannot parse vector internalField in " + path)
    rows = re.findall(r"\(([^()]*)\)", m.group(2))
    arr = np.array([[float(x) for x in r.split()] for r in rows])
    if arr.shape != (int(m.group(1)), 3):
        raise ValueError(f"vector shape {arr.shape} != ({m.group(1)},3) in {path}")
    return arr


def extract_patch_block(text, patch):
    bf = text.find("boundaryField")
    if bf < 0:
        raise ValueError("no boundaryField")
    m = re.search(r"\n[ \t]*" + re.escape(patch) + r"[ \t]*\n[ \t]*\{", text[bf:])
    if not m:
        raise ValueError(f"patch {patch} not found")
    start = bf + m.end() - 1
    depth = 0
    i = start
    while i < len(text):
        c = text[i]
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1:i]
        i += 1
    raise ValueError("unbalanced braces")


def read_patch_entry(text, patch, entry="value"):
    block = extract_patch_block(text, patch)
    m = re.search(r"(?m)^[ \t]*" + re.escape(entry) +
                  r"\s+(nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)|uniform\s+([-+0-9.eE]+))\s*;",
                  block, re.S)
    if not m:
        raise ValueError(f"entry {entry} not found in patch {patch}")
    if m.group(2):
        vals = np.array(m.group(3).split(), dtype=float)
        if vals.size != int(m.group(2)):
            raise ValueError(f"patch scalar count {vals.size} != {m.group(2)}")
        return vals
    return np.array([float(m.group(4))])


def read_internal_scalar_from_text(text):
    m = re.search(r"internalField\s+uniform\s+([-+0-9.eE]+)\s*;", text)
    if m:
        return np.array([float(m.group(1))])
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)\s*;",
                  text, re.S)
    return np.array(m.group(2).split(), dtype=float)


# --------------------------------------------------------------------------
# Mesh geometry
# --------------------------------------------------------------------------
def read_mesh_points(case_dir, region):
    pm = os.path.join(case_dir, "constant", region, "polyMesh")
    with open(os.path.join(pm, "points"), "r", errors="ignore") as fh:
        ptxt = fh.read()
    ip = ptxt.find("\n(")
    p1 = ptxt.rfind(")")
    pts = np.array([[float(v) for v in row.split()]
                    for row in re.findall(r"\(([^()]+)\)", ptxt[ip + 1:p1])])
    return pts


def read_patch_geometry(case_dir, region, patch):
    """Face centres and areas of one boundary patch (for ambient flux)."""
    pm = os.path.join(case_dir, "constant", region, "polyMesh")
    with open(os.path.join(pm, "boundary"), "r", errors="ignore") as fh:
        btxt = fh.read()
    mb = re.search(r"\n[ \t]*" + re.escape(patch) + r"[ \t]*\n[ \t]*\{(.*?)\}", btxt, re.S)
    blk = mb.group(1)
    nfaces = int(re.search(r"nFaces\s+(\d+)", blk).group(1))
    start = int(re.search(r"startFace\s+(\d+)", blk).group(1))
    pts = read_mesh_points(case_dir, region)
    with open(os.path.join(pm, "faces"), "r", errors="ignore") as fh:
        ftxt = fh.read()
    f0 = ftxt.find("\n(")
    if f0 < 0:
        f0 = ftxt.find("(")
    f1 = ftxt.rfind(")")
    faces = {}
    for k, m in enumerate(re.finditer(r"(\d+)\(([^)]*)\)", ftxt[f0 + 1:f1])):
        if start <= k < start + nfaces:
            faces[k - start] = [int(v) for v in m.group(2).split()]
        if k >= start + nfaces - 1:
            break
    if len(faces) != nfaces:
        raise ValueError(f"{region}/{patch}: parsed {len(faces)} of {nfaces} faces")
    fc = np.zeros((nfaces, 3))
    area = np.zeros(nfaces)
    for k in range(nfaces):
        P = pts[faces[k]]
        fc[k] = P.mean(0)
        if P.shape[0] == 4:
            av = 0.5 * (np.cross(P[1] - P[0], P[2] - P[0]) +
                        np.cross(P[2] - P[0], P[3] - P[0]))
        else:
            av = 0.5 * np.cross(P[1] - P[0], P[2] - P[0])
        area[k] = np.linalg.norm(av)
    return fc, area


def load_mesh_data(case_dir, cache_path):
    if os.path.isfile(cache_path):
        z = np.load(cache_path)
        data = {}
        for reg in ("cells", "plate", "coolant"):
            data[reg] = {"C": z[reg + "_C"], "V": z[reg + "_V"]}
        for key in ("cells_amb_fc", "cells_amb_area", "plate_amb_fc", "plate_amb_area"):
            data[key] = z[key]
        print("loaded mesh cache", cache_path)
        return data
    data = {}
    for reg in ("cells", "plate", "coolant"):
        C = read_internal_vector(os.path.join(case_dir, "0", reg, "C"))
        V = read_internal_scalar(os.path.join(case_dir, "0", reg, "V"))
        if V.size == 1:
            V = np.full(C.shape[0], float(V[0]))
        if C.shape[0] != V.size:
            raise ValueError(f"{reg}: C {C.shape[0]} vs V {V.size}")
        data[reg] = {"C": C, "V": V}
    for reg in ("cells", "plate"):
        fc, area = read_patch_geometry(case_dir, reg, "ambient")
        data[reg + "_amb_fc"] = fc
        data[reg + "_amb_area"] = area
        print(reg, "ambient patch faces", area.size, "area m2", area.sum())
    np.savez_compressed(cache_path, **{k + "_C": v["C"] for k, v in data.items()
                                       if isinstance(v, dict)},
                        **{k + "_V": v["V"] for k, v in data.items()
                           if isinstance(v, dict)},
                        **{k: data[k] for k in ("cells_amb_fc", "cells_amb_area",
                                                "plate_amb_fc", "plate_amb_area")})
    return data


def mesh_time_dirs(case_dir, region="cells"):
    times = []
    for name in os.listdir(case_dir):
        if not re.fullmatch(r"[0-9]+(\.[0-9]+)?", name):
            continue
        p = os.path.join(case_dir, name, region, "T")
        if os.path.exists(p):
            times.append((float(name), name))
    times.sort()
    return times


# --------------------------------------------------------------------------
# Heat generation history
# --------------------------------------------------------------------------
def interp_table(ts, vals, t):
    return np.interp(t, ts, vals)


def generation_power(label, t, V_zone):
    cfg = CFG[label]
    ts = cfg["t_points"]
    p = 0.0
    for zk, zname in (("A", "zoneA"), ("B", "zoneB"), ("C", "zoneC")):
        vals = [Q_ZONES[d][zk] * cfg["q_scale"] for d in DOD_POINTS]
        p += float(np.interp(t, ts, vals)) * V_zone[zname]
    p_cover = N_CELLS * 2 * R_COVER_OHM * cfg["current"] ** 2
    return p + p_cover, p, p_cover


# --------------------------------------------------------------------------
# Per-snapshot analysis
# --------------------------------------------------------------------------
def analyze_case(label, case_dir, mesh):
    Cc = mesh["cells"]["C"]
    Vc = mesh["cells"]["V"]
    Cp = mesh["plate"]["C"]
    Vp = mesh["plate"]["V"]
    Cw = mesh["coolant"]["C"]
    Vw = mesh["coolant"]["V"]
    cell_masks = [((Cc[:, 1] >= Y_EDGES[i]) & (Cc[:, 1] < Y_EDGES[i + 1]))
                  for i in range(N_CELLS)]
    for i, m in enumerate(cell_masks):
        if m.sum() == 0:
            raise ValueError(f"cell {i} mask empty")
    zone_masks = {
        "zoneA": Cc[:, 0] < 0.060,
        "zoneB": (Cc[:, 0] >= 0.060) & (Cc[:, 0] < 0.890),
        "zoneC": Cc[:, 0] >= 0.890,
    }
    V_zone = {k: float(Vc[m].sum()) for k, m in zone_masks.items()}
    cold_mask = Cp[:, 2] < 0.001
    side_mask = (np.abs(Cp[:, 1]) > 0.089) & (Cp[:, 2] > 0.001)
    print(f"{label}: zone vols {V_zone} cold plate {Vp[cold_mask].sum():.5f} "
          f"side plate {Vp[side_mask].sum():.5f} m3")

    amb_area_c = mesh["cells_amb_area"]
    amb_area_p = mesh["plate_amb_area"]
    rows = []
    for t, tname in mesh_time_dirs(case_dir):
        td = os.path.join(case_dir, tname)
        # --- cells ---
        with open(os.path.join(td, "cells", "T"), "r", errors="ignore") as fh:
            txt = fh.read()
        Tc = read_internal_scalar_from_text(txt)
        if Tc.size == 1:
            Tc = np.full(Vc.size, float(Tc[0]))
        Tmean_c = float(np.dot(Tc, Vc) / Vc.sum())
        imax = int(np.argmax(Tc)); imin = int(np.argmin(Tc))
        row = {
            "case": label, "time_s": t,
            "cells_Tmin_K": float(Tc[imin]), "cells_Tmean_K": Tmean_c,
            "cells_Tmax_K": float(Tc[imax]),
            "cells_dT_K": float(Tc[imax] - Tc[imin]),
            "Tmax_x_mm": float(Cc[imax, 0] * 1e3),
            "Tmax_y_mm": float(Cc[imax, 1] * 1e3),
            "Tmax_z_mm": float(Cc[imax, 2] * 1e3),
            "Tmin_x_mm": float(Cc[imin, 0] * 1e3),
            "Tmin_y_mm": float(Cc[imin, 1] * 1e3),
            "Tmin_z_mm": float(Cc[imin, 2] * 1e3),
        }
        for zk, zm in zone_masks.items():
            row[zk + "_Tmean_K"] = float(np.dot(Tc[zm], Vc[zm]) / Vc[zm].sum())
        for i, m in enumerate(cell_masks):
            row[f"cell{i+1}_Tmean_K"] = float(np.dot(Tc[m], Vc[m]) / Vc[m].sum())
            row[f"cell{i+1}_Tmax_K"] = float(Tc[m].max())
            row[f"cell{i+1}_Tmin_K"] = float(Tc[m].min())
        # ambient loss on cells
        Tamb_c = read_patch_entry(txt, "ambient", "value")
        if Tamb_c.size == 1:
            Tamb_c = np.full(amb_area_c.size, float(Tamb_c[0]))
        row["ambient_cells_W"] = float(H_EXT * np.dot(amb_area_c, Tamb_c - T_SOLID0))

        # --- plate ---
        with open(os.path.join(td, "plate", "T"), "r", errors="ignore") as fh:
            ptxt = fh.read()
        Tp = read_internal_scalar_from_text(ptxt)
        if Tp.size == 1:
            Tp = np.full(Vp.size, float(Tp[0]))
        row["plate_Tmin_K"] = float(Tp.min())
        row["plate_Tmean_K"] = float(np.dot(Tp, Vp) / Vp.sum())
        row["plate_Tmax_K"] = float(Tp.max())
        row["coldplate_Tmean_K"] = float(np.dot(Tp[cold_mask], Vp[cold_mask]) /
                                         Vp[cold_mask].sum())
        row["sideplate_Tmean_K"] = float(np.dot(Tp[side_mask], Vp[side_mask]) /
                                         Vp[side_mask].sum())
        Tamb_p = read_patch_entry(ptxt, "ambient", "value")
        if Tamb_p.size == 1:
            Tamb_p = np.full(amb_area_p.size, float(Tamb_p[0]))
        row["ambient_plate_W"] = float(H_EXT * np.dot(amb_area_p, Tamb_p - T_SOLID0))
        row["ambient_loss_W"] = row["ambient_cells_W"] + row["ambient_plate_W"]

        # --- coolant ---
        with open(os.path.join(td, "coolant", "T"), "r", errors="ignore") as fh:
            wtxt = fh.read()
        Tw = read_internal_scalar_from_text(wtxt)
        if Tw.size == 1:
            Tw = np.full(Vw.size, float(Tw[0]))
        row["coolant_Tmin_K"] = float(Tw.min())
        row["coolant_Tmean_K"] = float(np.dot(Tw, Vw) / Vw.sum())
        row["coolant_Tmax_K"] = float(Tw.max())
        Tout_patch = read_patch_entry(wtxt, "outlet", "value")
        if Tout_patch.size == 1:
            Tout_patch = np.full(658, float(Tout_patch[0]))
        phipath = os.path.join(td, "coolant", "phi")
        if os.path.exists(phipath):
            with open(phipath, "r", errors="ignore") as fh:
                phitxt = fh.read()
            phi_out = read_patch_entry(phitxt, "outlet", "value")
            mdot = float(phi_out.sum())
            Tout = float(np.dot(phi_out, Tout_patch) / phi_out.sum())
            Tout_area = float(Tout_patch.mean())
            qout = float(CP_W * np.dot(phi_out, Tout_patch - T_COOL_IN))
        else:
            mdot, Tout, Tout_area, qout = 0.0, T_COOL_IN, T_COOL_IN, 0.0
        row["coolant_outlet_Tflux_K"] = Tout
        row["coolant_outlet_Tarea_K"] = Tout_area
        row["coolant_mdot_kg_s"] = mdot
        row["coolant_dT_K"] = Tout - T_COOL_IN
        row["Q_removed_W"] = qout

        # --- energies ---
        row["E_cells_J"] = float(np.dot(RHO_CELL * CP_CELL * Vc, Tc - T_SOLID0))
        row["E_plate_J"] = float(np.dot(RHO_AL * CP_AL * Vp, Tp - T_SOLID0))
        row["E_coolant_J"] = float(np.dot(RHO_W * CP_W * Vw, Tw - T_COOL_IN))
        row["E_stored_J"] = row["E_cells_J"] + row["E_plate_J"] + row["E_coolant_J"]
        ptot, pbase, pcover = generation_power(label, t, V_zone)
        row["P_gen_W"] = ptot
        row["P_base_W"] = pbase
        row["P_cover_W"] = pcover
        rows.append(row)
    return rows, V_zone


def integrate_energy(rows):
    t = np.array([r["time_s"] for r in rows])
    pgen = np.array([r["P_gen_W"] for r in rows])
    qrem = np.array([r["Q_removed_W"] for r in rows])
    qamb = np.array([r["ambient_loss_W"] for r in rows])
    est = np.array([r["E_stored_J"] for r in rows])

    def cumtrapz(y, x):
        out = np.zeros_like(y)
        out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))
        return out

    egen = cumtrapz(pgen, t)
    erem = cumtrapz(qrem, t)
    eamb = cumtrapz(qamb, t)
    for i, r in enumerate(rows):
        r["cum_E_gen_J"] = float(egen[i])
        r["cum_Q_removed_J"] = float(erem[i])
        r["cum_Q_ambient_J"] = float(eamb[i])
        r["energy_residual_J"] = float(egen[i] - erem[i] - eamb[i] - est[i])
        r["energy_residual_pct"] = float(100.0 * r["energy_residual_J"] / egen[i]) if egen[i] > 0 else 0.0
    return rows


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


# --------------------------------------------------------------------------
# Plots
# --------------------------------------------------------------------------
def plot_history(all_rows):
    fig, axes = plt.subplots(2, 2, figsize=(14, 8.5))
    for col, label in enumerate(["1C", "3C"]):
        rows = all_rows[label]
        t = np.array([r["time_s"] for r in rows])
        ax = axes[0, col]
        ax.plot(t, np.array([r["cells_Tmax_K"] for r in rows]) - 273.15, "r-", lw=1.8, label="cells max")
        ax.plot(t, np.array([r["cells_Tmean_K"] for r in rows]) - 273.15, "k-", lw=1.8, label="cells mean")
        ax.plot(t, np.array([r["cells_Tmin_K"] for r in rows]) - 273.15, "b-", lw=1.8, label="cells min")
        ax.plot(t, np.array([r["plate_Tmean_K"] for r in rows]) - 273.15, "g--", lw=1.4, label="plate mean")
        ax.plot(t, np.array([r["coolant_outlet_Tflux_K"] for r in rows]) - 273.15,
                color="tab:orange", lw=1.6, label="coolant outlet")
        ax.set_title(f"{label}: temperature history (6-cell pack + cold plate)")
        ax.set_xlabel("time (s)"); ax.set_ylabel("temperature (degC)")
        ax.grid(alpha=0.3); ax.legend(fontsize=8)
        ax2 = axes[1, col]
        ax2.plot(t, np.array([r["P_gen_W"] for r in rows]), "k--", lw=1.4, label="heat generation")
        ax2.plot(t, np.array([r["Q_removed_W"] for r in rows]), color="tab:blue", lw=1.8,
                 label="coolant heat removal")
        ax2.plot(t, np.array([r["ambient_loss_W"] for r in rows]), color="tab:green", lw=1.4,
                 label="ambient loss")
        ax2b = ax2.twinx()
        ax2b.plot(t, np.array([r["coolant_dT_K"] for r in rows]), color="tab:red", lw=1.4, ls=":",
                  label="coolant outlet dT")
        ax2b.set_ylabel("coolant outlet dT (K)", color="tab:red")
        ax2.set_title(f"{label}: power balance")
        ax2.set_xlabel("time (s)"); ax2.set_ylabel("power (W)")
        ax2.grid(alpha=0.3)
        h1, l1 = ax2.get_legend_handles_labels(); h2, l2 = ax2b.get_legend_handles_labels()
        ax2.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper left")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase3_history.png")
    fig.savefig(out, dpi=160); plt.close(fig)
    print("wrote", out)


def plot_percell(all_rows):
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), sharey=False)
    for ax, label in zip(axes, ["1C", "3C"]):
        last = all_rows[label][-1]
        idx = np.arange(1, N_CELLS + 1)
        tmean = [last[f"cell{i}_Tmean_K"] - 273.15 for i in idx]
        tmax = [last[f"cell{i}_Tmax_K"] - 273.15 for i in idx]
        ax.bar(idx - 0.18, tmean, width=0.36, color="tab:blue", label="cell mean")
        ax.bar(idx + 0.18, tmax, width=0.36, color="tab:red", label="cell max")
        ax.set_xticks(idx)
        ax.set_xticklabels([f"cell {i}\n(Y={-75+30*(i-1):+d} mm)" for i in idx], fontsize=8)
        ax.set_ylabel("temperature (degC)")
        ax.set_title(f"{label} final (t={last['time_s']:.0f} s) per-cell temperature")
        ax.grid(alpha=0.3, axis="y"); ax.legend(fontsize=8)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase3_percell_final.png")
    fig.savefig(out, dpi=160); plt.close(fig)
    print("wrote", out)


def plot_sections(all_rows, mesh, case_dirs):
    # X-Y mid-height cells map and X-Z mid-Y combined-region map at final time
    fig, axes = plt.subplots(2, 2, figsize=(15, 8))
    Cc = mesh["cells"]["C"]; Vc = mesh["cells"]["V"]
    Cp = mesh["plate"]["C"]; Vp = mesh["plate"]["V"]
    Cw = mesh["coolant"]["C"]; Vw = mesh["coolant"]["V"]
    xe = np.linspace(0, 0.96, 97)
    ye = np.linspace(-0.09, 0.09, 37)
    ze = np.linspace(-0.026, 0.12, 49)
    for col, label in enumerate(["1C", "3C"]):
        case_dir = case_dirs[label]
        last = all_rows[label][-1]
        tname = [n for n in os.listdir(case_dir) if re.fullmatch(r"[0-9]+(\.[0-9]+)?", n)
                 and abs(float(n) - last["time_s"]) < 1e-6]
        tname = tname[0]
        Tc = read_internal_scalar(os.path.join(case_dir, tname, "cells", "T"))
        Tp = read_internal_scalar(os.path.join(case_dir, tname, "plate", "T"))
        Tw = read_internal_scalar(os.path.join(case_dir, tname, "coolant", "T"))
        ax = axes[0, col]
        sel = np.abs(Cc[:, 2] - 0.061) < 0.012
        ix = np.clip(np.digitize(Cc[sel, 0], xe) - 1, 0, len(xe) - 2)
        iy = np.clip(np.digitize(Cc[sel, 1], ye) - 1, 0, len(ye) - 2)
        sw = np.zeros((len(ye) - 1, len(xe) - 1)); sv = np.zeros_like(sw)
        np.add.at(sw, (iy, ix), Vc[sel]); np.add.at(sv, (iy, ix), Vc[sel] * Tc[sel])
        Z = np.where(sw > 0, sv / np.maximum(sw, 1e-30), np.nan) - 273.15
        pcm = ax.pcolormesh(xe * 1e3, ye * 1e3, Z, shading="auto", cmap="turbo")
        fig.colorbar(pcm, ax=ax, pad=0.01, label="T (degC)")
        ax.set_title(f"{label} final t={last['time_s']:.0f} s: cells X-Y (mid-height Z)")
        ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
        ax = axes[1, col]
        sel = np.abs(Cp[:, 1]) < 0.02
        selw = np.abs(Cw[:, 1]) < 0.02
        xs = np.concatenate([Cc[:, 0], Cp[sel, 0], Cw[selw, 0]])
        zs = np.concatenate([Cc[:, 2], Cp[sel, 2], Cw[selw, 2]])
        Ts = np.concatenate([Tc, Tp[sel], Tw[selw]])
        Vs = np.concatenate([Vc, Vp[sel], Vw[selw]])
        ix = np.clip(np.digitize(xs, xe) - 1, 0, len(xe) - 2)
        iz = np.clip(np.digitize(zs, ze) - 1, 0, len(ze) - 2)
        sw = np.zeros((len(ze) - 1, len(xe) - 1)); sv = np.zeros_like(sw)
        np.add.at(sw, (iz, ix), Vs); np.add.at(sv, (iz, ix), Vs * Ts)
        Z = np.where(sw > 0, sv / np.maximum(sw, 1e-30), np.nan) - 273.15
        pcm = ax.pcolormesh(xe * 1e3, ze * 1e3, Z, shading="auto", cmap="turbo")
        fig.colorbar(pcm, ax=ax, pad=0.01, label="T (degC)")
        ax.set_title(f"{label} final: solids + coolant X-Z (|Y|<20 mm)")
        ax.set_xlabel("X (mm)"); ax.set_ylabel("Z (mm)")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase3_final_sections.png")
    fig.savefig(out, dpi=160); plt.close(fig)
    print("wrote", out)


# --------------------------------------------------------------------------
def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    cache = os.path.join(OUT_DIR, "mesh_cache.npz")
    mesh = load_mesh_data(CASES["1C"], cache)
    all_rows = {}
    summary = {}
    for label, case_dir in CASES.items():
        if not os.path.isdir(case_dir):
            print("MISSING case dir", case_dir)
            continue
        print("analyzing", label)
        rows, V_zone = analyze_case(label, case_dir, mesh)
        rows = integrate_energy(rows)
        all_rows[label] = rows
        write_csv(os.path.join(OUT_DIR, f"history_phase3_{label}.csv"), rows)
        last = rows[-1]
        sm = {
            "t_end_s": last["time_s"],
            "cells_Tmax_C": last["cells_Tmax_K"] - 273.15,
            "cells_Tmean_C": last["cells_Tmean_K"] - 273.15,
            "cells_Tmin_C": last["cells_Tmin_K"] - 273.15,
            "cells_dT_K": last["cells_dT_K"],
            "hotspot_mm": [last["Tmax_x_mm"], last["Tmax_y_mm"], last["Tmax_z_mm"]],
            "zoneA_Tmean_C": last["zoneA_Tmean_K"] - 273.15,
            "zoneB_Tmean_C": last["zoneB_Tmean_K"] - 273.15,
            "zoneC_Tmean_C": last["zoneC_Tmean_K"] - 273.15,
            "percell_Tmean_C": [last[f"cell{i}_Tmean_K"] - 273.15 for i in range(1, N_CELLS + 1)],
            "percell_Tmax_C": [last[f"cell{i}_Tmax_K"] - 273.15 for i in range(1, N_CELLS + 1)],
            "plate_Tmean_C": last["plate_Tmean_K"] - 273.15,
            "plate_Tmax_C": last["plate_Tmax_K"] - 273.15,
            "coldplate_Tmean_C": last["coldplate_Tmean_K"] - 273.15,
            "sideplate_Tmean_C": last["sideplate_Tmean_K"] - 273.15,
            "coolant_Tmean_C": last["coolant_Tmean_K"] - 273.15,
            "coolant_outlet_C": last["coolant_outlet_Tflux_K"] - 273.15,
            "coolant_dT_K": last["coolant_dT_K"],
            "coolant_mdot_kg_s": last["coolant_mdot_kg_s"],
            "P_gen_final_W": last["P_gen_W"],
            "Q_removed_final_W": last["Q_removed_W"],
            "ambient_loss_final_W": last["ambient_loss_W"],
            "energy_balance_final": {
                "E_gen_J": last["cum_E_gen_J"],
                "E_removed_J": last["cum_Q_removed_J"],
                "E_ambient_J": last["cum_Q_ambient_J"],
                "E_stored_J": last["E_stored_J"],
                "residual_J": last["energy_residual_J"],
                "residual_pct_of_gen": last["energy_residual_pct"],
            },
            "peak_cells_Tmax_C": max(r["cells_Tmax_K"] for r in rows) - 273.15,
            "peak_coolant_Tmax_C": max(r["coolant_Tmax_K"] for r in rows) - 273.15,
            "peak_Q_removed_W": max(r["Q_removed_W"] for r in rows),
            "zone_volumes_m3": V_zone,
        }
        summary[label] = sm
        print(f"\n=== {label} final t={sm['t_end_s']:.0f} s ===")
        print(f"cells Tmax={sm['cells_Tmax_C']:.2f} Tmean={sm['cells_Tmean_C']:.2f} "
              f"Tmin={sm['cells_Tmin_C']:.2f} dT={sm['cells_dT_K']:.2f} degC")
        print(f"per-cell Tmean={[round(x, 2) for x in sm['percell_Tmean_C']]}")
        print(f"per-cell Tmax ={[round(x, 2) for x in sm['percell_Tmax_C']]}")
        print(f"plate mean={sm['plate_Tmean_C']:.2f} cold={sm['coldplate_Tmean_C']:.2f} "
              f"side={sm['sideplate_Tmean_C']:.2f}; coolant out={sm['coolant_outlet_C']:.2f} "
              f"dT={sm['coolant_dT_K']:.2f} K; Qrem={sm['Q_removed_final_W']:.1f} W "
              f"Pgen={sm['P_gen_final_W']:.1f} W")
        print(f"energy balance: gen={last['cum_E_gen_J']/1e3:.2f} kJ rem={last['cum_Q_removed_J']/1e3:.2f} "
              f"amb={last['cum_Q_ambient_J']/1e3:.2f} stored={last['E_stored_J']/1e3:.2f} "
              f"resid={last['energy_residual_pct']:.2f}%")
    with open(os.path.join(OUT_DIR, "summary_phase3.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    if all_rows:
        plot_history(all_rows)
        plot_percell(all_rows)
        # energy balance CSV
        eb = []
        for label, rows in all_rows.items():
            for r in rows:
                eb.append({"case": label, "time_s": r["time_s"],
                           "P_gen_W": r["P_gen_W"], "Q_removed_W": r["Q_removed_W"],
                           "ambient_loss_W": r["ambient_loss_W"],
                           "E_stored_J": r["E_stored_J"],
                           "cum_E_gen_J": r["cum_E_gen_J"],
                           "cum_Q_removed_J": r["cum_Q_removed_J"],
                           "cum_Q_ambient_J": r["cum_Q_ambient_J"],
                           "energy_residual_J": r["energy_residual_J"],
                           "energy_residual_pct": r["energy_residual_pct"]})
        write_csv(os.path.join(OUT_DIR, "energy_balance_phase3.csv"), eb)
        plot_sections(all_rows, mesh, CASES)
    print("done")


if __name__ == "__main__":
    main()
