"""Post-process the Phase 2 400 Ah BYD Blade OpenFOAM cases and validate 0.5C.

Reads the WSL OpenFOAM ascii fields through \\\\wsl.localhost\\Ubuntu, computes:
  - T1..T5 surface temperatures at x = 60, 270, 480, 690, 900 mm on the
    large face (y = 0), z = 61 mm, area-averaged over faces within 10 mm;
  - volume-weighted battery_cells statistics (min/max/mean, hot-spot
    location, zone A/B/C means, tab means);
  - comparison at DOD = 0.25, 0.50, 0.75, 0.98 with the experimental and
    3-zone simulated values in Tables 2-3 of Wang et al., Batteries 2026.

Writes CSV/JSON tables and plots to battery_project/phase2_400Ah/results.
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
WSL_ROOT = r"\\wsl.localhost\Ubuntu\home\piyush_neupne00\OpenFOAM\battery_project"
CASES = {
    "0.5C": os.path.join(WSL_ROOT, "phase2_400Ah_0p5C"),
    "1C": os.path.join(WSL_ROOT, "phase2_400Ah_1C"),
    "3C": os.path.join(WSL_ROOT, "phase2_400Ah_3C"),
}
PROPS = {
    "battery_cells": dict(rho=3340.0, cp=1050.0, k=2.0),
    "tab_pos": dict(rho=2719.0, cp=871.0, k=202.4),
    "tab_neg": dict(rho=8960.0, cp=385.0, k=400.0),
}
PROBES_X = [0.060, 0.270, 0.480, 0.690, 0.900]
PROBE_NAMES = ["T1", "T2", "T3", "T4", "T5"]
T0 = 300.15

# Table 2 of Wang et al. 2026 [degC]: experimental and 3-zone simulation
EXP = {
    0.25: [29.9, 28.0, 27.95, 28.4, 29.7],
    0.50: [29.7, 27.95, 27.95, 28.2, 29.25],
    0.75: [30.2, 28.2, 29.17, 28.6, 29.9],
    0.98: [31.9, 31.05, 31.55, 31.77, 31.3],
}
PAPER3 = {
    0.25: [29.4, 28.2, 28.5, 28.2, 29.6],
    0.50: [29.8, 28.4, 28.5, 28.5, 30.0],
    0.75: [30.5, 29.3, 28.9, 29.5, 30.7],
    0.98: [32.5, 31.8, 31.4, 31.9, 32.7],
}
SNAP_TIMES_0P5C = {0.25: 1800.0, 0.50: 3600.0, 0.75: 5400.0, 0.98: 7056.0}


# --------------------------------------------------------------------------
# OpenFOAM ascii field parsing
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
    m = re.search(r"\r?\n[ \t]*" + re.escape(patch) + r"[ \t]*\r?\n[ \t]*\{",
                  text[bf:])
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


def read_patch_field(path, patch, entry="value"):
    with open(path, "r", errors="ignore") as fh:
        text = fh.read()
    block = extract_patch_block(text, patch)
    m = re.search(r"(?m)^[ \t]*" + re.escape(entry) +
                  r"\s+(nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)|uniform\s+([-+0-9.eE]+))\s*;",
                  block, re.S)
    if not m:
        raise ValueError(f"entry {entry} not found in patch {patch} of {path}")
    if m.group(2):
        vals = np.array(m.group(3).split(), dtype=float)
        if vals.size != int(m.group(2)):
            raise ValueError(f"patch scalar count {vals.size} != {m.group(2)}")
        return vals
    return np.array([float(m.group(4))])


# --------------------------------------------------------------------------
# Mesh geometry for the body_wall surface probes
# --------------------------------------------------------------------------
def read_body_wall_geometry(case_dir):
    pm = os.path.join(case_dir, "constant", "battery_cells", "polyMesh")
    with open(os.path.join(pm, "boundary")) as fh:
        btxt = fh.read()
    mb = re.search(r"\r?\n[ \t]*body_wall[ \t]*\r?\n[ \t]*\{(.*?)\}", btxt, re.S)
    blk = mb.group(1)
    nfaces = int(re.search(r"nFaces\s+(\d+)", blk).group(1))
    start = int(re.search(r"startFace\s+(\d+)", blk).group(1))

    with open(os.path.join(pm, "points")) as fh:
        ptxt = fh.read()
    ip = ptxt.find("\n(")
    p1 = ptxt.rfind(")")
    pts = np.array([[float(v) for v in row.split()]
                    for row in re.findall(r"\(([^()]+)\)", ptxt[ip + 1:p1])])
    assert pts.ndim == 2 and pts.shape[1] == 3, pts.shape

    with open(os.path.join(pm, "faces")) as fh:
        ftxt = fh.read()
    f0 = ftxt.find("(")
    f1 = ftxt.rfind(")")
    faces = {}
    for k, m in enumerate(re.finditer(r"(\d+)\(([^)]*)\)", ftxt[f0 + 1:f1])):
        if start <= k < start + nfaces:
            faces[k] = [int(v) for v in m.group(2).split()]
    assert len(faces) == nfaces, (len(faces), nfaces)

    fc = np.zeros((nfaces, 3))
    area = np.zeros(nfaces)
    for k, flab in enumerate(range(start, start + nfaces)):
        P = pts[faces[flab]]
        fc[k] = P.mean(0)
        if P.shape[0] == 4:
            av = 0.5 * (np.cross(P[1] - P[0], P[2] - P[0]) +
                        np.cross(P[2] - P[0], P[3] - P[0]))
        else:
            av = 0.5 * np.cross(P[1] - P[0], P[2] - P[0])
        area[k] = np.linalg.norm(av)
    return fc, area


def face_probe_selection(fc, area):
    """Face indices and weights for T1..T5 on the y=0 large face, z = 61 mm."""
    on_face = np.abs(fc[:, 1]) < 1e-4
    out = []
    for xn in PROBES_X:
        dx = fc[on_face, 0] - xn
        dz = fc[on_face, 2] - 0.061
        r = np.sqrt(dx * dx + dz * dz)
        idx = np.where(on_face)[0]
        sel = idx[r <= 0.010]
        if sel.size == 0:
            sel = idx[np.argsort(r)[:3]]
        out.append((sel, area[sel] / area[sel].sum()))
    return out


# --------------------------------------------------------------------------
# Case reading
# --------------------------------------------------------------------------
def mesh_time_dirs(case_dir, region="battery_cells"):
    times = []
    for name in os.listdir(case_dir):
        if not re.fullmatch(r"[0-9]+(\.[0-9]+)?", name):
            continue
        p = os.path.join(case_dir, name, region, "T")
        if os.path.exists(p):
            times.append((float(name), name))
    times.sort()
    return times


def field_path(case_dir, tname, region, field):
    p = os.path.join(case_dir, tname, region, field)
    if os.path.exists(p):
        return p
    return os.path.join(case_dir, tname, field)


def load_mesh_data(case_dir):
    data = {}
    for reg in ("battery_cells", "tab_pos", "tab_neg"):
        C = read_internal_vector(os.path.join(case_dir, "0", reg, "C"))
        V = read_internal_scalar(os.path.join(case_dir, "0", reg, "V"))
        if V.size == 1:
            V = np.full(C.shape[0], float(V[0]))
        if C.shape[0] != V.size:
            raise ValueError(f"{reg}: C {C.shape[0]} vs V {V.size}")
        data[reg] = {"C": C, "V": V}
    return data


def analyze_case(label, case_dir, mesh_data, exp_times=None):
    fc, area = read_body_wall_geometry(case_dir)
    probes = face_probe_selection(fc, area)
    Cb = mesh_data["battery_cells"]["C"]
    Vb = mesh_data["battery_cells"]["V"]
    zone_masks = {
        "A": Cb[:, 0] < 0.060,
        "B": (Cb[:, 0] >= 0.060) & (Cb[:, 0] < 0.890),
        "C": Cb[:, 0] >= 0.890,
    }
    for zn, m in zone_masks.items():
        assert m.sum() > 0
    tabs_V = mesh_data["tab_pos"]["V"].sum()
    tabn_V = mesh_data["tab_neg"]["V"].sum()

    rows = []
    for t, tname in mesh_time_dirs(case_dir):
        Tpath = os.path.join(case_dir, tname, "battery_cells", "T")
        Tw = read_patch_field(Tpath, "body_wall", "value")
        if Tw.size == 1:
            Tw = np.full(fc.shape[0], float(Tw[0]))
        Tp = []
        for sel, w in probes:
            Tp.append(float(np.dot(Tw[sel], w)))
        T = read_internal_scalar(Tpath)
        if T.size == 1:
            T = np.full(Vb.size, float(T[0]))
        imax = int(np.argmax(T))
        imin = int(np.argmin(T))
        Tmean = float(np.dot(T, Vb) / Vb.sum())
        row = {
            "case": label,
            "time_s": t,
            "T1_K": Tp[0], "T2_K": Tp[1], "T3_K": Tp[2],
            "T4_K": Tp[3], "T5_K": Tp[4],
            "probe_max_K": max(Tp), "probe_min_K": min(Tp),
            "probe_dT_K": max(Tp) - min(Tp),
            "surface_Tmax_K": float(Tw.max()),
            "surface_Tmin_K": float(Tw.min()),
            "surface_Tmean_K": float(np.dot(Tw, area) / area.sum()),
            "battery_Tmin_K": float(T[imin]),
            "battery_Tmax_K": float(T[imax]),
            "battery_Tmean_K": Tmean,
            "battery_dT_K": float(T[imax] - T[imin]),
            "Tmax_x_mm": float(Cb[imax, 0] * 1e3),
            "Tmax_y_mm": float(Cb[imax, 1] * 1e3),
            "Tmax_z_mm": float(Cb[imax, 2] * 1e3),
            "Tmin_x_mm": float(Cb[imin, 0] * 1e3),
            "Tmin_y_mm": float(Cb[imin, 1] * 1e3),
            "Tmin_z_mm": float(Cb[imin, 2] * 1e3),
            "zoneA_Tmean_K": float(np.dot(T[zone_masks["A"]], Vb[zone_masks["A"]]) /
                                   Vb[zone_masks["A"]].sum()),
            "zoneB_Tmean_K": float(np.dot(T[zone_masks["B"]], Vb[zone_masks["B"]]) /
                                   Vb[zone_masks["B"]].sum()),
            "zoneC_Tmean_K": float(np.dot(T[zone_masks["C"]], Vb[zone_masks["C"]]) /
                                   Vb[zone_masks["C"]].sum()),
        }
        for reg, Vsum in (("tab_pos", tabs_V), ("tab_neg", tabn_V)):
            Tr = read_internal_scalar(os.path.join(case_dir, tname, reg, "T"))
            Vr = mesh_data[reg]["V"]
            if Tr.size == 1:
                Tr = np.full(Vr.size, float(Tr[0]))
            row[reg + "_Tmean_K"] = float(np.dot(Tr, Vr) / Vr.sum())
            row[reg + "_Tmax_K"] = float(Tr.max())
        rows.append(row)
    return rows, (fc, area)


def write_csv(path, rows):
    if not rows:
        return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def nearest_row(rows, t_target, tol=1e-3):
    for r in rows:
        if abs(r["time_s"] - t_target) < tol:
            return r
    raise KeyError(f"time {t_target} not found (have {[r['time_s'] for r in rows][:5]}...)")


# --------------------------------------------------------------------------
# Plotting
# --------------------------------------------------------------------------
def plot_validation(res05, rows05):
    fig, ax = plt.subplots(1, 2, figsize=(13.5, 5.0))
    colors = plt.cm.viridis(np.linspace(0.05, 0.9, 4))
    colors5 = plt.cm.viridis(np.linspace(0.05, 0.9, 5))
    xs = np.array(PROBES_X) * 1e3

    ax0 = ax[0]
    for c, dod in zip(colors, [0.25, 0.50, 0.75, 0.98]):
        ax0.plot(xs, EXP[dod], "o", color=c, ms=6, mfc="none", mew=1.5,
                 label=f"EXP DOD {dod:.2f}")
        ax0.plot(xs, PAPER3[dod], "s--", color=c, ms=4, lw=1.0, alpha=0.7)
        cfd = res05[str(dod)]["CFD_C"]
        ax0.plot(xs, cfd, "-", color=c, lw=2.0)
    ax0.set_xlabel("x along cell (mm)")
    ax0.set_ylabel("temperature (degC)")
    ax0.set_title("0.5C (200 A): EXP markers, paper 3-zone dashed,\nCFD lines")
    ax0.grid(alpha=0.3)
    ax0.legend(fontsize=7, loc="best")

    ax1 = ax[1]
    t = np.array([r["time_s"] for r in rows05])
    for i, pn in enumerate(PROBE_NAMES):
        y = np.array([r[pn + "_K"] for r in rows05]) - 273.15
        ax1.plot(t, y, color=colors5[i], lw=1.6,
                 label=f"CFD {pn}")
    # snapshots EXP markers
    for i, pn in enumerate(PROBE_NAMES):
        for dod, tt in SNAP_TIMES_0P5C.items():
            ax1.plot(tt, EXP[dod][i], "o", color=colors5[i], ms=4, mfc="none")
    ax1.set_xlabel("time (s)")
    ax1.set_ylabel("temperature (degC)")
    ax1.set_title("0.5C T1..T5 history (CFD lines, EXP snapshots open circles)")
    ax1.grid(alpha=0.3)
    ax1.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase2_400Ah_validation_0p5C.png")
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("wrote", out)


def plot_bulk(all_rows):
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
    for ax, label in zip(axes, ["0.5C", "1C", "3C"]):
        rows = all_rows[label]
        t = [r["time_s"] for r in rows]
        ax.plot(t, [r["battery_Tmax_K"] - 273.15 for r in rows], "r-", lw=1.6, label="max")
        ax.plot(t, [r["battery_Tmean_K"] - 273.15 for r in rows], "k-", lw=1.6, label="mean")
        ax.plot(t, [r["battery_Tmin_K"] - 273.15 for r in rows], "b-", lw=1.6, label="min")
        ax.plot(t, [r["surface_Tmean_K"] - 273.15 for r in rows], "g--", lw=1.0, label="wall mean")
        ax.set_title(f"{label}: battery_cells")
        ax.set_xlabel("time (s)")
        ax.set_ylabel("temperature (degC)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase2_400Ah_bulk_history.png")
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("wrote", out)


def plot_surface_profiles(case_dirs, mesh_geo_cache, snapshots):
    """Surface T along the y=0, z~61 mm centreline for each case at snapshots."""
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
    for ax, label in zip(axes, ["0.5C", "1C", "3C"]):
        case_dir = CASES[label]
        fc, area = mesh_geo_cache[label]
        m = (np.abs(fc[:, 1]) < 1e-4) & (np.abs(fc[:, 2] - 0.061) < 0.004)
        xs = fc[m, 0] * 1e3
        order = np.argsort(xs)
        times = snapshots[label]
        cols = plt.cm.plasma(np.linspace(0.05, 0.85, len(times)))
        for tt, col, name in zip(times, cols, snapshots[label + "_names"]):
            Tpath = os.path.join(case_dir, name, "battery_cells", "T")
            Tw = read_patch_field(Tpath, "body_wall", "value")[m]
            ax.plot(xs[order], Tw[order] - 273.15, ".", ms=2.5, color=col,
                    label=f"t={float(name):.0f} s")
        for i, xn in enumerate(np.array(PROBES_X) * 1e3):
            ax.axvline(xn, color="0.8", lw=0.6, zorder=0)
        ax.set_title(f"{label}: body surface y=0, z=61 mm")
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("temperature (degC)")
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase2_400Ah_surface_profiles.png")
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("wrote", out)


def plot_cross_sections(case_dirs, mesh_data):
    """Binned mid-height (z ~ 61 mm) X-Y temperature maps at final time."""
    fig, axes = plt.subplots(3, 1, figsize=(14, 7.5))
    for ax, label in zip(axes, ["0.5C", "1C", "3C"]):
        case_dir = CASES[label]
        times = mesh_time_dirs(case_dir)
        t, tname = times[-1]
        T = read_internal_scalar(os.path.join(case_dir, tname, "battery_cells", "T"))
        C = mesh_data[label]["battery_cells"]["C"]
        V = mesh_data[label]["battery_cells"]["V"]
        sel = np.abs(C[:, 2] - 0.061) < 0.012
        nb_x, nb_y = 96, 9
        xe = np.linspace(0, 0.96, nb_x + 1)
        ye = np.linspace(0, 0.027, nb_y + 1)
        ix = np.clip(np.digitize(C[sel, 0], xe) - 1, 0, nb_x - 1)
        iy = np.clip(np.digitize(C[sel, 1], ye) - 1, 0, nb_y - 1)
        sw = np.zeros((nb_y, nb_x)); sv = np.zeros((nb_y, nb_x))
        np.add.at(sw, (iy, ix), V[sel])
        np.add.at(sv, (iy, ix), V[sel] * T[sel])
        Z = np.where(sw > 0, sv / np.maximum(sw, 1e-30), np.nan) - 273.15
        pcm = ax.pcolormesh(xe * 1e3, ye * 1e3, Z, shading="auto", cmap="turbo")
        cb = fig.colorbar(pcm, ax=ax, pad=0.01)
        cb.set_label("T (degC)")
        ax.set_ylabel("Y thickness (mm)")
        ax.set_title(f"{label}, t={t:.0f} s: X-Y binned T (cells with z ~ 61 mm), "
                     f"Tmax={T.max()-273.15:.2f} degC, Tmin={T.min()-273.15:.2f} degC")
    axes[-1].set_xlabel("X (mm)")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase2_400Ah_XY_sections.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    all_rows = {}
    mesh_data = {}
    geo_cache = {}
    for label, case_dir in CASES.items():
        if not os.path.isdir(case_dir):
            print("MISSING case dir", case_dir)
            continue
        print("loading mesh data", label)
        mesh_data[label] = load_mesh_data(case_dir)
        rows, geo = analyze_case(label, case_dir, mesh_data[label])
        geo_cache[label] = geo
        all_rows[label] = rows
        write_csv(os.path.join(OUT_DIR, f"history_{label}.csv"), rows)
        print(label, "time snapshots:", len(rows),
              "last:", rows[-1]["time_s"] if rows else None)

    # ---- 0.5C validation table --------------------------------------------
    if "0.5C" in all_rows:
        rows = all_rows["0.5C"]
        res = {}
        vrows = []
        for dod in [0.25, 0.50, 0.75, 0.98]:
            ttarget = SNAP_TIMES_0P5C[dod]
            r = nearest_row(rows, ttarget)
            cfd_C = [r[p + "_K"] - 273.15 for p in PROBE_NAMES]
            err = [c - e for c, e in zip(cfd_C, EXP[dod])]
            err3 = [c - e for c, e in zip(cfd_C, PAPER3[dod])]
            mean_exp = float(np.mean(EXP[dod]))
            mean_pap = float(np.mean(PAPER3[dod]))
            mean_cfd = float(np.mean(cfd_C))
            res[str(dod)] = {
                "DOD": dod,
                "time_s": ttarget,
                "EXP_C": EXP[dod],
                "paper3zone_C": PAPER3[dod],
                "CFD_C": cfd_C,
                "CFD_minus_EXP_K": err,
                "CFD_minus_paper3zone_K": err3,
                "max_abs_err_vs_EXP_K": float(np.max(np.abs(err))),
                "mean_abs_err_vs_EXP_K": float(np.mean(np.abs(err))),
                "rmse_vs_EXP_K": float(np.sqrt(np.mean(np.square(err)))),
                "probe_dT_CFD_K": float(max(cfd_C) - min(cfd_C)),
                "probe_dT_EXP_K": float(max(EXP[dod]) - min(EXP[dod])),
                "probe_dT_paper3zone_K": float(max(PAPER3[dod]) - min(PAPER3[dod])),
                "mean_T_exp_C": mean_exp,
                "mean_T_paper_C": mean_pap,
                "mean_T_CFD_C": mean_cfd,
                "meanT_rel_err_pct": float((mean_exp - mean_cfd) / mean_exp * 100.0),
                "battery_Tmax_K": r["battery_Tmax_K"],
                "battery_Tmean_K": r["battery_Tmean_K"],
                "battery_Tmin_K": r["battery_Tmin_K"],
                "hotspot_mm": [r["Tmax_x_mm"], r["Tmax_y_mm"], r["Tmax_z_mm"]],
                "tab_pos_Tmean_C": r["tab_pos_Tmean_K"] - 273.15,
                "tab_neg_Tmean_C": r["tab_neg_Tmean_K"] - 273.15,
            }
            vrows.append({
                "DOD": dod, "time_s": ttarget,
                **{f"EXP_{p}": e for p, e in zip(PROBE_NAMES, EXP[dod])},
                **{f"paper3zone_{p}": e for p, e in zip(PROBE_NAMES, PAPER3[dod])},
                **{f"CFD_{p}": e for p, e in zip(PROBE_NAMES, cfd_C)},
                **{f"err_{p}": e for p, e in zip(PROBE_NAMES, err)},
                "max_abs_err_K": float(np.max(np.abs(err))),
                "rmse_K": float(np.sqrt(np.mean(np.square(err)))),
                "probe_dT_CFD_K": res[str(dod)]["probe_dT_CFD_K"],
                "mean_T_exp_C": mean_exp, "mean_T_paper_C": mean_pap,
                "mean_T_CFD_C": mean_cfd,
            })
        write_csv(os.path.join(OUT_DIR, "validation_0p5C.csv"), vrows)
        with open(os.path.join(OUT_DIR, "validation_0p5C.json"), "w") as fh:
            json.dump(res, fh, indent=2)
        print("\n=== 0.5C validation (degC) ===")
        for dod in [0.25, 0.50, 0.75, 0.98]:
            d = res[str(dod)]
            print(f"DOD {dod:.2f} t={d['time_s']:.0f}s CFD={[round(x,2) for x in d['CFD_C']]} "
                  f"EXP={d['EXP_C']} err={[round(x,2) for x in d['CFD_minus_EXP_K']]} "
                  f"maxerr={d['max_abs_err_vs_EXP_K']:.2f} "
                  f"dT_CFD={d['probe_dT_CFD_K']:.2f}")
        plot_validation(res, rows)

    # ---- summary for all cases --------------------------------------------
    summary = {}
    for label, rows in all_rows.items():
        if not rows:
            continue
        last = rows[-1]
        summary[label] = {
            "t_end_s": last["time_s"],
            "battery_Tmax_K": last["battery_Tmax_K"],
            "battery_Tmean_K": last["battery_Tmean_K"],
            "battery_Tmin_K": last["battery_Tmin_K"],
            "battery_deltaT_K": last["battery_dT_K"],
            "hotspot_mm": [last["Tmax_x_mm"], last["Tmax_y_mm"], last["Tmax_z_mm"]],
            "coldspot_mm": [last["Tmin_x_mm"], last["Tmin_y_mm"], last["Tmin_z_mm"]],
            "probes_C": [last[p + "_K"] - 273.15 for p in PROBE_NAMES],
            "tab_pos_Tmean_C": last["tab_pos_Tmean_K"] - 273.15,
            "tab_neg_Tmean_C": last["tab_neg_Tmean_K"] - 273.15,
            "zoneA_Tmean_C": last["zoneA_Tmean_K"] - 273.15,
            "zoneB_Tmean_C": last["zoneB_Tmean_K"] - 273.15,
            "zoneC_Tmean_C": last["zoneC_Tmean_K"] - 273.15,
        }
    if "0.5C" in all_rows:
        summary["0.5C"]["validation"] = res if "res" in locals() else None
    with open(os.path.join(OUT_DIR, "summary_400Ah.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print("\n=== final summary (degC) ===")
    for label, s in summary.items():
        if label == "0.5C":
            continue
        print(f"{label}: Tmax={s['battery_Tmax_K']-273.15:.2f} "
              f"Tmean={s['battery_Tmean_K']-273.15:.2f} "
              f"Tmin={s['battery_Tmin_K']-273.15:.2f} dT={s['battery_deltaT_K']:.2f} "
              f"probes={[round(x,2) for x in s['probes_C']]}")
    if "0.5C" in summary:
        s = summary["0.5C"]
        print(f"0.5C final: Tmax={s['battery_Tmax_K']-273.15:.2f} "
              f"Tmean={s['battery_Tmean_K']-273.15:.2f} "
              f"Tmin={s['battery_Tmin_K']-273.15:.2f} dT={s['battery_deltaT_K']:.2f}")

    if len(all_rows) == 3:
        plot_bulk(all_rows)
        snaps = {
            "0.5C": [1800.0, 3600.0, 5400.0, 7056.0],
            "1C": [900.0, 1800.0, 2700.0, 3600.0],
            "3C": [300.0, 600.0, 900.0, 1200.0],
        }
        snap_names = {
            "0.5C": ["1800", "3600", "5400", "7056"],
            "1C": ["900", "1800", "2700", "3600"],
            "3C": ["300", "600", "900", "1200"],
        }
        snaps["0.5C_names"] = snap_names["0.5C"]
        snaps["1C_names"] = snap_names["1C"]
        snaps["3C_names"] = snap_names["3C"]
        plot_surface_profiles(CASES, geo_cache, snaps)
        plot_cross_sections(CASES, mesh_data)


if __name__ == "__main__":
    main()
