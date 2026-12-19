"""Calibrate the lumped end-cover heat source against the 0.5C experiments.

The paper's Eq. 18 gives total cover heat P_cover = I_app^2 R_cover but does
not publish R_cover.  Because the thermal problem is linear (constant k, cp),
a single extra 0.5C CFD run with 1 W of cover heat in each end zone gives the
unit response dT_unit (K per W per end).  We fit the per-end cover power Pc
to the 20 measured T1..T5 values in Table 2 of Wang et al. (Batteries 2026).
"""
import os
import json
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import analyze_400Ah as a

OUT_DIR = os.path.join(a.HERE, "results")
UNIT_CASE = os.path.join(a.WSL_ROOT, "phase2_400Ah_0p5C_coverUnit")
DODS = [0.25, 0.50, 0.75, 0.98]


def probe_matrix(rows):
    out = {}
    for dod in DODS:
        r = a.nearest_row(rows, a.SNAP_TIMES_0P5C[dod])
        out[dod] = np.array([r[p + "_K"] for p in a.PROBE_NAMES]) - 273.15
    return out


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    mesh = a.load_mesh_data(a.CASES["0.5C"])
    rows_b, _ = a.analyze_case("0.5C_base", a.CASES["0.5C"], mesh)
    rows_u, _ = a.analyze_case("0.5C_unit", UNIT_CASE, mesh)
    Tb = probe_matrix(rows_b)
    Tu = probe_matrix(rows_u)

    # arrays over all 20 points
    base_all, unit_all, exp_all, pap_all, labels = [], [], [], [], []
    for dod in DODS:
        for j, p in enumerate(a.PROBE_NAMES):
            base_all.append(Tb[dod][j])
            unit_all.append(Tu[dod][j] - Tb[dod][j])
            exp_all.append(a.EXP[dod][j])
            pap_all.append(a.PAPER3[dod][j])
            labels.append((dod, p))
    base_all = np.array(base_all)
    unit_all = np.array(unit_all)
    exp_all = np.array(exp_all)
    pap_all = np.array(pap_all)

    e0 = base_all - exp_all
    pc_fit = float(-np.dot(e0, unit_all) / np.dot(unit_all, unit_all))
    R_cover = pc_fit / (200.0 ** 2)      # ohm, 0.5C = 200 A
    print(f"unit-response max dT = {unit_all.max():.3f} K/W/end")
    print(f"least-squares Pc = {pc_fit:.4f} W/end (total {2*pc_fit:.4f} W), "
          f"R_cover = {R_cover*1e3:.5f} mOhm")

    def total_err(pred):
        e = pred - exp_all
        return dict(rmse=float(np.sqrt(np.mean(e ** 2))),
                    mae=float(np.mean(np.abs(e))),
                    max_abs=float(np.max(np.abs(e))))
    print("baseline  :", total_err(base_all))
    print("paper3zone:", total_err(pap_all))
    pred_fit = base_all + pc_fit * unit_all
    print("calibrated:", total_err(pred_fit))

    # alternative fits for sensitivity discussion
    alt = {}
    for tag, keep in (
        ("ends_only", np.array([p in ("T1", "T5") for _, p in labels])),
        ("centres_only", np.array([p in ("T2", "T3", "T4") for _, p in labels])),
        ("all_except_late_mean", np.ones(len(labels), dtype=bool)),
    ):
        if tag == "all_except_late_mean":
            # fit only DOD <= 0.75 to all probes (early-time calibration)
            keep = np.array([d <= 0.751 for d, _ in labels])
        if keep.sum() == 0 or np.dot(unit_all[keep], unit_all[keep]) == 0:
            continue
        pc = float(-np.dot(e0[keep], unit_all[keep]) /
                   np.dot(unit_all[keep], unit_all[keep]))
        alt[tag] = dict(
            Pc_W_per_end=pc, R_cover_mOhm=pc / 40000.0 * 1e3,
            fit_points=int(keep.sum()),
            error_vs_EXP=total_err(base_all + pc * unit_all))
    print("alternative fits:", json.dumps(alt, indent=2))

    # detailed calibrated table
    detail = {}
    csv_rows = []
    for dod in DODS:
        cfd_b = Tb[dod]
        cfd_c = Tb[dod] + pc_fit * (Tu[dod] - Tb[dod])
        err_c = cfd_c - np.array(a.EXP[dod])
        err_b = cfd_b - np.array(a.EXP[dod])
        detail[str(dod)] = {
            "time_s": a.SNAP_TIMES_0P5C[dod],
            "EXP_C": a.EXP[dod],
            "paper3zone_C": a.PAPER3[dod],
            "baseline_zoneonly_C": [round(float(x), 4) for x in cfd_b],
            "unit_cover_response_K_per_W_end": [round(float(x), 4)
                                                for x in (Tu[dod] - Tb[dod])],
            "calibrated_C": [round(float(x), 4) for x in cfd_c],
            "calibrated_minus_EXP_K": [round(float(x), 4) for x in err_c],
            "max_abs_err_K": float(np.max(np.abs(err_c))),
            "mean_abs_err_K": float(np.mean(np.abs(err_c))),
            "mean_T_EXP_C": float(np.mean(a.EXP[dod])),
            "mean_T_calibrated_C": float(np.mean(cfd_c)),
            "mean_T_rel_err_pct": float(
                (np.mean(a.EXP[dod]) - np.mean(cfd_c)) /
                np.mean(a.EXP[dod]) * 100.0),
            "probe_dT_calibrated_K": float(np.max(cfd_c) - np.min(cfd_c)),
            "probe_dT_EXP_K": float(np.max(a.EXP[dod]) - np.min(a.EXP[dod])),
        }
        row = {"DOD": dod, "time_s": a.SNAP_TIMES_0P5C[dod]}
        for j, p in enumerate(a.PROBE_NAMES):
            row[f"EXP_{p}"] = a.EXP[dod][j]
            row[f"paper3zone_{p}"] = a.PAPER3[dod][j]
            row[f"baseline_{p}"] = round(float(cfd_b[j]), 4)
            row[f"unit_resp_{p}_K_per_W"] = round(
                float(Tu[dod][j] - Tb[dod][j]), 5)
            row[f"calibrated_{p}"] = round(float(cfd_c[j]), 4)
            row[f"err_{p}"] = round(float(err_c[j]), 4)
        csv_rows.append(row)
        print(f"DOD {dod:.2f}: calibrated {np.round(cfd_c,2)} EXP {a.EXP[dod]} "
              f"err {np.round(err_c,2)} max {np.max(np.abs(err_c)):.2f}")

    with open(os.path.join(OUT_DIR, "cover_calibration.csv"), "w",
              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)
    with open(os.path.join(OUT_DIR, "cover_calibration.json"), "w") as fh:
        json.dump({
            "method": "linear superposition of 1 W/end unit cover CFD response",
            "current_A": 200.0,
            "fit_Pc_W_per_end": pc_fit,
            "fit_total_cover_W": 2.0 * pc_fit,
            "fit_R_cover_ohm": R_cover,
            "fit_R_cover_mOhm": R_cover * 1e3,
            "unit_response_K_per_W_end_max": float(unit_all.max()),
            "error_summary": {
                "baseline_zoneonly_vs_EXP": total_err(base_all),
                "paper3zone_vs_EXP": total_err(pap_all),
                "calibrated_vs_EXP": total_err(pred_fit),
            },
            "alternative_fits": alt,
            "snapshots": detail,
        }, fh, indent=2)

    # ---- plot: profiles and error summary -------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8))
    xs = np.array(a.PROBES_X) * 1e3
    cols = plt.cm.viridis(np.linspace(0.05, 0.9, 4))
    ax = axes[0]
    for c, dod in zip(cols, DODS):
        cb = Tb[dod]
        cc = cb + pc_fit * (Tu[dod] - cb)
        ax.plot(xs, a.EXP[dod], "o", color=c, ms=6, mfc="none", mew=1.5)
        ax.plot(xs, cc, "-", color=c, lw=2.0,
                label=f"DOD {dod:.2f}: cal. cover {pc_fit:.2f} W/end")
    ax.set_xlabel("x along cell (mm)")
    ax.set_ylabel("temperature (degC)")
    ax.set_title("0.5C validation: calibrated cover source (lines) vs EXP (circles)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    ax1 = axes[1]
    pc_grid = np.linspace(0, 2.5, 101)
    sse = np.array([np.sum((base_all + p * unit_all - exp_all) ** 2)
                    for p in pc_grid])
    ax1.plot(pc_grid, np.sqrt(sse / len(base_all)), "k-", lw=1.8)
    ax1.axvline(pc_fit, color="r", ls="--", lw=1.2,
                label=f"fit Pc = {pc_fit:.3f} W/end\nR_cover = {R_cover*1e3:.4f} mOhm")
    ax1.set_xlabel("cover power per end, Pc (W) at 0.5C")
    ax1.set_ylabel("RMSE of T1..T5 vs EXP (K)")
    ax1.set_title("RMSE vs assumed cover power (20 measured points)")
    ax1.grid(alpha=0.3)
    ax1.legend(fontsize=8)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "phase2_400Ah_cover_calibration.png")
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
