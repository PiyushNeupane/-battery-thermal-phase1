"""Lumped energy-balance check for the three Phase 2 400 Ah cases.

Integrates the volumetric heat-source tables (plus calibrated cover power)
with the body heat capacity and wall convection area, and compares the
result with the 3D CFD volume-mean battery temperature from history_*.csv.
"""
import os
import sys
import json
import csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import setup_400Ah_cases as s
import analyze_400Ah as a

T0 = s.T0
H = s.H_CONV
RHO = 3340.0
CP = 1050.0
V_BODY = 0.00316224
ZONE_V = {"A": 0.00019764, "B": 0.00273402, "C": 0.00023058}
C_TH = RHO * CP * V_BODY

CASES = [
    ("0.5C", "phase2_400Ah_0p5C", 1.0),
    ("1C", "phase2_400Ah_1C", 4.0),
    ("3C", "phase2_400Ah_3C", 36.0),
]


def load_probe_history(label):
    path = os.path.join(HERE, "results", f"history_{label}.csv")
    ts, Tm = [], []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            ts.append(float(r["time_s"]))
            Tm.append(float(r["battery_Tmean_K"]))
    return np.array(ts), np.array(Tm)


def main():
    cover_path = os.path.join(HERE, "results", "cover_calibration.json")
    with open(cover_path) as fh:
        pc_base = json.load(fh)["fit_Pc_W_per_end"]
    print(f"calibrated cover power at 0.5C: {pc_base:.5f} W per end")

    out = {}
    rows_out = []
    for label, cname, scale in CASES:
        case_dir = os.path.join(a.WSL_ROOT, cname)
        fc, area = a.read_body_wall_geometry(case_dir)
        A_wall = float(area.sum())
        UA = H * A_wall
        cfg = s.CASES[cname]
        tp = np.array(cfg["t_points"], dtype=float)
        qz = {k: [] for k in "ABC"}
        for dod in cfg["dod_points"]:
            for k in "ABC":
                qz[k].append(s.Q_ZONES[dod][k] * cfg["q_scale"])
        qz = {k: np.array(v) for k, v in qz.items()}
        pc_case = pc_base * scale

        end_t = float(cfg["end_time"])
        dt = 1.0
        n = int(round(end_t / dt))
        T = T0
        ts = [0.0]
        T_ode = [T]
        for i in range(1, n + 1):
            t = i * dt
            # table is held at its last value after the last point
            tt = min(t, tp[-1]) if t > tp[-1] else t
            q_avg = sum(np.interp(tt, tp, qz[k]) * ZONE_V[k] for k in "ABC") / V_BODY
            # sample at midpoint time for second-order-ish forcing
            tt_mid = t - 0.5 * dt
            tt_mid_c = min(tt_mid, tp[-1]) if tt_mid > tp[-1] else tt_mid
            q_avg = sum(np.interp(tt_mid_c, tp, qz[k]) * ZONE_V[k]
                        for k in "ABC") / V_BODY
            P = q_avg * V_BODY + 2.0 * pc_case
            T = (C_TH * T + dt * (UA * T0 + P)) / (C_TH + dt * UA)
            ts.append(t)
            T_ode.append(T)
        ts = np.array(ts)
        T_ode = np.array(T_ode)

        t_cfd, T_cfd = load_probe_history(label)
        ode_at = np.interp(t_cfd, ts, T_ode)
        diff = T_cfd - ode_at
        out[label] = {
            "wall_area_m2": A_wall,
            "UA_W_per_K": UA,
            "C_th_J_per_K": C_TH,
            "cover_power_per_end_W": pc_case,
            "max_abs_Tmean_difference_K": float(np.max(np.abs(diff))),
            "final_CFD_Tmean_K": float(T_cfd[-1]),
            "final_lumped_Tmean_K": float(ode_at[-1]),
            "final_difference_K": float(diff[-1]),
        }
        for t, tc, to in zip(t_cfd, T_cfd, ode_at):
            rows_out.append({
                "case": label, "time_s": t,
                "CFD_battery_Tmean_K": tc,
                "lumped_Tmean_K": float(to),
                "difference_K": float(tc - to),
            })
        print(label, out[label])
    with open(os.path.join(HERE, "results", "energy_balance.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    with open(os.path.join(HERE, "results", "energy_balance.csv"), "w",
              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)
    print("wrote results/energy_balance.json and .csv")


if __name__ == "__main__":
    main()
