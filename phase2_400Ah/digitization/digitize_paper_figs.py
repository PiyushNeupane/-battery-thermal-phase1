"""Digitise the 3-zone heat-generation values from Fig. 11a of

  Wang et al., Batteries 2026, 12, 412, DOI 10.3390/batteries12100412

and the T1-T5 thermocouple positions from Fig. 3.

Fig. 11a is the left column of the embedded image (fig11_native.png, 1542x931):
  four strips at DOD = 0.25, 0.50, 0.75, 0.98, each followed by a 6-band
  discrete colour bar. Red vertical lines mark the 3-zone cuts at x = 6 cm and
  x = 89 cm.

Method
  - Locate the 6 colour bands in each colour bar and fit a linear
    value-vs-pixel scale through the printed tick labels under the bar.
  - Assign each pixel of the strip (between cuts, excluding the red cut lines)
    to its nearest colour-bar band and average the band-midpoint values over
    zone A (0-6 cm), zone B (6-89 cm), zone C (89-96 cm).
  - Output values are in the colour-bar units. The colour bar is labelled
    W/m^2 in the paper figure but represents heat generation density
    (order kW/m^3); the script multiplies by 1000 to give W/m^3.

The paper does not publish the numeric zone averages, so these values are a
figure-digitised approximation (+/- half a colour band, about 1-5 %).
"""
import json
import os
import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
IMG = os.path.join(HERE, "fig11_native.png")

# Strip and colour-bar pixel row ranges (from the native 1542x931 image)
STRIPS = [(47, 122), (260, 336), (462, 537), (667, 742)]
BARS = [(146, 169), (359, 381), (560, 583), (766, 788)]
LABEL_BANDS = [(170, 210), (383, 420), (585, 620), (790, 830)]
DODS = [0.25, 0.50, 0.75, 0.98]
TICKS = {
    0.25: [2.69, 2.74, 2.77, 2.80, 2.84],
    0.50: [1.41, 1.45, 1.47, 1.49, 1.51],
    0.75: [3.61, 3.68, 3.73, 3.78, 3.83],
    0.98: [4.55, 5.87, 6.75, 7.63, 8.51],
}


def detect_label_centres(im, y0, y1):
    sub = im[y0:y1, :700]
    dark = sub.max(2) < 110
    dm = ndimage.binary_dilation(dark, structure=np.ones((3, 15)))
    lab, _ = ndimage.label(dm)
    out = []
    for i, sl in enumerate(ndimage.find_objects(lab)):
        xx0, xx1 = sl[1].start, sl[1].stop
        cnt = dark[sl].sum()
        if cnt > 30:
            out.append((0.5 * (xx0 + xx1), xx0, xx1, cnt))
    out.sort()
    return out


def band_ranges_and_colours(im, bar_y0, bar_y1, exclude=()):
    """Return [(x_center, rgb)] for the 6 colour bands of the bar.

    Colour boundaries are found from jumps in the column-averaged bar colour;
    columns near the red zone-marker lines (``exclude``) are interpolated away.
    """
    row = im[(bar_y0 + bar_y1) // 2]
    sat = (row.max(1) - row.min(1)) > 60
    xs = np.where(sat)[0]
    xs = xs[xs < 700]
    xb0, xb1 = int(xs.min()), int(xs.max())
    slab = np.median(im[bar_y0 + 2:bar_y1 - 2, xb0:xb1 + 1], axis=0)  # (W, 3)
    redcol = np.zeros(slab.shape[0], bool)
    for c in exclude:
        redcol[max(0, int(round(c - xb0)) - 4):int(round(c - xb0)) + 5] = True
    idx = np.arange(slab.shape[0])
    for ch in range(3):
        slab[redcol, ch] = np.interp(idx[redcol], idx[~redcol], slab[~redcol, ch])
    d = np.abs(np.diff(slab, axis=0)).sum(1)
    jump_idx = np.where(d > 45)[0] + 1
    bounds = [0]
    for j in jump_idx:
        if j - bounds[-1] > 20:
            bounds.append(int(j))
    if slab.shape[0] - 1 - bounds[-1] > 20:
        bounds.append(int(slab.shape[0] - 1))
    if len(bounds) != 7:
        raise RuntimeError(f"expected 7 band boundaries, got {bounds}")
    bands = []
    for k in range(6):
        x0, x1 = bounds[k], bounds[k + 1]
        xc = xb0 + 0.5 * (x0 + x1)
        rgb = np.median(slab[x0 + 2:x1 - 1], axis=0)
        bands.append((xc, rgb))
    return bands


def main():
    im = np.array(Image.open(IMG).convert("RGB")).astype(float)
    result = {"dods": [], "zones": [], "q_W_m3": {}, "q_kW_m3": {}}
    report = []
    for i, dod in enumerate(DODS):
        sy0, sy1 = STRIPS[i]
        by0, by1 = BARS[i]
        ly0, ly1 = LABEL_BANDS[i]
        labels = detect_label_centres(im, ly0, ly1)
        assert len(labels) == 5, (dod, labels)
        tick_x = np.array([l[0] for l in labels])
        tick_v = np.array(TICKS[dod])
        # linear least squares v = m*x + c
        m, c = np.polyfit(tick_x, tick_v, 1)
        # Red cut lines marking x = 6 cm and x = 89 cm
        sub = im[sy0 + 3:sy1 - 2]
        red = (sub[:, :, 0] > 235) & (sub[:, :, 1] < 25) & (sub[:, :, 2] < 25)
        prop = red.mean(0)
        cand = np.where(prop > 0.5)[0]
        cand = cand[cand < 700]
        clusters = []
        s = cand[0]
        p = cand[0]
        for x in cand[1:]:
            if x > p + 1:
                clusters.append((s, p))
                s = x
            p = x
        clusters.append((s, p))
        centres = [0.5 * (a + b) for a, b in clusters if b - a < 8]
        assert len(centres) == 2, (dod, clusters)

        bands = band_ranges_and_colours(im, by0, by1, exclude=centres)
        cols = np.array([b[1] for b in bands])
        band_mids = np.array([m * b[0] + c for b in bands])

        x6, x89 = centres[0], centres[1]
        ppc = (x89 - x6) / 83.0  # pixels per cm
        x0 = x6 - 6.0 * ppc
        x96 = x6 + 96.0 * ppc

        inner = im[sy0 + 4:sy1 - 3]
        flat = inner.reshape(-1, 3)
        d = ((flat[:, None, :] - cols[None, :, :]) ** 2).sum(2)
        lab = d.argmin(1).reshape(inner.shape[:2])
        W = inner.shape[1]
        xcoord = (np.arange(W) - x0) / ppc
        bad = np.zeros(W, bool)
        for cpx in centres:
            bad[int(cpx) - 3:int(cpx) + 4] = True
        zones = {
            "A": (xcoord >= 0.0) & (xcoord < 6.0),
            "B": (xcoord >= 6.0) & (xcoord < 89.0),
            "C": (xcoord >= 89.0) & (xcoord <= 96.0),
        }
        qz = {}
        for zn, mask in zones.items():
            mm = lab[:, mask & (~bad)]
            fr = np.bincount(mm.ravel(), minlength=6) / mm.size
            q = float((fr * band_mids).sum())
            qz[zn] = q
            report.append((dod, zn, q * 1e3, fr.round(3).tolist()))
        result["dods"].append(dod)
        result["q_kW_m3"][str(dod)] = qz
        result["q_W_m3"][str(dod)] = {k: v * 1e3 for k, v in qz.items()}
        print(f"DOD {dod:.2f}: scale v = {m:.6f}*x + {c:.4f}; band mids = "
              f"{[round(v, 3) for v in band_mids]}; cuts px {x6:.1f}/{x89:.1f}")
        print("   q [kW/m3]:", {k: round(v, 3) for k, v in qz.items()})

    print("\nFraction of each colour band per zone:")
    for dod, zn, qw, fr in report:
        print(f"  DOD {dod:.2f} zone {zn}: q={qw:8.1f} W/m3  fracs={fr}")

    out_json = os.path.join(HERE, "fig11_zone_q.json")
    with open(out_json, "w") as fh:
        json.dump(result, fh, indent=2)
    # CSV ready for OpenFOAM table entry (0.5C timeline, W/m3)
    t_pts = [(0.0, 0.25), (1800.0, 0.50), (3600.0, 0.75), (5400.0, 0.98)]
    # Note: t=0 uses DOD 0.25 value as the initial hold (documented assumption)
    out_csv = os.path.join(HERE, "fig11_zone_q.csv")
    with open(out_csv, "w") as fh:
        fh.write("DOD,zoneA_W_m3,zoneB_W_m3,zoneC_W_m3\n")
        for dod in DODS:
            v = result["q_W_m3"][str(dod)]
            fh.write(f"{dod:.2f},{v['A']:.3f},{v['B']:.3f},{v['C']:.3f}\n")
    print("\nwrote", out_json, "and", out_csv)

    # ---- Fig. 3 thermocouple positions (measured on page 6) ----------------
    # Body bar spans pt x = 221.00 to 485.72 (960 mm) at 600 dpi.
    # Dot centres measured in pt below.
    body_x0, body_x1 = 221.00, 485.72
    dot_pt = [237.20, 295.16, 353.36, 411.20, 469.28]
    x_mm = [(d - body_x0) / (body_x1 - body_x0) * 960.0 for d in dot_pt]
    print("\nT1..T5 x positions (mm):", [round(v, 1) for v in x_mm])
    print("snapped (mm):", [60.0, 270.0, 480.0, 690.0, 900.0])
    with open(os.path.join(HERE, "thermocouple_positions.json"), "w") as fh:
        json.dump({
            "x_mm_measured": [round(v, 1) for v in x_mm],
            "x_mm_used": [60.0, 270.0, 480.0, 690.0, 900.0],
            "x_m_used": [0.06, 0.27, 0.48, 0.69, 0.90],
            "note": "T1..T5 lie on the cell centreline, z = 61 mm, on the large face"
        }, fh, indent=2)


if __name__ == "__main__":
    main()
