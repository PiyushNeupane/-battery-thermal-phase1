"""Generate a conformal pure-hexahedral CHT mesh for the Phase 3 6-cell sub-pack.

Computational domain (metres, converted to mm for gmsh):
  * cells:   6 x (0.960 x 0.027 x 0.122) boxes at Y centres -0.075..+0.075
             on a 0.030 m pitch, bottom at z = 0 (terminals omitted, see README)
  * plate:   aluminium cold plate frame x -0.016..0.976, y +-0.1035,
             z -0.026..0.000, with a 0.160 x 0.020 m coolant channel
             (y +-0.080, z -0.022..-0.002) plus two 4 mm side compression
             plates at y [-0.0935,-0.0895] and [0.0895,0.0935], z 0..0.122
  * coolant: water volume inside the channel, x -0.016..0.976

The 6 mm cold-plate end caps and the dia. 14 mm nozzles outside the coolant
cavity are omitted; the coolant enters/leaves across the full channel
cross-section at x = -0.016 and x = +0.976.

Method
------
A 2D Y-Z cross-section is built from shared-point/shared-edge rectangles and
meshed with transfinite quads.  The section is extruded along X in three
conformal pieces: left 16 mm, central 960 mm (96 cells, 10 mm), right 16 mm.
Interfaces are shared topological faces, so the resulting hexahedral mesh is
conformal across every solid/solid and solid/fluid region.

Outputs:
  phase3_6cell_plate.msh      gmsh v2.2 ASCII (for gmshToFoam in WSL)
  phase3_6cell_plate_meta.json
"""
import os
import json
import math
import time
import gmsh
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_MSH = os.path.join(HERE, "phase3_6cell_plate.msh")
OUT_META = os.path.join(HERE, "phase3_6cell_plate_meta.json")

# ---- geometry (m) ----------------------------------------------------------
L_CELL = 0.960
H_CELL = 0.122
T_CELL = 0.027
PITCH = 0.030
Y_CENTERS = [(i - 2.5) * PITCH for i in range(6)]

# cold plate frame
X_PLATE0 = -0.016
X_PLATE1 = 0.976
CP_HALF_W = 0.1035
CP_Z_BOT = -0.026
CP_Z_TOP = 0.0
CP_TOP_T = 0.002
CP_BOT_T = 0.004
CH_HALF_W = 0.080
CH_Z_TOP = CP_Z_TOP - CP_TOP_T       # -0.002
CH_Z_BOT = CH_Z_TOP - 0.020          # -0.022
CH_Z_MID = 0.5 * (CH_Z_TOP + CH_Z_BOT)

# side plates
SIDE_Y_IN = 0.0895
SIDE_Y_OUT = 0.0935

# mesh resolution
NX_MAIN = 96                         # 10 mm along X; zone boundaries at 60/890 mm
NX_END = 2                           # 8 mm in 16 mm plate ends
NZ_PLATE_SKIN = 2                    # 2 mm top / 4 mm bottom walls
NZ_CHANNEL = 14                      # 1.43 mm across the 20 mm coolant height
NZ_CELL = 16                         # 7.6 mm through cell height Z
NZ_SIDE = 16

# Global Y segmentation (breakpoints at all geometric features).  Every
# Y-Z rectangle is cut at these breakpoints so shared edges always match.
Y_BREAKS = [
    -0.1035, -0.0935, -0.0895, -0.0885, -0.0800,
    -0.0615, -0.0585, -0.0315, -0.0285, -0.0015,
     0.0015,  0.0285,  0.0315,  0.0585,  0.0615,
     0.0800,  0.0885,  0.0895,  0.0935,  0.1035,
]
Y_NY = {
    (-0.1035, -0.0935): 3,
    (-0.0935, -0.0895): 2,
    (-0.0895, -0.0885): 1,
    (-0.0885, -0.0800): 3,
    (-0.0800, -0.0615): 5,
    (-0.0615, -0.0585): 1,
    (-0.0585, -0.0315): 8,
    (-0.0315, -0.0285): 1,
    (-0.0285, -0.0015): 8,
    (-0.0015,  0.0015): 1,
    ( 0.0015,  0.0285): 8,
    ( 0.0285,  0.0315): 1,
    ( 0.0315,  0.0585): 8,
    ( 0.0585,  0.0615): 1,
    ( 0.0615,  0.0800): 5,
    ( 0.0800,  0.0885): 3,
    ( 0.0885,  0.0895): 1,
    ( 0.0895,  0.0935): 2,
    ( 0.0935,  0.1035): 3,
}


def y_intervals(y0, y1):
    """Global Y intervals inside [y0,y1]."""
    break_set = [round(y, 6) for y in Y_BREAKS]
    a, b = round(y0, 6), round(y1, 6)
    assert a in break_set and b in break_set, (a, b)
    out = []
    for ia, ib in zip(break_set[:-1], break_set[1:]):
        if ia >= a - 1e-9 and ib <= b + 1e-9:
            out.append((ia, ib, Y_NY[(round(ia, 4), round(ib, 4))]))
    return out


def main():
    t0 = time.time()
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Binary", 0)
    gmsh.option.setNumber("Mesh.SaveAll", 0)
    gmsh.model.add("phase3_6cell_plate")
    g = gmsh.model.geo

    pts = {}
    lines = {}
    curve_n = {}
    faces = []          # (surface_tag, group, description)

    def point(y, z):
        key = (round(y, 9), round(z, 9))
        if key not in pts:
            pts[key] = g.addPoint(0.0, y, z)
        return pts[key]

    def signed_line(a, b, n):
        if a == b:
            raise ValueError("degenerate line")
        lo, hi = (a, b) if a < b else (b, a)
        key = (lo, hi)
        if key not in lines:
            lines[key] = g.addLine(lo, hi)
            curve_n[key] = n
            # transfinite sets the number of NODES (n cells + 1 nodes)
            g.mesh.setTransfiniteCurve(lines[key], n + 1)
        else:
            if curve_n[key] != n:
                raise ValueError(f"curve {key}: n={n} vs existing {curve_n[key]}")
        return lines[key] if a == lo else -lines[key]

    def add_face(y0, y1, z0, z1, ny, nz, group, desc):
        p00 = point(y0, z0)
        p10 = point(y1, z0)
        p11 = point(y1, z1)
        p01 = point(y0, z1)
        tags = [
            signed_line(p00, p10, ny),   # bottom, +y
            signed_line(p10, p11, nz),   # right, +z
            signed_line(p11, p01, ny),   # top, -y
            signed_line(p01, p00, nz),   # left, -z
        ]
        loop = g.addCurveLoop(tags)
        s = g.addPlaneSurface([loop])
        g.mesh.setTransfiniteSurface(s)
        g.mesh.setRecombine(2, s)
        faces.append((s, group, desc))
        return s

    # ---- plate frame: top strip, bottom strip, left/right strips --------
    for (ya, yb, ny) in y_intervals(-CP_HALF_W, CP_HALF_W):
        add_face(ya, yb, CH_Z_TOP, 0.0, ny, NZ_PLATE_SKIN,
                 "plate_frame", f"plate_top_{ya}_{yb}")
        add_face(ya, yb, CP_Z_BOT, CH_Z_BOT, ny, NZ_PLATE_SKIN,
                 "plate_frame", f"plate_bottom_{ya}_{yb}")

    for (ya, yb, ny) in y_intervals(-CP_HALF_W, -CH_HALF_W):
        add_face(ya, yb, CH_Z_BOT, CH_Z_TOP, ny, NZ_CHANNEL,
                 "plate_frame", f"plate_left_{ya}_{yb}")
    for (ya, yb, ny) in y_intervals(CH_HALF_W, CP_HALF_W):
        add_face(ya, yb, CH_Z_BOT, CH_Z_TOP, ny, NZ_CHANNEL,
                 "plate_frame", f"plate_right_{ya}_{yb}")

    # ---- coolant ---------------------------------------------------------
    for (ya, yb, ny) in y_intervals(-CH_HALF_W, CH_HALF_W):
        add_face(ya, yb, CH_Z_BOT, CH_Z_TOP, ny, NZ_CHANNEL,
                 "coolant", f"coolant_{ya}_{yb}")

    # ---- six cells -------------------------------------------------------
    for ic, yc in enumerate(Y_CENTERS):
        y0, y1 = yc - T_CELL / 2, yc + T_CELL / 2
        for (ya, yb, ny) in y_intervals(y0, y1):
            add_face(ya, yb, 0.0, H_CELL, ny, NZ_CELL,
                     "cells", f"cell{ic}_{ya}_{yb}")

    # ---- side compression plates ----------------------------------------
    for side, (ya, yb) in enumerate(((-SIDE_Y_OUT, -SIDE_Y_IN),
                                     (SIDE_Y_IN, SIDE_Y_OUT))):
        for (y0, y1, ny) in y_intervals(ya, yb):
            add_face(y0, y1, 0.0, H_CELL, ny, NZ_SIDE,
                     "side_plate", f"side{side}_{y0}_{y1}")

    # group the 2D input surfaces by block group
    by_group = {}
    group_of_face = {}
    for s, grp, desc in faces:
        by_group.setdefault(grp, []).append(s)
        group_of_face[s] = grp
    print("2D cross-section faces:", len(faces),
          {k: len(v) for k, v in by_group.items()}, flush=True)
    g.synchronize()

    vol_group = {}        # 3D volume tag -> block group

    def parse_extrude(out, tags, dx, nx):
        assert len(out) == 6 * len(tags), (len(out), len(tags))
        result = []
        for i, tag in enumerate(tags):
            block = out[6 * i: 6 * i + 6]
            if not (block[0][0] == 2 and block[1][0] == 3):
                raise RuntimeError(f"unexpected extrude block {block}")
            top_surf, vol = block[0][1], block[1][1]
            vol_group[vol] = group_of_face[tag]
            result.append((tag, top_surf, vol))
        return result

    # ---- left 16 mm plate + coolant extension ---------------------------
    left_faces = by_group["plate_frame"] + by_group["coolant"]
    outA = g.extrude([(2, t) for t in left_faces], X_PLATE0, 0.0, 0.0,
                     numElements=[NX_END], recombine=True)
    A = parse_extrude(outA, left_faces, X_PLATE0, NX_END)
    g.synchronize()

    # ---- central 960 mm: all regions ------------------------------------
    central_faces = [s for s, _, _ in faces]
    outB = g.extrude([(2, t) for t in central_faces], L_CELL, 0.0, 0.0,
                     numElements=[NX_MAIN], recombine=True)
    B = parse_extrude(outB, central_faces, L_CELL, NX_MAIN)
    topB = {tag: top for tag, top, vol in B}
    g.synchronize()

    # ---- right 16 mm plate + coolant extension --------------------------
    right_faces = [t for t in left_faces]
    right_inputs = [topB[t] for t in right_faces]
    top_to_group = {topB[t]: group_of_face[t] for t in right_faces}
    for top, grp in top_to_group.items():
        group_of_face[top] = grp
    outC = g.extrude([(2, t) for t in right_inputs],
                     X_PLATE1 - L_CELL, 0.0, 0.0,
                     numElements=[NX_END], recombine=True)
    C = parse_extrude(outC, right_inputs, X_PLATE1 - L_CELL, NX_END)
    # map top input surface back to original face group (already added above)
    g.synchronize()

    # sanity: extruded volumes and top-surface tags
    surf_bb = {}
    for dim, tag in gmsh.model.getEntities(2):
        surf_bb[tag] = gmsh.model.getBoundingBox(dim, tag)
    for tag, top, vol in A:
        bb = surf_bb[top]
        assert abs(bb[0] - X_PLATE0) < 1e-9 and abs(bb[3] - X_PLATE0) < 1e-9
    for tag, top, vol in B:
        bb = surf_bb[top]
        assert abs(bb[0] - L_CELL) < 1e-9 and abs(bb[3] - L_CELL) < 1e-9
    for inp, top, vol in C:
        bb = surf_bb[top]
        assert abs(bb[0] - X_PLATE1) < 1e-9 and abs(bb[3] - X_PLATE1) < 1e-9

    inlet_tags = set(top for tag, top, vol in A if group_of_face[tag] == "coolant")
    outlet_tags = set(top for inp, top, vol in C
                      if top_to_group[inp] == "coolant")
    assert len(inlet_tags) == 11 and len(outlet_tags) == 11, \
        (len(inlet_tags), len(outlet_tags))

    # ---- physical volumes ------------------------------------------------
    phys_vols = {
        "cells": [v for v, grp in vol_group.items() if grp == "cells"],
        "plate": [v for v, grp in vol_group.items()
                  if grp in ("plate_frame", "side_plate")],
        "coolant": [v for v, grp in vol_group.items() if grp == "coolant"],
    }
    vol_tags = {}
    for name, vols in phys_vols.items():
        tag = gmsh.model.addPhysicalGroup(3, sorted(vols))
        gmsh.model.setPhysicalName(3, tag, name)
        vol_tags[name] = tag
        print(f"physical volume {name}: {len(vols)} sub-volumes", flush=True)

    # ---- physical surfaces: inlet, outlet, ambient ----------------------
    ambient = []
    for dim, s in gmsh.model.getEntities(2):
        up, down = gmsh.model.getAdjacencies(dim, s)
        up = [int(v) for v in up]
        if len(up) <= 1:
            if s in inlet_tags:
                continue
            if s in outlet_tags:
                continue
            regs = {vol_group[v] for v in up}
            if "coolant" in regs:
                raise RuntimeError(f"unexpected external coolant surface {s} {regs}")
            if not regs or not regs.issubset({"cells", "plate_frame", "side_plate"}):
                raise RuntimeError(f"unclassified external surface {s} {regs}")
            ambient.append(s)
    for name, tags in (("inlet", sorted(inlet_tags)),
                       ("outlet", sorted(outlet_tags)),
                       ("ambient", sorted(ambient))):
        ptag = gmsh.model.addPhysicalGroup(2, tags)
        gmsh.model.setPhysicalName(2, ptag, name)
        print(f"physical surface {name}: {len(tags)} faces", flush=True)

    # check inlet/outlet are single-volume coolant faces
    for s in inlet_tags | outlet_tags:
        up, _ = gmsh.model.getAdjacencies(2, s)
        regs = {vol_group[int(v)] for v in up}
        assert regs == {"coolant"}, (s, regs)

    # ---- mesh -----------------------------------------------------------
    gmsh.model.mesh.generate(3)
    etypes, etags, enodes = gmsh.model.mesh.getElements(3)
    assert etypes == [5], f"not pure hex: {etypes}"
    n_hex = sum(len(e) for e in etags)
    print("3D elements: pure hex =", n_hex, flush=True)
    gmsh.write(OUT_MSH)

    # Analytic hex counts per region (gmsh getElements(3, vol) returns all 3D
    # elements in this version, so count from the structured extrusion instead).
    ny_all = sum(Y_NY.values())
    ny_left = sum(Y_NY[(round(a, 4), round(b, 4))]
                  for a, b, _ in y_intervals(-CP_HALF_W, -CH_HALF_W))
    ny_right = sum(Y_NY[(round(a, 4), round(b, 4))]
                   for a, b, _ in y_intervals(CH_HALF_W, CP_HALF_W))
    plate_frame_per_layer = 2 * ny_all * NZ_PLATE_SKIN \
        + ny_left * NZ_CHANNEL + ny_right * NZ_CHANNEL
    coolant_per_layer = (2 * CH_HALF_W / (2 * CP_HALF_W) * 0 + 0)
    # coolant spans: outer 5 + gap1 + cells 8 + gaps + 5 => 47 Y elements
    ny_cool = sum(Y_NY[(round(a, 4), round(b, 4))]
                  for a, b, _ in y_intervals(-CH_HALF_W, CH_HALF_W))
    coolant_per_layer = ny_cool * NZ_CHANNEL
    layer_central = NX_MAIN
    layer_all = NX_MAIN + 2 * NX_END
    per_region = {
        "cells": 6 * 8 * NZ_CELL * layer_central,
        "plate": (plate_frame_per_layer * layer_all
                  + 2 * 2 * NZ_SIDE * layer_central),
        "coolant": coolant_per_layer * layer_all,
    }
    assert sum(per_region.values()) == int(n_hex), (per_region, n_hex)

    # analytic volumes (m3)
    cell_vol = L_CELL * T_CELL * H_CELL
    plate_frame_area = (CP_HALF_W * 2 * (CP_Z_TOP - CP_Z_BOT)
                        - 2 * CH_HALF_W * (CH_Z_TOP - CH_Z_BOT))
    plate_frame_vol = plate_frame_area * (X_PLATE1 - X_PLATE0)
    side_vol = 2 * L_CELL * (SIDE_Y_OUT - SIDE_Y_IN) * H_CELL
    coolant_vol = 2 * CH_HALF_W * (CH_Z_TOP - CH_Z_BOT) * (X_PLATE1 - X_PLATE0)
    meta = {
        "units": "m",
        "mesh_file": os.path.basename(OUT_MSH),
        "mesh_type": "conformal pure hexahedral, extruded structured Y-Z section",
        "counts": {
            "hex_cells": int(n_hex),
            "x_layers_central": NX_MAIN,
            "x_layers_end_each": NX_END,
            "y_elements_across_plate": sum(Y_NY.values()),
            "cells_region": per_region["cells"],
            "plate_region": per_region["plate"],
            "coolant_region": per_region["coolant"],
        },
        "resolutions_mm": {
            "dx_central": L_CELL / NX_MAIN * 1e3,
            "dx_ends": (X_PLATE1 - L_CELL) / NX_END * 1e3,
            "dz_plate_top": CP_TOP_T / NZ_PLATE_SKIN * 1e3,
            "dz_coolant": (CH_Z_TOP - CH_Z_BOT) / NZ_CHANNEL * 1e3,
            "dz_cells": H_CELL / NZ_CELL * 1e3,
        },
        "geometry_m": {
            "X_min": X_PLATE0, "X_max": X_PLATE1,
            "Y_half_plate": CP_HALF_W, "Z_bottom": CP_Z_BOT, "Z_top": H_CELL,
            "cell_y_centers": Y_CENTERS,
            "channel_y_half": CH_HALF_W,
            "channel_z": [CH_Z_BOT, CH_Z_TOP],
            "inlet_x": X_PLATE0, "outlet_x": X_PLATE1,
        },
        "physical_volumes": {k: int(v) for k, v in vol_tags.items()},
        "analytic_volumes_m3": {
            "cells_all_six": 6 * cell_vol,
            "plate_frame": plate_frame_vol,
            "side_plates_two": side_vol,
            "plate_total": plate_frame_vol + side_vol,
            "coolant": coolant_vol,
        },
        "notes": [
            "Terminals/lugs are present in the CAD but omitted from this thermal mesh.",
            "6 mm cold-plate end caps and dia. 14 mm nozzles are outside the coolant cavity and omitted.",
            "1 mm thermal interface material is applied as a contact resistance on cells_to_plate in the OpenFOAM case.",
            "Three X length zones align with the 10 mm X mesh: zoneA 0-60 mm, zoneB 60-890 mm, zoneC 890-960 mm.",
        ],
    }
    with open(OUT_META, "w") as fh:
        json.dump(meta, fh, indent=2)
    print("wrote", OUT_MSH, "and", OUT_META, flush=True)
    print(json.dumps(meta["counts"], indent=2))
    print("analytic volumes:", json.dumps(meta["analytic_volumes_m3"], indent=2))
    print("elapsed %.1f s" % (time.time() - t0), flush=True)
    gmsh.finalize()


if __name__ == "__main__":
    main()
