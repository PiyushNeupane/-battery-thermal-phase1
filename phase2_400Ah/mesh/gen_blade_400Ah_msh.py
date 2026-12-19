"""Gmsh mesh for the 400 Ah BYD Blade cell (Phase 2 3D thermal model).

Imports SolidWorks/phase3_400Ah_blade_cell.step (960 x 27 x 122 mm body,
reference-drawing terminal lugs), fragments the body at x = 60 mm and
x = 890 mm into the three Fig. 11 heat-source zones, and assigns OpenFOAM
physical groups:

    3D  battery_cells  (all three body zones, one cellZone)
        tab_pos        positive lug (Al)
        tab_neg        negative lug (Cu)
    2D  body_wall      outer cell surfaces
        tab_pos_wall   outer positive-lug surfaces
        tab_neg_wall   outer negative-lug surfaces

Interfaces between the body zones and between body and lugs are internal
and are not assigned to a physical surface group; splitMeshRegions creates
the region coupling patches from the three volume cell zones.

Run with Windows Python (gmsh 4.15):

    python gen_blade_400Ah_msh.py [hmax_mm] [htab_mm] [out.msh]
"""
import os
import sys
import time
import json
import gmsh

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_STEP = os.path.abspath(os.path.join(
    HERE, "..", "..", "..", "SolidWorks", "phase3_400Ah_blade_cell.step"))
DEFAULT_OUT = os.path.join(os.environ.get("TEMP", HERE), "blade_400Ah.msh")

L = 0.960
T_BODY = 0.027
H_BODY = 0.122
X_ZONE_AB = 0.060
X_ZONE_BC = 0.890
EPS = 1.0e-4  # 0.1 mm box overhang so the tool boxes cleanly enclose cut faces

STEP = sys.argv[4] if len(sys.argv) > 4 else DEFAULT_STEP
hmax = float(sys.argv[1]) if len(sys.argv) > 1 else 6.0   # mm
htab = float(sys.argv[2]) if len(sys.argv) > 2 else 1.2   # mm
out_msh = sys.argv[3] if len(sys.argv) > 3 else DEFAULT_OUT


def main():
    t0 = time.time()
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setString("Geometry.OCCTargetUnit", "M")
    gmsh.model.add("blade_400Ah")
    gmsh.open(STEP)

    vols = gmsh.model.getEntities(3)
    print("imported volume entities:", vols, flush=True)
    assert len(vols) == 1, "expected a single fused solid in the STEP"
    bb = gmsh.model.getBoundingBox(3, vols[0][1])
    print("imported bbox [m]:", [round(v, 6) for v in bb], flush=True)

    xmin, ymin, zmin, xmax, ymax, zmax = bb
    if not (abs(xmin + 0.021) < 1e-5 and abs(xmax - 0.981) < 1e-5
            and abs(ymax - ymin - T_BODY) < 1e-5
            and abs(zmax - zmin - H_BODY) < 1e-5):
        raise RuntimeError(f"unexpected STEP bbox {bb}")

    occ = gmsh.model.occ
    # Boxes: pos lug, neg lug, body zone A (x<60 mm), body zone C (x>890 mm).
    # y/z are extended by EPS so the boxes cut cleanly through the whole solid.
    y0, y1 = ymin - EPS, ymax + EPS
    z0, z1 = zmin - EPS, zmax + EPS
    pos_box = occ.addBox(xmin - EPS, y0, z0, -xmin + EPS, y1 - y0, z1 - z0)
    neg_box = occ.addBox(L, y0, z0, xmax - L + EPS, y1 - y0, z1 - z0)
    a_box = occ.addBox(0.0, y0, z0, X_ZONE_AB, y1 - y0, z1 - z0)
    c_box = occ.addBox(X_ZONE_BC, y0, z0, L - X_ZONE_BC, y1 - y0, z1 - z0)

    occ.fragment(vols, [(3, pos_box), (3, neg_box), (3, a_box), (3, c_box)])
    occ.synchronize()

    info = []
    for dim, tag in gmsh.model.getEntities(3):
        bb = gmsh.model.getBoundingBox(dim, tag)
        mass = occ.getMass(dim, tag)
        info.append((tag, bb, mass))
        print(f"  vol {tag}: x=[{bb[0]:.5f},{bb[3]:.5f}] "
              f"y=[{bb[1]:.5f},{bb[4]:.5f}] z=[{bb[2]:.5f},{bb[5]:.5f}] "
              f"V={mass:.6e}", flush=True)

    tol_xy = 1.0e-4
    body_allowed_y = (-5e-5, T_BODY + 5e-5)
    body_allowed_z = (-5e-5, H_BODY + 5e-5)
    zones = {}
    tabpos, tabneg, extra = [], [], []
    for tag, bb, mass in info:
        inside_body_yz = (bb[1] >= body_allowed_y[0] and bb[4] <= body_allowed_y[1]
                          and bb[2] >= body_allowed_z[0] and bb[5] <= body_allowed_z[1])
        inside_body_x = bb[0] >= -tol_xy and bb[3] <= L + tol_xy
        if inside_body_yz and inside_body_x and mass > 1e-4:
            if abs(bb[3] - X_ZONE_AB) < tol_xy and abs(bb[0]) < tol_xy:
                zones["A"] = tag
            elif abs(bb[0] - X_ZONE_AB) < tol_xy and abs(bb[3] - X_ZONE_BC) < tol_xy:
                zones["B"] = tag
            elif abs(bb[0] - X_ZONE_BC) < tol_xy and abs(bb[3] - L) < tol_xy:
                zones["C"] = tag
            else:
                raise RuntimeError(f"unclassified body volume {tag}: {bb}")
        elif inside_body_yz and bb[3] <= tol_xy and mass < 5e-5:
            tabpos.append(tag)
        elif inside_body_yz and bb[0] >= L - tol_xy and mass < 5e-5:
            tabneg.append(tag)
        else:
            extra.append(tag)

    if set(zones) != {"A", "B", "C"} or len(tabpos) != 1 or len(tabneg) != 1:
        raise RuntimeError(f"classification failed: zones={zones} "
                           f"tabpos={tabpos} tabneg={tabneg} extra={extra}")

    print("zones:", zones, "tab_pos:", tabpos, "tab_neg:", tabneg,
          "removing leftovers:", extra, flush=True)
    if extra:
        occ.remove([(3, t) for t in extra], recursive=True)
        occ.synchronize()

    body = [zones[k] for k in ("A", "B", "C")]
    body_set = set(body)

    # After removing the tool leftovers, a kept surface belongs to the outer
    # boundary iff it has exactly one upward-adjacent (kept) volume.
    body_s, pos_s, neg_s, internal_s = [], [], [], []
    for dim, tag in gmsh.model.getEntities(2):
        up, down = gmsh.model.getAdjacencies(2, tag)
        if len(up) != 1:
            internal_s.append(tag)
            continue
        vol = up[0]
        if vol in body_set:
            body_s.append(tag)
        elif vol == tabpos[0]:
            pos_s.append(tag)
        elif vol == tabneg[0]:
            neg_s.append(tag)
        else:
            raise RuntimeError(f"surface {tag} adjacent to unknown volume {vol}")

    print(f"boundary surfaces: body_wall={len(body_s)} "
          f"tab_pos_wall={len(pos_s)} tab_neg_wall={len(neg_s)} "
          f"internal={len(internal_s)}", flush=True)
    assert body_s and pos_s and neg_s

    gmsh.model.addPhysicalGroup(3, body, name="battery_cells")
    gmsh.model.addPhysicalGroup(3, tabpos, name="tab_pos")
    gmsh.model.addPhysicalGroup(3, tabneg, name="tab_neg")
    gmsh.model.addPhysicalGroup(2, body_s, name="body_wall")
    gmsh.model.addPhysicalGroup(2, pos_s, name="tab_pos_wall")
    gmsh.model.addPhysicalGroup(2, neg_s, name="tab_neg_wall")

    # Mesh sizes: global hmax, refined to htab around the two lugs
    gmsh.option.setNumber("Mesh.MeshSizeMin", htab / 1000.0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", hmax / 1000.0)
    f = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f, "SurfacesList", pos_s + neg_s)
    gmsh.model.mesh.field.setNumber(f, "Sampling", 100)
    th = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(th, "InField", f)
    gmsh.model.mesh.field.setNumber(th, "SizeMin", htab / 1000.0)
    gmsh.model.mesh.field.setNumber(th, "SizeMax", hmax / 1000.0)
    gmsh.model.mesh.field.setNumber(th, "DistMin", 0.002)
    gmsh.model.mesh.field.setNumber(th, "DistMax", 0.030)
    gmsh.model.mesh.field.setAsBackgroundMesh(th)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(3)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.model.mesh.optimize()

    ntags, coords, _ = gmsh.model.mesh.getNodes()
    etypes, etags, enodes = gmsh.model.mesh.getElements(3)
    ncells = sum(len(e) for e in etags)
    print("nodes:", len(ntags), "cells:", ncells,
          "elapsed %.1fs" % (time.time() - t0), flush=True)

    gmsh.write(out_msh)
    print("wrote", out_msh, flush=True)

    meta = {
        "step": STEP,
        "hmax_mm": hmax,
        "htab_mm": htab,
        "nodes": int(len(ntags)),
        "cells": int(ncells),
        "zones": {k: int(v) for k, v in zones.items()},
        "tab_pos_vol": int(tabpos[0]),
        "tab_neg_vol": int(tabneg[0]),
        "body_wall_surfaces": len(body_s),
        "tab_pos_wall_surfaces": len(pos_s),
        "tab_neg_wall_surfaces": len(neg_s),
    }
    with open(os.path.splitext(out_msh)[0] + "_meta.json", "w") as fh:
        json.dump(meta, fh, indent=2)
    gmsh.finalize()


if __name__ == "__main__":
    main()
