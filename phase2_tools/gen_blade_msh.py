import gmsh, sys, time
step = r"C:\Users\zxar0\OneDrive\Desktop\4thYear\Battery_papers\SolidWorks\phase2_blade_cell.STEP"
hmax = float(sys.argv[1]) if len(sys.argv) > 1 else 6.0   # mm
htab = float(sys.argv[2]) if len(sys.argv) > 2 else 1.5   # mm
out_msh = sys.argv[3] if len(sys.argv) > 3 else r"C:\Users\zxar0\AppData\Local\Temp\opencode\blade.msh"

t0 = time.time()
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setString("Geometry.OCCTargetUnit", "M")
gmsh.model.add("blade")
gmsh.open(step)
vols = gmsh.model.getEntities(3)
xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(3, vols[0][1])
print("imported bbox m:", [round(v,6) for v in (xmin,ymin,zmin,xmax,ymax,zmax)], flush=True)

# Fragment the single solid with two boxes around the protruding tabs
pos_box = gmsh.model.occ.addBox(xmin - 1e-4, ymin, zmin, -xmin + 1e-4, ymax - ymin, zmax - zmin)
neg_box = gmsh.model.occ.addBox(0.96, ymin, zmin, xmax - 0.96 + 1e-4, ymax - ymin, zmax - zmin)
gmsh.model.occ.fragment(vols, [(3, pos_box), (3, neg_box)])
gmsh.model.occ.synchronize()

info = []
for dim, tag in gmsh.model.getEntities(3):
    bb = gmsh.model.getBoundingBox(dim, tag)
    mass = gmsh.model.occ.getMass(dim, tag)
    info.append((tag, bb, mass))
battery = [t for t, bb, m in info if -1e-5 < bb[0] < 1e-4 and bb[3] > 0.9 and m > 1e-4]
tabpos = [t for t, bb, m in info if bb[3] <= 1e-6 and bb[1] > 0.001]
tabneg = [t for t, bb, m in info if bb[0] >= 0.96 - 1e-6 and bb[1] > 0.001]
extra = [t for t, bb, m in info if t not in battery + tabpos + tabneg]
# remove box-minus-tab leftovers
gmsh.model.occ.remove([(3, t) for t in extra], recursive=True)
gmsh.model.occ.synchronize()
print("kept battery", battery, "tabpos", tabpos, "tabneg", tabneg, "removed", extra, flush=True)

# Classify remaining surfaces geometrically by bounding box
body_s, pos_s, neg_s = [], [], []
for dim, tag in gmsh.model.getEntities(2):
    bb = gmsh.model.getBoundingBox(dim, tag)
    is_interface_disk = (
        (bb[3] - bb[0] < 1e-6)
        and ((abs(bb[0]) < 1e-6) or (abs(bb[0] - 0.96) < 1e-6))
        and ((bb[4] - bb[1]) < 0.0135 * 0.99)
        and ((bb[5] - bb[2]) < 0.09 * 0.99)
    )
    if is_interface_disk:
        continue
    if bb[3] <= 1e-6 and bb[0] < -1e-6:
        pos_s.append(tag)
    elif bb[0] >= 0.96 - 1e-6 and bb[3] > 0.96 + 1e-6:
        neg_s.append(tag)
    else:
        body_s.append(tag)
gmsh.model.addPhysicalGroup(3, battery, name="battery_cells")
gmsh.model.addPhysicalGroup(3, tabpos, name="tab_pos")
gmsh.model.addPhysicalGroup(3, tabneg, name="tab_neg")
gmsh.model.addPhysicalGroup(2, body_s, name="body_wall")
gmsh.model.addPhysicalGroup(2, pos_s, name="tab_pos_wall")
gmsh.model.addPhysicalGroup(2, neg_s, name="tab_neg_wall")
print("surfaces: body", body_s, "pos", pos_s, "neg", neg_s, flush=True)

gmsh.option.setNumber("Mesh.MeshSizeMin", htab / 1000.0)
gmsh.option.setNumber("Mesh.MeshSizeMax", hmax / 1000.0)
f = gmsh.model.mesh.field.add("Distance")
gmsh.model.mesh.field.setNumbers(f, "SurfacesList", pos_s + neg_s)
gmsh.model.mesh.field.setNumber(f, "Sampling", 80)
th = gmsh.model.mesh.field.add("Threshold")
gmsh.model.mesh.field.setNumber(th, "InField", f)
gmsh.model.mesh.field.setNumber(th, "SizeMin", htab / 1000.0)
gmsh.model.mesh.field.setNumber(th, "SizeMax", hmax / 1000.0)
gmsh.model.mesh.field.setNumber(th, "DistMin", 0.002)
gmsh.model.mesh.field.setNumber(th, "DistMax", 0.03)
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
print("nodes:", len(ntags), "tet elements:", sum(len(e) for e in etags), "elapsed %.1fs" % (time.time()-t0), flush=True)
gmsh.write(out_msh)
print("wrote", out_msh, flush=True)
gmsh.finalize()
