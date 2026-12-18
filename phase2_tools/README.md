# Phase 2 helper scripts

These scripts were used to generate the Phase 2 mesh and post-process the results.

## Mesh generation

`gen_blade_msh.py` imports the SolidWorks STEP file, splits the body from the two
tabs with Gmsh OCC fragments, assigns physical groups, and writes an OpenFOAM-ready
`.msh` in metres.

Run with Windows Python (the WSL Python does not have `gmsh`):

```powershell
python gen_blade_msh.py 4 1.2 C:\path\to\blade_4_1p2.msh
```

Arguments: global mesh size in mm, tab-refinement size in mm, output `.msh`.
Edit the `step` path at the top of the script if the CAD file moves.

## Post-processing

`analyze_phase2.py` reads the OpenFOAM ascii `T`, `C` and `V` fields, computes
volume-weighted statistics, hot-core coordinates, energy balance, CSV/JSON files
and the temperature-history plot. `plot_phase2_slices.py` creates the mid-plane
and centreline plots.

Before running them, write cell centres and volumes in each region:

```bash
for REG in battery_cells tab_pos tab_neg; do
    postProcess -region "$REG" -time 0 -func writeCellCentres
    postProcess -region "$REG" -time 0 -func writeCellVolumes
done
```

Then, from Windows Python:

```powershell
python analyze_phase2.py
python plot_phase2_slices.py
```

The scripts contain the WSL case paths and the Windows output folder at the top;
edit `WSL_ROOT`, `CASES` and `OUT_DIR` if the project moves.

## Combined ParaView series

After `foamToVTK` has written the three region folders, run:

```bash
python3 make_combined_vtk.py
```

This creates `VTK/phase2_3d_1C_all.vtm.series` and
`VTK/phase2_3d_3C_all.vtm.series`. Open the `_all.vtm.series` file in ParaView
to load the body and both tabs together as one multiblock time series.
