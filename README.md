# Battery Thermal Modeling: Phase 1 and Phase 2

OpenFOAM cases for single-cell battery heat conduction.

## Phase 1: 2D single-cell heat conduction

`laplacianFoam`, 2D X-Y broad-face model (full 13 mm thickness, one empty Z cell).

| Case | Current | Heat source | Duration | Initial T | Final T |
|------|--------:|------------:|---------:|----------:|--------:|
| 1C physical | 7 A | 0.00304 K/s | 3600 s | 298.15 K | 309.10 K |
| 3C physical | 21 A | 0.02738 K/s | 1200 s | 298.15 K | 331.01 K |

### Cell (Huo et al.)

- Rectangular 7 Ah cell: 118 x 63 x 13 mm
- Density 2500 kg/m3, specific heat 1000 J/kgK, conductivity 3 W/mK
- Thermal diffusivity 1.2e-6 m2/s

### Assumptions

- Effective internal resistance 0.015 ohm (assumed, not measured).
- Only irreversible Joule heat is included; entropic heat is neglected.
- All external walls are adiabatic (`walls { type zeroGradient; }`); no convection is modelled.
- The 2D X-Y model does not resolve through-thickness gradients.

### Run

```bash
source /usr/lib/openfoam/openfoam2412/etc/bashrc
cd phase1_2d_1C_physical
blockMesh
checkMesh
laplacianFoam
```

---

## Phase 2: 3D BYD Blade cell (202 Ah LFP)

Transient 3D solid heat conduction in the blade body plus two tabs, solved with
`chtMultiRegionFoam` (solid-only: `fluid (); solid (battery_cells tab_pos tab_neg);`).

Reference: Harshini M., "Blade Battery: A Specially Designed Power Delivery Battery,"
*International Journal of Engineering Technology and Management Sciences*, Special Issue 1,
Vol. 7, April 2023, pp. 408-411, DOI: 10.46647/ijetms.2023.v07si01.068.

### Geometry (from `SolidWorks/phase2_blade_cell.STEP`)

| Part | Size / shape | Volume |
|------|--------------|-------:|
| Battery body (X = length, Y = thickness, Z = width) | 960 x 13.5 x 90 mm | 1.1664e-3 m3 |
| Positive tab (Al assumed) | cylinder D = 9.1438 mm, 10 mm long, centred at Z = 30.0 mm, Y = 6.75 mm, at X = 0 end | 6.51e-7 m3 |
| Negative tab (Cu assumed) | cylinder D = 8.6746 mm, 10 mm long, centred at Z = 42.5 mm, Y = 6.75 mm, at X = 960 mm end | 5.85e-7 m3 |

Note: the STEP model tabs differ from the requested 6 mm posts and from the
945 x 90.5 mm reference drawing (~138 Ah). The paper's 960 x 90 x 13.5 mm, 202 Ah,
3.2 V, 646.4 Wh, 1.17 L, 3.9 kg data are used as the design basis; the STEP tabs are
meshed as built.

### Material and heat-source assumptions

| Region | rho (kg/m3) | cp (J/kgK) | k (W/mK) | Basis |
|--------|------------:|-----------:|---------:|-------|
| battery_cells | 3340 | 1050 | 2.0 | mass 3.9 kg / 1.167 L; cp and k assumed representative for an LFP pouch/prismatic cell |
| tab_pos (aluminium) | 2719 | 871 | 202.4 | assumed tab material |
| tab_neg (copper) | 8960 | 385 | 400.0 | assumed tab material |

- Effective resistance R = 0.4 mOhm (assumed; no measured internal resistance).
- Only irreversible Joule heating is modelled; reversible entropic heat is neglected
  because dU/dT was not available.
- Initial temperature 300 K. All external surfaces of body and tabs are adiabatic
  (`zeroGradient`); no convection or radiation.
- Body-to-tab interfaces use `compressible::turbulentTemperatureRadCoupledMixed`
  with `kappaMethod solidThermo` on both sides.

| Case | Current | Total heat | Volumetric source | Duration | Output interval |
|------|--------:|-----------:|------------------:|---------:|----------------:|
| 1C | 202 A | 16.3216 W | 13993.14 W/m3 | 3600 s | 300 s |
| 3C | 606 A | 146.8944 W | 125938.27 W/m3 | 1200 s | 150 s |

### Mesh and numerics

- Gmsh linear tetrahedral mesh of the STEP geometry: 4 mm global size, 1.2 mm near tabs.
- 26,199 nodes, 109,632 tetrahedra; refined 6 mm / 1.5 mm test mesh (36,057 tets) was rejected.
- `splitMeshRegions` gives 105,982 battery cells, 1,890 positive-tab cells,
  1,760 negative-tab cells. `checkMesh` OK for all regions (max non-orthogonality 67.3,
  max skewness 0.846, volumes OK).
- `chtMultiRegionFoam`, Euler time scheme, `deltaT = 5 s`, `nOuterCorrectors = 10`,
  `PCG`/`DIC` for h (tolerance 1e-7, relTol 0.01; hFinal relTol 0).
- Heat source applied with `scalarSemiImplicitSource` (`volumeMode specific`, `h (Q 0);`)
  in `constant/battery_cells/fvOptions`.
- Energy-balance check: domain-mean temperature agrees with the adiabatic analytical
  estimate `T0 + Q_total t / C_th` to within 5e-5 K in both cases.

### Results (end of discharge)

| Case | Battery Tmax (K) | Battery Tmean (K) | Battery Tmin (K) | Battery dT (K) | Al tab mean (K) | Cu tab mean (K) | Hot-core centroid (mm) |
|------|-----------------:|------------------:|-----------------:|---------------:|----------------:|----------------:|-----------------------:|
| 1C, 3600 s | 314.36 | 314.35 | 313.98 | 0.38 | 314.06 | 313.97 | (478.2, 6.8, 45.1) |
| 3C, 1200 s | 343.09 | 343.06 | 340.31 | 2.78 | 340.92 | 340.20 | (479.0, 6.7, 45.1) |

### Hotspot interpretation

- The hottest zone is the broad central core of the blade, not the tabs. Cells within
  1e-6 K of Tmax occupy 49% of the body volume at 1C and 67% at 3C, spanning
  X = 242-713 mm at 1C and X = 151-803 mm at 3C. The volume-weighted centroid of this
  hot plateau is the cell centre: (478.2, 6.8, 45.1) mm at 1C and (479.0, 6.7, 45.1) mm at 3C.
  The single hottest mesh cell is one arbitrary point on that flat plateau (430.1, 9.9, 53.2) mm.
- The tabs act as local heat sinks in the adiabatic model. The coldest point is
  (959.7, 7.95, 41.7) mm, immediately beside the negative (copper) tab interface at
  X = 960 mm, Z = 42.5 mm. Tabs run cooler than the body (about 0.3 K at 1C and 2.2-2.9 K at 3C).
- Temperature gradients are confined to roughly 80-100 mm from each end because the high-conductivity
  tabs spread heat, while thermal diffusion over 1 h is only about 45 mm
  (alpha = k/(rho cp) = 5.7e-7 m2/s). The middle of the blade is therefore nearly isothermal.

### Post-processing outputs

- `phase2_results/phase2_battery_hotspot_history.csv`: time histories of battery Tmin/Tmax/Tmean,
  hotspot coordinates, tab mean temperatures and energy-balance error.
- `phase2_results/phase2_region_temperature_history.csv`: per-region extrema and extreme locations.
- `phase2_results/phase2_temperature_history.png`, `phase2_temperature_slices.png`: plots.
- `phase2_results/phase2_summary.json`: final values for both cases.
- ParaView: open `phase2_3d_1C/VTK` or `phase2_3d_3C/VTK` (region sub-folders `battery_cells`,
  `tab_pos`, `tab_neg`; VTK series are generated by `foamToVTK -region <region> -fields T`).

### Run

```bash
source /usr/lib/openfoam/openfoam2412/etc/bashrc
cd phase2_3d_1C
checkMesh -region battery_cells
chtMultiRegionFoam
```

Same commands in `phase2_3d_3C`.

### Caveats

- R = 0.4 mOhm, cp = 1050 J/kgK, k = 2 W/mK and tab materials are assumptions pending
  measured or manufacturer data.
- The adiabatic boundary condition makes the absolute temperature rise follow the lumped
  energy balance; it does not represent cooling. Add convective or cold-plate boundary
  conditions for a cooled-cell hotspot study.
- Constant properties and a uniform body heat source are used; local current collection
  and tab Joule heating are neglected.

---

## Phase 2 redo: 3D 400 Ah energy-storage Blade cell (Wang et al. 2026)

The 202 Ah baseline above is superseded for Phase 2 by the 400 Ah
960 x 27 x 122 mm energy-storage Blade cell from:

> Wang et al., *Batteries* 2026, 12, 412. https://doi.org/10.3390/batteries12100412

Three `chtMultiRegionFoam` solid-only cases were built with the paper's
3-zone heat-source scheme (zones A 0-60 mm, B 60-890 mm, C 890-960 mm,
digitised from Fig. 11) and `h = 13 W/m2K`, `Ta = T0 = 300.15 K` on all walls:

| Case | Current | Duration | Heat source | Purpose |
|---|---:|---:|---|---|
| `phase2_400Ah_0p5C` | 200 A | 7200 s | digitised 3-zone q(t) + calibrated end-cover source | validation vs Tables 2-3 |
| `phase2_400Ah_1C` | 400 A | 3600 s | q x 4, time x 0.5, cover x 4 | prediction |
| `phase2_400Ah_3C` | 1200 A | 1200 s | q x 36, time / 6, cover x 36 | prediction |

Key assumptions (all documented in `phase2_400Ah/README.md`):
`rho = 3340 kg/m3`, `cp = 1050 J/kgK`, isotropic `k = 2 W/mK` for the body;
Al positive and Cu negative tabs; the paper's cover heat source
`P_cover = I_app^2 R_cover` is lumped into the end zones A and C, with the
unpublished `R_cover` calibrated at 0.5C from a linear unit-response CFD run.

Results and validation tables are in `phase2_400Ah/results/`.

## Phase 3 CAD: 6-cell 400 Ah sub-pack + cold plate

`phase3_cad/make_phase3_subpack.py` (gmsh 4.15 OCC) builds the Phase 3 CAD:

- six 400 Ah Blade cells (960 x 27 x 122 mm, reference-style lugs) on a
  30 mm pitch along Y (177 mm stack width, 3 mm gaps);
- aluminium liquid cold plate 960 x 207 x 26 mm: 2 mm top wall, 160 x 20 mm
  straight rectangular coolant channel, 4 mm base, 22 mm end headers with
  dia. 14 mm ports and dia. 20 x 12 mm nozzles;
- separate closed coolant fluid volume for conjugate heat transfer meshing;
- two 4 mm side compression plates.

Outputs in `phase3_cad/`: `phase3_6cell_subpack.step`,
`phase3_6cell_subpack.stl`, `phase3_6cell_subpack_preview.png`,
`phase3_6cell_subpack_meta.json` and `README.md`.
