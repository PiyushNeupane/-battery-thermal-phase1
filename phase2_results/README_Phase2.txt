Phase 2 results: 3D BYD Blade 202 Ah LFP cell (adiabatic, solid conduction)
===========================================================================

Cases:
  ~/OpenFOAM/battery_project/phase2_3d_1C   (202 A, Q = 13993.14 W/m3, 3600 s)
  ~/OpenFOAM/battery_project/phase2_3d_3C   (606 A, Q = 125938.27 W/m3, 1200 s)

Files in this folder
--------------------
phase2_battery_hotspot_history.csv    time history per case (battery Tmin/Tmax/Tmean,
                                      hottest-cell and hot-core centroid coordinates,
                                      hot-core volume fraction and X extent, tab means,
                                      energy-balance error)
phase2_region_temperature_history.csv per-region extrema and extreme-cell coordinates
phase2_summary.json                   final values for both cases
phase2_temperature_history.png        temperature histories (battery + tabs)
phase2_temperature_slices.png         mid-plane X-Z temperature slice and centreline profile
phase2_summary.json                   Q_vol, final temperatures, energy balance

Final values (300 K initial)
----------------------------
1C, 3600 s: body Tmax 314.36 K, Tmean 314.35 K, Tmin 313.98 K, dT 0.38 K
            Al tab 314.06 K, Cu tab 313.97 K, hot-core centroid (478, 6.8, 45.1) mm
3C, 1200 s: body Tmax 343.09 K, Tmean 343.06 K, Tmin 340.31 K, dT 2.78 K
            Al tab 340.92 K, Cu tab 340.20 K, hot-core centroid (479, 6.7, 45.1) mm

Hotspot: the hottest zone is the central core of the blade body (not the tabs); the tabs
are local heat sinks in the adiabatic model. Cells within 1e-6 K of Tmax occupy 49% of
body volume at 1C (X = 242-713 mm) and 67% at 3C (X = 151-803 mm); the hot-plateau
centroid is listed above. The single hottest cell is one arbitrary point on the plateau.
Coldest point at 3C: (959.7, 7.95, 41.7) mm, next to the negative (copper) tab interface
at X = 960 mm, Z = 42.5 mm.

ParaView
--------
Open the generated VTK folders (untracked, local):
  /home/piyush_neupne00/OpenFOAM/battery_project/phase2_3d_1C/VTK
  /home/piyush_neupne00/OpenFOAM/battery_project/phase2_3d_3C/VTK
Each contains battery_cells, tab_pos, tab_neg region folders with T fields at every
written time.

Regenerate this analysis
------------------------
python C:\Users\zxar0\AppData\Local\Temp\opencode\analyze_phase2.py
python C:\Users\zxar0\AppData\Local\Temp\opencode\plot_phase2_slices.py
(Requires writeCellCentres and writeCellVolumes in each region's 0/ time directory:
 postProcess -region battery_cells -time 0 -func writeCellCentres
 postProcess -region battery_cells -time 0 -func writeCellVolumes
 and likewise for tab_pos, tab_neg.)

Assumptions summary
-------------------
Body rho 3340 kg/m3, cp 1050 J/kgK, k 2 W/mK; Al tab 2719/871/202.4; Cu tab 8960/385/400;
R = 0.4 mOhm assumed; irreversible Joule heat only; external walls adiabatic.
Geometry from SolidWorks STEP: body 960 x 13.5 x 90 mm; tab_pos D 9.1438 mm at Z 30 mm,
tab_neg D 8.6746 mm at Z 42.5 mm, both 10 mm long, centred at Y 6.75 mm.
