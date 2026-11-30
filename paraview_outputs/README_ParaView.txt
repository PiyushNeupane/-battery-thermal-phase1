ParaView files for Phase 1 physical cases
=========================================

1. Spatial temperature fields
-----------------------------
Open either of these VTK files/folders in ParaView:
  /home/piyush_neupne00/OpenFOAM/battery_project/phase1_2d_1C_physical/VTK
  /home/piyush_neupne00/OpenFOAM/battery_project/phase1_2d_3C_physical/VTK

For ParaView: File > Open > select the VTK folder or the generated case .vtk file.

2. Temperature history graph
----------------------------
Open this CSV in ParaView:
  /home/piyush_neupne00/OpenFOAM/battery_project/paraview_outputs/phase1_temperature_history.csv

Columns:
  case, time_s, T_min_K, T_max_K, T_avg_K, T_rise_from_initial_K

In ParaView, use Display > Plot Data after loading the CSV.

Recommended fixed colour range for comparing both cases:
  Minimum = 298.15 K
  Maximum = 331.01 K
