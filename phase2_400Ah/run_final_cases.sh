#!/bin/bash
# Run the three Phase 2 400 Ah final (with calibrated cover heat) cases in parallel.
source /usr/lib/openfoam/openfoam2412/etc/bashrc
ROOT=/home/piyush_neupne00/OpenFOAM/battery_project
for c in phase2_400Ah_0p5C phase2_400Ah_1C phase2_400Ah_3C; do
    cd "$ROOT/$c" || exit 1
    nohup chtMultiRegionFoam > log.chtMultiRegionFoam 2>&1 &
    echo "$c started pid $!"
done
