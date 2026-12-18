#!/bin/bash
source /opt/openfoam14/etc/bashrc
cd ~/OpenFOAM/mahamudul_hasan-14/run/naca0012_15deg_medium
foamPostProcess -latestTime -dict system/sampleSurfaces > log.sampleSurfaces 2>&1
tail -2 log.sampleSurfaces
OUT="/mnt/e/Thesis/CFD portfolio/NACA0012/run_15deg_medium"
python3 "$OUT/post_15deg.py" "$PWD" "$OUT" "/mnt/e/Thesis/CFD portfolio/NACA0012/data"
grep -i "yPlus\|y+" log.foamRun | tail -2
tail -4 postProcessing/yPlus/0/yPlus.dat
