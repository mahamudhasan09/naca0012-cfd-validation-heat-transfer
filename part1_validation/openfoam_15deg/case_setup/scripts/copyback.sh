#!/bin/bash
set -e
C=~/OpenFOAM/mahamudul_hasan-14/run/naca0012_15deg_medium
OUT="/mnt/e/Thesis/CFD portfolio/NACA0012/run_15deg_medium"
mkdir -p "$OUT/case_setup/constant"
cp -r $C/0 $C/system $C/scripts $C/log.checkMesh $C/log.foamRun $C/log.decomposePar $C/log.reconstructPar $C/log.sampleSurfaces $C/run_timing.txt "$OUT/case_setup/"
cp $C/constant/momentumTransport $C/constant/physicalProperties $C/constant/polyMesh/boundary "$OUT/case_setup/constant/"
cp $C/postProcessing/forceCoeffs*/0/forceCoeffs.dat $C/postProcessing/residuals*/0/residuals.dat "$OUT/"
cp $C/postProcessing/yPlus/0/yPlus.dat "$OUT/case_setup/"
mkdir -p "$OUT/case_setup/scripts"
mv "$OUT/setup_15deg.sh" "$OUT/run_15deg.sh" "$OUT/post_15deg.sh" "$OUT/post_15deg.py" "$OUT/copyback.sh" "$OUT/case_setup/scripts/"
ls -la "$OUT" "$OUT/case_setup"
