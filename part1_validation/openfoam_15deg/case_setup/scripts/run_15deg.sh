#!/bin/bash
source /opt/openfoam14/etc/bashrc
cd ~/OpenFOAM/mahamudul_hasan-14/run/naca0012_15deg_medium
decomposePar -force > log.decomposePar 2>&1
echo "START $(date)" > run_timing.txt
t0=$(date +%s)
mpirun -np 4 foamRun -parallel > log.foamRun 2>&1
rc=$?
t1=$(date +%s)
echo "END $(date) rc=$rc wall=$((t1-t0)) s" >> run_timing.txt
reconstructPar -latestTime > log.reconstructPar 2>&1
