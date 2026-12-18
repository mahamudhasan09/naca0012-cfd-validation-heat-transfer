#!/bin/bash
# Runs the three heated cases at the same time, 2 MPI cores each (6 cores total).
# --bind-to none: otherwise each mpirun pins its ranks to cores 0-1 and the three runs fight over the same 2 cores.
source /opt/openfoam14/etc/bashrc
RUN=$HOME/OpenFOAM/$USER-14/run
for A in 0 5 10; do
  ( cd $RUN/naca0012_heated_${A}deg
    S=$(date +%s); echo "START $(date)" > run_timing.txt
    mpirun -np 2 --bind-to none foamRun -parallel > log.foamRun 2>&1; rc=$?
    echo "END $(date) rc=$rc wall=$(( $(date +%s)-S )) s" >> run_timing.txt
    reconstructPar -latestTime > log.reconstructPar 2>&1 ) &
done
wait
echo ALLDONE
