#!/bin/bash
set -e
cd ~/OpenFOAM/mahamudul_hasan-14/run/naca0012_15deg_medium
src=../naca0012_10deg_medium
cp -r $src/0 $src/constant $src/system $src/scripts $src/log.checkMesh .
C=0.965925826289068; S=0.258819045102521
sed -i "s/(0.984807753012208 0.17364817766693 0)/($C $S 0)/; s/at 10 deg angle of attack: (cos10, sin10, 0)/at 15 deg angle of attack: (cos15, sin15, 0)/" 0/U
sed -i "s/^aoa 10;/aoa 15;/; s/liftDir=(-0.17364817766693 0.984807753012208 0)/liftDir=(-$S $C 0)/; s/dragDir=(0.984807753012208 0.17364817766693 0)/dragDir=($C $S 0)/" system/controlDict
grep -n "Uinf" 0/U | head -3; grep -n "aoa\|Dir" system/controlDict; ls 0 constant
