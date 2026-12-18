#!/bin/bash
# Builds the three heated-airfoil cases (0, 5, 10 deg) from the validated 10 deg case.
# Flow setup is unchanged (Re 6e6, k-omega SST, NASA 449x129 mesh); temperature T is
# added as a passive scalar with the scalarTransport function object.
set -e
source /opt/openfoam14/etc/bashrc
RUN=$HOME/OpenFOAM/$USER-14/run
SRC=$RUN/naca0012_10deg_medium
for A in 0 5 10; do
  C=$RUN/naca0012_heated_${A}deg
  rm -rf $C; mkdir -p $C
  cp -r $SRC/0 $SRC/constant $SRC/system $C/
  cd $C
  case $A in
    0)  UX=1; UY=0 ;;
    5)  UX=0.996194698091746; UY=0.0871557427476582 ;;
    10) UX=0.984807753012208; UY=0.17364817766693 ;;
  esac
  # inflow direction (x-y plane, z is the empty 2D direction)
  sed -i "s/^Uinf .*/Uinf            ($UX $UY 0);/" 0/U
  sed -i "s|^// Velocity.*|// Velocity [m/s]. \|U\| = 1 m/s at $A deg angle of attack: (cos a, sin a, 0)|" 0/U
  # force directions: drag along the flow, lift normal to it
  sed -i "s/^aoa .*/aoa $A;/" system/controlDict
  sed -i "s/liftDir=([^)]*)/liftDir=(-$UY $UX 0)/; s/dragDir=([^)]*)/dragDir=($UX $UY 0)/" system/controlDict
  sed -i "s/liftDir=(-0 /liftDir=(0 /" system/controlDict
  sed -i "s/residuals(p, U, k, omega)/residuals(p, U, k, omega, T)/" system/controlDict
  sed -i "s/^endTime .*/endTime         12000;                 \/\/ max iterations/" system/controlDict
  sed -i "s/^writeFormat .*/writeFormat     ascii;                 \/\/ ascii so the python post-processing can read it/" system/controlDict
  # temperature transport function object (inserted at the top of the functions list)
  python3 - <<'PY'
s=open('system/controlDict').read()
fo='''functions
{
    // Temperature as a passive scalar: dT/dt + div(phi T) = div(D grad T)
    // D = alphal*nu + alphat*nut = nu/Pr + nut/Prt  (Pr = 0.713, Prt = 0.85)
    T
    {
        type            scalarTransport;
        libs            ("libsolverFunctionObjects.so");
        field           T;
        diffusivity     viscosity;
        alphal          1.40252454418;   // 1/Pr  = 1/0.713
        alphat          1.17647058824;   // 1/Prt = 1/0.85
        writeControl    writeTime;
    }
'''
s=s.replace('functions\n{\n',fo,1)
open('system/controlDict','w').write(s)
PY
  # schemes and solver settings for T
  sed -i 's|^    div(phi,omega).*|&\n    div(phi,T)      bounded Gauss linearUpwind grad(T);       // 2nd order, same as k/omega|' system/fvSchemes
  sed -i 's|^    grad(omega).*|&\n    grad(T)         cellLimited Gauss linear 1;|' system/fvSchemes
  sed -i 's/"(U|k|omega)"/"(U|k|omega|T)"/' system/fvSolution
  sed -i 's/equations { U 0.9; "(k|omega)" 0.7; }/equations { U 0.9; "(k|omega)" 0.7; T 0.9; }/' system/fvSolution
  sed -i 's/^numberOfSubdomains .*/numberOfSubdomains 2;/' system/decomposeParDict
  cat > 0/T <<'TT'
FoamFile { format ascii; class volScalarField; object T; }
// Temperature [K]. Passive scalar (no effect on the flow): air 25 C, airfoil surface 60 C
dimensions      [0 0 0 1 0 0 0];
internalField   uniform 298.15;
boundaryField
{
    wall          { type fixedValue; value uniform 333.15; }            // heated surface, 60 C
    farfield      { type inletOutlet; inletValue uniform 298.15; value uniform 298.15; } // 25 C where air flows in, zero gradient where it flows out
    frontAndBack  { type empty; }
}
TT
  decomposePar -force > log.decomposePar 2>&1
  echo "built $C"
done
