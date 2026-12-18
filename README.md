# NACA 0012 airfoil: CFD validation and heat transfer

This is a small CFD project I did to learn how to set up a simulation properly and check it against real data before trusting it.

**Part 1** checks a 2D RANS setup (k-ω SST) for the NACA 0012 airfoil at Re = 6 million against NASA wind-tunnel data (Ladson, 1988).
**Part 2** uses the same checked setup to look at forced-convection heat transfer from the airfoil surface heated to 60 °C in 25 °C air.

The full write-up is in [`reports/NACA0012_CFD_Portfolio_Rabby.pdf`](reports/NACA0012_CFD_Portfolio_Rabby.pdf).

## Main results

| What I checked | Result |
|---|---|
| Lift vs experiment, 0° to 15° | within 3.5 % |
| Drag vs experiment | within about 6 % |
| SimScale vs OpenFOAM at 10° | lift agrees to 0.1 % |
| Heat transfer at 0° vs flat-plate formulas (Incropera) | between the two formulas (−7.5 % and +1.5 %) |
| Local Nusselt number, mid-chord | within 2 % of the turbulent correlation |
| Effect of angle of attack, 0° to 10° | total heat loss about the same, top surface +15 %, bottom −16 % |

![Lift and drag vs NASA data](part1_validation/plots/NACA0012_lift_drag_vs_NASA.png)
![Local Nusselt number](part2_heat_transfer/plots/local_Nu_vs_xc.png)
![Pressure field at 15 deg](part1_validation/plots/pressure_contour_15deg.png)

## Tools

- OpenFOAM 14 (openfoam.org), run with `foamRun` and the `incompressibleFluid` module on WSL2 Ubuntu
- SimScale (for the 0°, 5° and 10° runs in Part 1)
- Python 3 with NumPy and Matplotlib for post-processing
- Mesh: NASA TMR structured C-grid, 449 × 129

## Folder layout

```
part1_validation/
  openfoam_10deg/     OpenFOAM case files (0/, constant/, system/) and mesh conversion script
  openfoam_15deg/     same case at 15 deg, plus run and post-processing scripts
  plots/              figures used in the report
  simscale_results.csv
part2_heat_transfer/
  case_0deg/ case_5deg/ case_10deg/   OpenFOAM case files with the temperature equation added
  scripts/            build, run and post-processing scripts
  plots/              figures
  results.csv         CL, CD, Nu and h for each angle
data/                 NASA experimental and reference CFD data used for comparison
reports/              PDF reports
```

## How to rerun a case

1. Download the NASA grid `n0012_449-129.p2dfmt` from the NASA Turbulence Modeling Resource (turbmodels.larc.nasa.gov).
2. Convert it with `python3 p2d_to_gmsh.py n0012_449-129.p2dfmt naca.msh`, then run `gmshToFoam naca.msh` inside the case folder.
3. Run `checkMesh`, then `decomposePar` and `mpirun -np 4 foamRun -parallel`.
4. Run `reconstructPar -latestTime` and the post-processing scripts.

The OpenFOAM cases use scaled units (U = 1 m/s, ν = 1.667 × 10⁻⁷ m²/s) so that Re = 6 × 10⁶ with a 1 m chord.

## References

- Ladson, C. L. (1988). NASA TM-4074.
- NASA Langley Turbulence Modeling Resource, 2D NACA 0012 validation case.
- Gregory, N. and O'Reilly, C. L. (1970). ARC R&M 3726.
- Menter, F. R. (1994). AIAA Journal 32(8).
- Incropera, F. P. et al. Fundamentals of Heat and Mass Transfer, Chapter 7.

Md. Mahamudul Hasan Rabby, BUET
