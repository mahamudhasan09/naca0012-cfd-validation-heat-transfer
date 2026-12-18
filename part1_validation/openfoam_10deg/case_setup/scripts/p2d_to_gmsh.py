#!/usr/bin/env python3
"""Convert a NASA TMR 2D PLOT3D C-grid (NACA 0012, .p2dfmt) to a gmsh v2 ASCII
mesh (one cell thick in z) so OpenFOAM's gmshToFoam can read it.

Grid layout (from the TMR .nmf file, 1-based):
  i = 1..NI wraps around the C:   wake (lower) | airfoil | wake (upper)
  j = 1      : airfoil surface + wake cut;   j = NJ : far field
  i = 1, NI  : downstream far-field (outflow)
  Airfoil: i = iTEl .. NI+1-iTEl (e.g. 97..353 for 449x129)
  Wake cut: point (i,1) coincides with point (NI+1-i,1) -> merged here,
  so the wake becomes ordinary internal faces.

Usage: python3 p2d_to_gmsh.py grid.p2dfmt out.msh [span]
"""
import sys
import numpy as np

src, dst = sys.argv[1], sys.argv[2]
span = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0

with open(src) as f:
    tok = f.read().split()
nblk = int(tok[0]); assert nblk == 1
NI, NJ = int(tok[1]), int(tok[2])
vals = np.array(tok[3:3 + 2 * NI * NJ], dtype=float)
x = vals[:NI * NJ].reshape(NJ, NI).T      # x[i, j], i fastest in file
y = vals[NI * NJ:].reshape(NJ, NI).T

# Find the trailing-edge index on j=0: the wake points pair up as (i, NI-1-i)
iTE = 0
while iTE < NI // 2 and np.hypot(x[iTE, 0] - x[NI - 1 - iTE, 0],
                                 y[iTE, 0] - y[NI - 1 - iTE, 0]) < 1e-10:
    iTE += 1
iTE -= 1            # last coincident pair = trailing edge point (0-based)
iTEu = NI - 1 - iTE
print(f"grid {NI}x{NJ}: wake/TE pairs merged for i<= {iTE} (0-based); "
      f"airfoil i={iTE}..{iTEu}, TE at ({x[iTE,0]:.6f}, {y[iTE,0]:.3e})")

# 2D point id map with merging along the wake cut
pid = -np.ones((NI, NJ), dtype=np.int64)
n = 0
for j in range(NJ):
    for i in range(NI):
        if j == 0 and i > iTEu - 0 and i >= iTEu:   # upper wake + TE -> lower twin
            continue
        pid[i, j] = n; n += 1
for i in range(iTEu, NI):
    pid[i, 0] = pid[NI - 1 - i, 0]
npts2 = n
P = np.zeros((npts2, 2))
for j in range(NJ):
    for i in range(NI):
        P[pid[i, j]] = (x[i, j], y[i, j])

def nid(p, k):          # gmsh node id (1-based), k=0 front z=0, k=1 back z=span
    return int(p) + 1 + k * npts2

hexes, quads = [], []   # quads: (physTag, nodes)
for j in range(NJ - 1):
    for i in range(NI - 1):
        a, b, c, d = pid[i, j], pid[i + 1, j], pid[i + 1, j + 1], pid[i, j + 1]
        # orientation: want counter-clockwise in xy for positive volume
        area = ((P[b][0]-P[a][0])*(P[d][1]-P[a][1]) - (P[d][0]-P[a][0])*(P[b][1]-P[a][1]))
        q = (a, b, c, d) if area > 0 else (a, d, c, b)
        hexes.append([nid(v, 0) for v in q] + [nid(v, 1) for v in q])
        quads.append((4, [nid(v, 0) for v in q]))               # frontAndBack
        quads.append((4, [nid(v, 1) for v in q]))
# airfoil wall: j=0 edges between i=iTE..iTEu
for i in range(iTE, iTEu):
    a, b = pid[i, 0], pid[i + 1, 0]
    quads.append((1, [nid(a, 0), nid(b, 0), nid(b, 1), nid(a, 1)]))
# far field: j=NJ-1 and i=0 / i=NI-1 lines
for i in range(NI - 1):
    a, b = pid[i, NJ - 1], pid[i + 1, NJ - 1]
    quads.append((2, [nid(a, 0), nid(b, 0), nid(b, 1), nid(a, 1)]))
for ii in (0, NI - 1):
    for j in range(NJ - 1):
        a, b = pid[ii, j], pid[ii, j + 1]
        quads.append((2, [nid(a, 0), nid(b, 0), nid(b, 1), nid(a, 1)]))

with open(dst, "w") as f:
    f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
    f.write("$PhysicalNames\n4\n2 1 \"wall\"\n2 2 \"farfield\"\n"
            "2 4 \"frontAndBack\"\n3 10 \"fluid\"\n$EndPhysicalNames\n")
    f.write(f"$Nodes\n{2*npts2}\n")
    for k, z in ((0, 0.0), (1, span)):
        for p in range(npts2):
            f.write(f"{p+1+k*npts2} {P[p,0]:.15g} {P[p,1]:.15g} {z:g}\n")
    f.write("$EndNodes\n")
    ne = len(quads) + len(hexes)
    f.write(f"$Elements\n{ne}\n")
    e = 1
    for tag, nd in quads:
        f.write(f"{e} 3 2 {tag} {tag} " + " ".join(map(str, nd)) + "\n"); e += 1
    for nd in hexes:
        f.write(f"{e} 5 2 10 10 " + " ".join(map(str, nd)) + "\n"); e += 1
    f.write("$EndElements\n")
print(f"wrote {dst}: {2*npts2} nodes, {len(hexes)} hex cells, "
      f"{iTEu-iTE} wall faces")
