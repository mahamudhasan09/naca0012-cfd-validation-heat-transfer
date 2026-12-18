"""Post-processing for the heated NACA 0012 cases (run in WSL with python3).

Wall heat transfer from the converged passive-scalar temperature field:
  dT/dn at the wall = (T_wall - T_cell) / d    (d = wall-normal distance of the first cell centre;
                                                 y+ < 1 so T is linear across the first cell)
  q   = k_air * (T_wall - T_cell)/d             (nut = 0 at the wall, so only molecular conduction)
  h   = q / (T_wall - T_inf)
  Nu_c = h c / k_air = c (T_wall - T_cell) / (d (T_wall - T_inf))   <- independent of the gas properties
Air properties (only needed for h and q): k_air = 0.0261 W/m K (air at 25 C, Incropera Table A.4).
"""
import os, sys, glob, csv, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import foamio as f

RUN = glob.glob('/home/*/OpenFOAM/*-14/run')[0]
OUT = '/mnt/e/Thesis/CFD portfolio/NACA0012/Part2_heated'
ANG = [0, 5, 10]
TW, TINF, C, RE, PR, KAIR = 333.15, 298.15, 1.0, 6.0e6, 0.713, 0.0261
START, NW = 228896, 256              # wall patch faces (constant/polyMesh/boundary)

M = RUN + '/heated_meshascii'
P = f.read_points(M + '/constant/polyMesh/points')
own = f.read_labels(M + '/constant/polyMesh/owner')[START:START+NW]
faces = f.read_faces(M + '/constant/polyMesh/faces', START, NW)
Cc = f.read_field(M + '/constant/C')
Cf = f.read_field(M + '/constant/C', 'wall')
depth = P[:, 2].max() - P[:, 2].min()

# unit normals and face widths (2D: area / depth)
n = np.zeros((NW, 3)); ds = np.zeros(NW)
for i, fc in enumerate(faces):
    p = P[fc]
    a = 0.5 * np.cross(p[2] - p[0], p[3] - p[1])
    A = np.linalg.norm(a); n[i] = a / A; ds[i] = A / depth
dist = np.abs(np.einsum('ij,ij->i', Cf - Cc[own], n))

def latest(case):
    t = [d for d in os.listdir(case) if d.replace('.', '').isdigit() and d != '0']
    return max(t, key=float)

def surface_arc(xs, ys):
    """arc length from the leading edge for points already sorted LE->TE"""
    s = np.concatenate([[np.hypot(xs[0], ys[0])], np.hypot(np.diff(xs), np.diff(ys))])
    return np.cumsum(s)

results = []
for a in ANG:
    case = f'{RUN}/naca0012_heated_{a}deg'
    t = latest(case)
    T = f.read_field(f'{case}/{t}/T')
    Nu_c = C * (TW - T[own]) / dist / (TW - TINF)          # local Nu based on chord
    h = Nu_c * KAIR / C
    up = Cf[:, 1] > 0
    rows = []; side_avg = {}
    for side, m in (('upper', up), ('lower', ~up)):
        idx = np.where(m)[0]; idx = idx[np.argsort(Cf[idx, 0])]
        s = surface_arc(Cf[idx, 0], Cf[idx, 1])
        side_avg[side] = np.sum(h[idx] * ds[idx]) / np.sum(ds[idx])
        for j, k in enumerate(idx):
            rows.append([side, Cf[k, 0], Cf[k, 1], s[j], h[k], h[k]*(TW-TINF), Nu_c[k], Nu_c[k]*s[j]/C, RE*s[j]/C])
    h_tot = np.sum(h * ds) / np.sum(ds)
    with open(f'{OUT}/run_{a}deg/wall_heat_transfer.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['side', 'x/c', 'y/c', 's/c_arc_from_LE', 'h_W_m2K', 'q_W_m2', 'Nu_chord', 'Nu_x(arc)', 'Re_x(arc)'])
        for r in rows: w.writerow([r[0]] + ['%.6g' % v for v in r[1:]])
    # forces: last line of forceCoeffs.dat
    fc = glob.glob(f'{case}/postProcessing/forceCoeffs*/0/forceCoeffs.dat')[0]
    F = f.read_dat(fc)
    # how steady is the answer? change of CL/CD over the last 1000 iterations
    last = F[-1]; prev = F[F[:, 0] <= last[0] - 1000][-1]
    results.append(dict(alpha=a, iters=int(last[0]), CL=last[3], CD=last[2], Cm=last[1],
                        dCL_1000=abs(last[3]-prev[3]), dCD_1000=abs(last[2]-prev[2]),
                        h_avg=h_tot, h_upper=side_avg['upper'], h_lower=side_avg['lower'],
                        Nu_avg=h_tot*C/KAIR, Nu_upper=side_avg['upper']*C/KAIR, Nu_lower=side_avg['lower']*C/KAIR,
                        Q_per_m=np.sum(h*ds)*(TW-TINF), time=t))
    print(results[-1])

with open(f'{OUT}/results.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(results[0].keys())); w.writeheader()
    for r in results: w.writerow({k: ('%.6g' % v if isinstance(v, float) else v) for k, v in r.items()})
