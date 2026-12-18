#!/usr/bin/env python3
"""Post-processing for the NACA 0012 alpha = 15 deg OpenFOAM case.

Usage (in WSL):  python3 post_15deg.py <case_dir> <out_dir> <data_dir>
Writes forces CSV, residual / CL-CD history plots, surface Cp plot,
velocity and pressure contours, and results.json (numbers for summary.txt).
"""
import glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.path import Path

case, out, data = sys.argv[1:4]
AOA = 15.0
NAVG = 100


def read_dat(pattern):
    f = sorted(glob.glob(os.path.join(case, "postProcessing", pattern)))
    rows = []
    for fn in f:  # restarts write new time folders; concatenate, keep last value per iteration
        for line in open(fn):
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            try:
                rows.append([float(x) if x != "N/A" else np.nan for x in parts])
            except ValueError:
                pass
    a = np.array(rows)
    _, idx = np.unique(a[:, 0][::-1], return_index=True)
    return a[::-1][idx]


# ---------------- force coefficients ----------------
fc = read_dat("forceCoeffs*/*/forceCoeffs.dat")
# columns: Time Cm Cd Cl Cl(f) Cl(r)
it, Cm, Cd, Cl = fc[:, 0], fc[:, 1], fc[:, 2], fc[:, 3]
np.savetxt(os.path.join(out, "forces_15deg.csv"), fc[:, :4], delimiter=",",
           header="iteration,CM_quarter_chord,CD,CL", comments="", fmt=["%d", "%.10e", "%.10e", "%.10e"])
last = slice(-NAVG, None)
res = dict(
    iterations=int(it[-1]),
    CL=float(Cl[last].mean()), CD=float(Cd[last].mean()), CM=float(Cm[last].mean()),
    CL_std=float(Cl[last].std()), CD_std=float(Cd[last].std()), CM_std=float(Cm[last].std()),
    CL_range_last1000=float(np.ptp(Cl[-1000:])), CD_range_last1000=float(np.ptp(Cd[-1000:])),
)

# ---------------- residuals ----------------
rs = read_dat("residuals*/*/residuals.dat")
names = ["p", "Ux", "Uy", "k", "omega"]
res["final_residuals"] = {n: float(rs[-1, i + 1]) for i, n in enumerate(names)}

fig, ax = plt.subplots(figsize=(8, 4.5))
for i, n in enumerate(names):
    ax.semilogy(rs[:, 0], rs[:, i + 1], lw=1, label=n)
ax.set_xlabel("Iteration"); ax.set_ylabel("Initial residual")
ax.set_title("NACA 0012, alpha = 15 deg, Re = 6e6, k-omega SST - residuals")
ax.grid(True, which="both", alpha=0.3); ax.legend()
fig.tight_layout(); fig.savefig(os.path.join(out, "residuals.png"), dpi=150); plt.close(fig)

# ---------------- CL / CD history ----------------
fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
a1.plot(it, Cl, color="C0", lw=1); a1.axhline(1.5129, color="k", ls="--", lw=1, label="Ladson 80 grit, 15.26 deg")
a1.axhline(1.5068, color="C3", ls=":", lw=1, label="CFL3D SST 897x257")
a1.set_ylabel("CL"); a1.legend(loc="lower right"); a1.grid(alpha=0.3)
a1.set_ylim(min(1.2, Cl[len(Cl) // 10:].min() - 0.02), max(1.6, Cl[len(Cl) // 10:].max() + 0.02))
a2.plot(it, Cd, color="C1", lw=1); a2.axhline(0.0190, color="k", ls="--", lw=1, label="Ladson 80 grit, 15.26 deg")
a2.axhline(0.02219, color="C3", ls=":", lw=1, label="CFL3D SST 897x257")
a2.set_ylabel("CD"); a2.set_xlabel("Iteration"); a2.legend(loc="upper right"); a2.grid(alpha=0.3)
a2.set_ylim(0, max(0.04, Cd[len(Cd) // 10:].max() * 1.1))
a1.set_title("NACA 0012, alpha = 15 deg - force coefficient convergence")
fig.tight_layout(); fig.savefig(os.path.join(out, "CL_CD_history.png"), dpi=150); plt.close(fig)


# ---------------- surface Cp ----------------
def read_zone(fn, title):
    rows, on = [], False
    for line in open(fn):
        s = line.strip()
        if s.lower().startswith("zone"):
            on = title in s
            continue
        if on and s and s[0] in "-.0123456789":
            rows.append([float(x) for x in s.split()[:2]])
    return np.array(rows)


ss = sorted(glob.glob(os.path.join(case, "postProcessing", "sampleSurfaces", "*")), key=lambda p: float(os.path.basename(p)))[-1]
w = np.loadtxt(os.path.join(ss, "wall.xy"))
w = w[np.abs(w[:, 2] - w[:, 2].max()) < 1e-9] if np.ptp(w[:, 2]) > 0 else w
xw, yw, Cp = w[:, 0], w[:, 1], 2.0 * w[:, 3]
np.savetxt(os.path.join(out, "wall_Cp.csv"), np.c_[xw, yw, Cp], delimiter=",", header="x,y,Cp", comments="")
res["Cp_min"] = float(Cp.min())
cfl = read_zone(os.path.join(data, "ref_cfd", "n0012cp_cfl3d_sst.dat"), "alpha=15")
gre = read_zone(os.path.join(data, "exp", "CP_Gregory_expdata.dat"), "alpha=15")
lad = read_zone(os.path.join(data, "exp", "CP_Ladson.dat"), "Re=6 million, alpha=15.0299")
fig, ax = plt.subplots(figsize=(8, 5))
o = np.argsort(np.arctan2(yw, xw - 0.5))
ax.plot(xw[o], Cp[o], "C0-", lw=1.5, label="OpenFOAM 14 SST, 449x129")
ax.plot(cfl[:, 0], cfl[:, 1], "C3--", lw=1, label="CFL3D SST, 897x257 (NASA)")
ax.plot(gre[:, 0], gre[:, 1], "ko", ms=4, mfc="none", label="Gregory & O'Reilly exp.")
if len(lad):
    ax.plot(lad[:, 0], lad[:, 1], "ks", ms=3.5, label="Ladson exp. (15.03 deg, free transition)")
ax.invert_yaxis(); ax.set_xlabel("x/c"); ax.set_ylabel("Cp"); ax.grid(alpha=0.3); ax.legend()
ax.set_title("NACA 0012, alpha = 15 deg - surface pressure coefficient")
fig.tight_layout(); fig.savefig(os.path.join(out, "Cp_surface.png"), dpi=150); plt.close(fig)

# ---------------- field contours (mid-plane cut) ----------------
m = np.loadtxt(os.path.join(ss, "midZ.xy"))
box = (m[:, 0] > -0.6) & (m[:, 0] < 2.0) & (np.abs(m[:, 1]) < 1.0)
m = m[box]
x, y, p, ux, uy = m[:, 0], m[:, 1], m[:, 3], m[:, 4], m[:, 5]
tri = mtri.Triangulation(x, y)
up = np.sort(np.c_[xw, yw][yw >= 0], axis=0)
xu = w[yw >= 0]; xu = xu[np.argsort(xu[:, 0])]
xl = w[yw < 0]; xl = xl[np.argsort(-xl[:, 0])]
poly = Path(np.r_[xu[:, :2], xl[:, :2]])
cx, cy = x[tri.triangles].mean(1), y[tri.triangles].mean(1)
tri.set_mask(poly.contains_points(np.c_[cx, cy]))
for name, val, cmap, lab, fn in [
        ("velocity", np.hypot(ux, uy), "jet", "|U| / U_inf", "velocity_contour.png"),
        ("pressure", 2 * p, "RdBu_r", "Cp", "pressure_contour.png")]:
    fig, ax = plt.subplots(figsize=(10, 5))
    lv = np.linspace(np.percentile(val, 0.5), np.percentile(val, 99.5), 60)
    cs = ax.tricontourf(tri, val, levels=lv, cmap=cmap, extend="both")
    ax.fill(np.r_[xu[:, 0], xl[:, 0]], np.r_[xu[:, 1], xl[:, 1]], color="0.3")
    ax.set_xlim(-0.4, 1.8); ax.set_ylim(-0.5, 0.6); ax.set_aspect("equal")
    fig.colorbar(cs, ax=ax, label=lab, shrink=0.85)
    ax.set_title(f"NACA 0012, alpha = 15 deg, Re = 6e6 - {name} field")
    ax.set_xlabel("x/c"); ax.set_ylabel("y/c")
    fig.tight_layout(); fig.savefig(os.path.join(out, fn), dpi=150); plt.close(fig)

json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=2)
print(json.dumps(res, indent=2))
