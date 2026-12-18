"""Figures for Part 2 (run in WSL with python3 after post.py)."""
import os, sys, glob, csv, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.path import Path
sys.path.insert(0, os.path.dirname(__file__))
import foamio as f

RUN = glob.glob('/home/*/OpenFOAM/*-14/run')[0]
OUT = '/mnt/e/Thesis/CFD portfolio/NACA0012/Part2_heated'
PL = OUT + '/plots'; os.makedirs(PL, exist_ok=True)
ANG = [0, 5, 10]
COL = {0: '#257de0', 5: '#f47230', 10: '#00b894'}       # validated categorical slots 1-3
SIDE = {'upper': '#257de0', 'lower': '#f47230', 'total': '#00b894'}
TW, TINF, RE, PR = 333.15, 298.15, 6.0e6, 0.713
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6,
                     'axes.edgecolor': '#666666', 'savefig.dpi': 200, 'savefig.bbox': 'tight'})

M = RUN + '/heated_meshascii'
Cc = f.read_field(M + '/constant/C'); Cw = f.read_field(M + '/constant/C', 'wall')

def latest(case):
    return max([d for d in os.listdir(case) if d.replace('.', '').isdigit() and d != '0'], key=float)

def load_csv(path):
    with open(path) as fh: return list(csv.DictReader(fh))

# ---- triangulation of cell centres near the airfoil, airfoil interior masked ----
win = (-0.1, 1.6, -0.22, 0.3)
sel = np.where((Cc[:, 0] > win[0]-0.3) & (Cc[:, 0] < win[1]+0.3) & (Cc[:, 1] > win[2]-0.3) & (Cc[:, 1] < win[3]+0.3))[0]
tri = mtri.Triangulation(Cc[sel, 0], Cc[sel, 1])
up = Cw[Cw[:, 1] > 0]; lo = Cw[Cw[:, 1] <= 0]
outline = np.vstack([[[0, 0]], up[np.argsort(up[:, 0]), :2], [[1, 0]], lo[np.argsort(-lo[:, 0]), :2]])
cen = np.c_[Cc[sel, 0][tri.triangles].mean(1), Cc[sel, 1][tri.triangles].mean(1)]
edge = np.max(np.hypot(np.diff(Cc[sel, 0][np.c_[tri.triangles, tri.triangles[:, 0]]], axis=1),
                       np.diff(Cc[sel, 1][np.c_[tri.triangles, tri.triangles[:, 0]]], axis=1)), axis=1)
tri.set_mask(Path(outline).contains_points(cen) | (edge > 0.2))

def contour(field, label, cmap, levels, name, title):
    fig, ax = plt.subplots(figsize=(8, 4))
    cs = ax.tricontourf(tri, field[sel], levels=levels, cmap=cmap, extend='both')
    ax.fill(outline[:, 0], outline[:, 1], color='#bdbdbd', zorder=3)
    ax.set_xlim(win[:2]); ax.set_ylim(win[2:]); ax.set_aspect('equal'); ax.grid(False)
    ax.set_xlabel('x/c'); ax.set_ylabel('y/c'); ax.set_title(title, loc='left')
    fig.colorbar(cs, ax=ax, label=label, shrink=0.85)
    fig.savefig(f'{PL}/{name}'); plt.close(fig)

for a in ANG:
    case = f'{RUN}/naca0012_heated_{a}deg'; t = latest(case)
    T = f.read_field(f'{case}/{t}/T') - 273.15
    U = f.read_field(f'{case}/{t}/U'); Um = np.linalg.norm(U, axis=1)
    contour(T, 'Temperature (°C)', 'Oranges', np.linspace(25, 40, 31), f'temperature_{a}deg.png',
            f'Temperature, α = {a}°  (airfoil 60 °C, air 25 °C, Re = 6×10⁶)')
    contour(Um, '|U| / U∞', 'Blues', np.linspace(0, 1.6, 33), f'velocity_{a}deg.png',
            f'Velocity magnitude, α = {a}°')
    # (a leading-edge close-up was tried: the thermal layer there is only ~0.0001 c thick, a hairline, so it is not plotted)
    # trailing edge / near wake close-up (thermal wake leaving the airfoil)
    fig, ax = plt.subplots(figsize=(6, 3.2))
    cs = ax.tricontourf(tri, T[sel], levels=np.linspace(25, 45, 41), cmap='Oranges', extend='both')
    ax.fill(outline[:, 0], outline[:, 1], color='#bdbdbd', zorder=3)
    ax.set_xlim(0.85, 1.25); ax.set_ylim(-0.06, 0.1); ax.set_aspect('equal'); ax.grid(False)
    ax.set_xlabel('x/c'); ax.set_ylabel('y/c'); ax.set_title(f'Trailing edge and thermal wake, α = {a}°', loc='left')
    fig.colorbar(cs, ax=ax, label='Temperature (°C)', shrink=0.85)
    fig.savefig(f'{PL}/temperature_TE_{a}deg.png'); plt.close(fig)

# ---- local Nu vs x/c, all angles ----
fig, ax = plt.subplots(figsize=(7.5, 4.5))
for a in ANG:
    rows = load_csv(f'{OUT}/run_{a}deg/wall_heat_transfer.csv')
    for side, ls in (('upper', '-'), ('lower', '--')):
        r = [x for x in rows if x['side'] == side]
        ax.plot([float(x['x/c']) for x in r], [float(x['Nu_chord']) for x in r], ls, color=COL[a], lw=2,
                label=f'α = {a}°, {side}')
ax.set_yscale('log'); ax.set_xlim(0, 1)
ax.set_xlabel('x/c'); ax.set_ylabel('Local Nusselt number  Nu = h c / k')
ax.set_title('Local heat transfer along the surface (solid upper, dashed lower)', loc='left')
ax.legend(ncol=3, fontsize=8, frameon=False); fig.savefig(f'{PL}/local_Nu_vs_xc.png'); plt.close(fig)

# ---- average Nu vs angle ----
res = load_csv(f'{OUT}/results.csv')
fig, ax = plt.subplots(figsize=(6.5, 4))
w = 0.26; x = np.arange(len(res))
for i, (key, lab) in enumerate((('Nu_upper', 'upper'), ('Nu_lower', 'lower'), ('Nu_avg', 'total'))):
    v = [float(r[key]) for r in res]
    b = ax.bar(x + (i-1)*w, v, w-0.02, color=SIDE[lab], label=lab)
    ax.bar_label(b, fmt='%.0f', fontsize=8, padding=2)
ax.set_xticks(x, [f"{r['alpha']}°" for r in res]); ax.set_xlabel('Angle of attack')
ax.set_ylabel('Average Nu (based on chord)'); ax.grid(axis='x', visible=False)
ax.set_title('Average heat transfer vs angle of attack', loc='left'); ax.set_ylim(0, 11000)
ax.legend(frameon=False, ncol=3, loc='upper left')
fig.savefig(f'{PL}/average_Nu_vs_angle.png'); plt.close(fig)

# ---- 0 deg validation against flat-plate correlations ----
rows = [x for x in load_csv(f'{OUT}/run_0deg/wall_heat_transfer.csv') if x['side'] == 'upper']
Rex = np.array([float(x['Re_x(arc)']) for x in rows]); Nux = np.array([float(x['Nu_x(arc)']) for x in rows])
rr = np.logspace(4, np.log10(6.2e6), 200)
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.loglog(Rex, Nux, color=COL[0], lw=2, label='OpenFOAM SST, α = 0° (upper side)')
ax.loglog(rr, 0.0296*rr**0.8*PR**(1/3), '--', color='#191919', lw=1.5, label='Turbulent flat plate  0.0296 Re$_x^{0.8}$ Pr$^{1/3}$')
ax.loglog(rr, 0.332*rr**0.5*PR**(1/3), ':', color='#666666', lw=1.5, label='Laminar flat plate  0.332 Re$_x^{0.5}$ Pr$^{1/3}$')
ax.set_xlim(1e4, 7e6); ax.set_ylim(10, 1.2e4); ax.set_xlabel('Re$_x$ (x = surface distance from leading edge)'); ax.set_ylabel('Local Nu$_x$')
ax.set_title('Validation at α = 0°: CFD vs flat-plate correlations (Incropera)', loc='left')
ax.legend(frameon=False, fontsize=8); fig.savefig(f'{PL}/validation_0deg_local_Nu.png'); plt.close(fig)

# ---- residuals ----
fig, axs = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True)
for ax, a in zip(axs, ANG):
    p = glob.glob(f'{RUN}/naca0012_heated_{a}deg/postProcessing/residuals*/0/residuals.dat')[0]
    names = [l for l in open(p) if l.startswith('# Time')][0][1:].split()
    D = f.read_dat(p)
    for j, nm in enumerate(names[1:], 1):
        ax.semilogy(D[:, 0], D[:, j], lw=1.2, label=nm)
    ax.set_title(f'α = {a}°', loc='left'); ax.set_xlabel('Iteration')
axs[0].set_ylabel('Initial residual'); axs[-1].legend(frameon=False, fontsize=8)
fig.suptitle('Residual history (T = temperature)', x=0.06, y=1.04, ha='left')
fig.savefig(f'{PL}/residuals.png'); plt.close(fig)
print('plots done')
