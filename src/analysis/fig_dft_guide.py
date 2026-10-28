"""Schematic figures for the beginner's DFT guide (latex/dft_guide.tex). Toy models only, except G7 (our measured-vs-DFT gaps, T6).
Output: latex/figures/guide/G*.pdf
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.path.join(ROOT, 'latex', 'figures', 'guide'); os.makedirs(OUT, exist_ok=True)
BLUE, ORANGE, GREEN, PURPLE, AMBER = '#2a78d6', '#eb6834', '#1baf7a', '#6250d6', '#eda100'
INK, MUTED, GRID = '#222222', '#6b6b6b', '#e4e4e0'
plt.rcParams.update({'font.size': 8.5, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 8.5, 'axes.titlelocation': 'left',
                     'lines.linewidth': 1.6, 'legend.frameon': False, 'legend.fontsize': 7.5})


def save(fig, name):
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f'{name}.pdf')); plt.close(fig)


# G1: why not solve for the wavefunction? storage of Psi(r1..rN) vs n(r) on a 10-point-per-axis grid
fig, ax = plt.subplots(figsize=(4.6, 2.6))
N = np.arange(1, 21)
ax.semilogy(N, 10.0 ** (3 * N), color=ORANGE, label=r'many-electron $\Psi(r_1,\ldots,r_N)$: $10^{3N}$ numbers')
ax.semilogy(N, np.full_like(N, 1e3, dtype=float), color=BLUE, label=r'density $n(r)$: $10^3$ numbers, any $N$')
ax.axhline(1e23, color=MUTED, lw=0.8, ls=':'); ax.text(1, 3e24, 'atoms in a gram of matter', color=MUTED, fontsize=7)
ax.set_xlabel('number of electrons N'); ax.set_ylabel('numbers to store'); ax.set_xticks([1, 5, 10, 15, 20])
ax.set_title('Storing a wavefunction on a coarse 10-point grid per direction'); ax.legend(loc='center right')
save(fig, 'G1_dimension')

# G2: 1D crystal: periodic potential, Bloch wave = e^{ikx} u(x)
x = np.linspace(0, 6, 1200); a = 1.0
V = -1 / np.sqrt((((x % a) - a / 2) ** 2) + 0.02)
u = 1 + 0.6 * np.cos(2 * np.pi * x / a)
k = 2 * np.pi / (4.5 * a)
fig, axs = plt.subplots(3, 1, figsize=(4.6, 3.6), sharex=True)
axs[0].plot(x, V, color=INK, lw=1.2); axs[0].set_title('(a) potential of a row of nuclei: repeats every lattice spacing $a$')
axs[0].plot(np.arange(0.5, 6, a), np.full(6, V.min() * 1.05), 'o', color=AMBER, ms=6, clip_on=False)
axs[1].plot(x, u, color=GREEN); axs[1].set_title(r'(b) periodic part $u_k(x)$: same in every cell')
axs[2].plot(x, np.cos(k * x), color=MUTED, lw=0.9, ls='--', label=r'plane wave $\cos kx$')
axs[2].plot(x, np.cos(k * x) * u, color=BLUE, label=r'Bloch wave $\mathrm{Re}[e^{ikx}u_k(x)]$')
axs[2].set_title(r'(c) Bloch wave = plane wave $\times$ periodic part'); axs[2].set_ylim(-1.7, 2.9); axs[2].legend(loc='upper center', ncol=2)
axs[2].set_xlabel('position (units of $a$)')
for ax in axs:
    ax.set_yticks([])
save(fig, 'G2_bloch')

# G3: band formation from atomic levels (tight binding, 2 levels) + DOS
kk = np.linspace(-np.pi, np.pi, 801)
E1 = -2.0 - 1.0 * np.cos(kk); E2 = 2.0 + 0.8 * np.cos(kk)
fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(6.4, 2.8), gridspec_kw=dict(width_ratios=[0.6, 1.6, 0.9]), sharey=True)
a1.hlines([-2, 2], 0, 1, colors=[BLUE, ORANGE]); a1.set_xticks([]); a1.set_title('(a) one atom:\nsharp levels')
a1.set_ylabel('energy (eV, schematic)')
a2.plot(kk, E1, color=BLUE); a2.plot(kk, E2, color=ORANGE)
a2.axhspan(E1.max(), E2.min(), color=GRID, zorder=0); a2.text(0, 0, 'band gap $E_g$', ha='center', va='center', color=INK)
a2.set_xticks([-np.pi, 0, np.pi]); a2.set_xticklabels([r'$-\pi/a$', r'$\Gamma$ (k=0)', r'$\pi/a$']); a2.set_xlabel('crystal momentum k')
a2.set_title('(b) crystal: levels broaden into\nbands $E_n(k)$ (band structure)')
a2.text(-np.pi * 0.95, E1.max() - 0.25, 'valence band (filled)', color=BLUE, fontsize=7.5); a2.text(-np.pi * 0.95, E2.min() + 0.15, 'conduction band (empty)', color=ORANGE, fontsize=7.5)
Eg = np.linspace(-4, 4, 800); dos = np.zeros_like(Eg)
for E in (E1, E2):
    dos += np.exp(-0.5 * ((Eg[:, None] - E[None, :]) / 0.05) ** 2).sum(1)
a3.fill_betweenx(Eg, 0, dos / dos.max(), color=PURPLE, alpha=0.35, lw=0); a3.plot(dos / dos.max(), Eg, color=PURPLE, lw=1)
a3.set_xticks([]); a3.set_xlabel('states per energy'); a3.set_title('(c) density of\nstates (DOS)')
save(fig, 'G3_bands')

# G4: k-point sampling: grids in a 2D Brillouin zone + convergence of a band-energy sum
fig, axs = plt.subplots(1, 3, figsize=(6.4, 2.4), gridspec_kw=dict(width_ratios=[1, 1, 1.5]))
for ax, n in zip(axs[:2], (4, 8)):
    g = (np.arange(n) + 0.5) / n - 0.5
    X, Y = np.meshgrid(g, g); ax.plot(X, Y, 'o', color=BLUE, ms=3.5 if n == 4 else 2.2)
    ax.add_patch(plt.Rectangle((-0.5, -0.5), 1, 1, fill=False, ec=MUTED)); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(f'{n}$\\times${n} k-point grid'); ax.set_xlim(-0.55, 0.55); ax.set_ylim(-0.55, 0.55)
ns = np.arange(2, 25)
def band_sum(n):                                      # metal-like (half-filled band, sharp Fermi edge) vs insulator (filled band)
    g = (np.arange(n) + 0.5) / n * 2 * np.pi - np.pi
    X, Y = np.meshgrid(g, g); e = -np.cos(X) - np.cos(Y)
    ins = np.log(3.0 + np.cos(X) + np.cos(Y))           # smooth full band: error falls exponentially
    return ins.mean(), np.where(e < 0, e, 0).mean()
ref = band_sum(400)
ins = [abs(band_sum(n)[0] - ref[0]) + 1e-16 for n in ns]; met = [abs(band_sum(n)[1] - ref[1]) for n in ns]
axs[2].semilogy(ns, met, 'o-', color=ORANGE, ms=3, label='metal (Fermi surface)')
axs[2].semilogy(ns, np.maximum(ins, 1e-16), 's-', color=BLUE, ms=3, label='insulator (full bands)')
axs[2].set_xlabel('k points per direction'); axs[2].set_ylabel('energy error (arb.)'); axs[2].legend(loc='lower left')
axs[2].set_title('(c) convergence with the grid')
save(fig, 'G4_kpoints')

# G5: pseudopotential / PAW: wiggly all-electron orbital vs smooth pseudo-orbital, and their plane-wave content
r = np.linspace(0.001, 6, 3000)
rho = 2 * r / 3
R3s = (1 - 2 * rho + 2 * rho ** 2 / 9) * np.exp(-rho / 2)               # hydrogen-like 3s shape (two nodes in the core)
rc = 1.8
ps = np.where(r < rc, R3s[np.searchsorted(r, rc)] * (1.4 - 0.4 * (r / rc) ** 2) / (1.4 - 0.4), R3s)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.4, 2.5))
a1.plot(r, r * R3s, color=ORANGE, label='all-electron orbital: wiggles near the nucleus')
a1.plot(r, r * ps, color=BLUE, label='pseudo (PAW) orbital: smooth inside $r_c$')
a1.axvline(rc, color=MUTED, ls=':', lw=1); a1.text(rc + 0.05, a1.get_ylim()[1] * 0.85 if a1.get_ylim()[1] > 0 else 0.5, '$r_c$', color=MUTED)
a1.set_xlabel('distance from nucleus r'); a1.set_yticks([]); a1.legend(loc='lower right', fontsize=6.5); a1.set_title('(a) same orbital outside $r_c$')
G = np.linspace(0, 15, 300)
def ft(f):
    return np.array([abs(np.trapezoid(f * r * np.sinc(g * r / np.pi), r)) for g in G])
fa, fp = ft(r * R3s), ft(r * ps)
a2.semilogy(G, fa / fa.max() + 1e-6, color=ORANGE, label='all-electron'); a2.semilogy(G, fp / fp.max() + 1e-6, color=BLUE, label='pseudo / PAW')
a2.axvline(6, color=MUTED, ls=':', lw=1); a2.text(6.2, 0.3, 'cutoff $G_{max}$\n($E_{cut}=\\hbar^2G_{max}^2/2m$)', color=MUTED, fontsize=7)
a2.set_xlabel('plane-wave wavevector G'); a2.set_ylabel('weight'); a2.set_ylim(1e-5, 2); a2.legend(loc='lower left')
a2.set_title('(b) smooth needs far fewer plane waves')
save(fig, 'G5_pseudo')

# G6: self-consistency with simple mixing on a toy model: n_out = F(n_in)
def F(n):
    return 1.0 + 0.9 * np.tanh(-3.0 * (n - 1.0))   # response steeper than 1: undamped iteration oscillates
fig, ax = plt.subplots(figsize=(4.6, 2.6))
for beta, col, lab in ((1.0, ORANGE, r'$\beta=1$ (no mixing): oscillates'), (0.4, AMBER, r'$\beta=0.4$'), (0.15, BLUE, r'$\beta=0.15$: converges')):
    n, err = 0.4, []
    for it in range(30):
        n_new = F(n); err.append(abs(n_new - n) + 1e-16); n = (1 - beta) * n + beta * n_new
    ax.semilogy(range(1, 31), err, 'o-', ms=2.5, color=col, label=lab)
ax.set_xlabel('SCF iteration'); ax.set_ylabel(r'$|n_{out}-n_{in}|$'); ax.legend(loc='center right')
ax.set_title(r'Density mixing: $n_{in}^{new}=(1-\beta)\,n_{in}+\beta\, n_{out}$ (toy model)')
save(fig, 'G6_scf')

# G7: band-gap problem, our validation set (T6): measured vs PBE, r2SCAN, TB09 (meV, with SOC)
mats = ['InSb', 'PbTe', 'InAs', 'Ge', 'GaSb', 'Si', 'GaAs']
meas = dict(Si=1170, Ge=744, GaAs=1519, GaSb=812, InAs=417, InSb=235, PbTe=190)
pbe = dict(Si=551, Ge=-61, GaAs=410, GaSb=-102, InAs=-335, InSb=-423, PbTe=-94)
r2 = dict(Si=746, Ge=366, GaAs=929, GaSb=368, InAs=97, InSb=10, PbTe=90)
tb = dict(Si=1236, Ge=731, GaAs=1572, GaSb=787, InAs=588, InSb=292, PbTe=292)
fig, ax = plt.subplots(figsize=(4.8, 3.0))
y = np.arange(len(mats))
for d, col, mk, lab, dy in ((pbe, ORANGE, 'o', 'PBE (GGA)', -0.18), (r2, PURPLE, 's', r'r$^2$SCAN (meta-GGA)', -0.06), (tb, GREEN, 'D', 'TB09 / mBJ', 0.06)):
    ax.plot([d[m] for m in mats], y + dy, mk, color=col, ms=5, mec='white', mew=0.6, label=lab)
ax.plot([meas[m] for m in mats], y + 0.18, '|', color=INK, ms=11, mew=2, label='measured')
ax.axvline(0, color=MUTED, lw=0.8); ax.text(-30, -0.75, 'negative = bands wrongly overlap', color=MUTED, fontsize=6.5, ha='right')
ax.set_ylim(-0.95, len(mats) - 0.5); ax.set_yticks(y); ax.set_yticklabels(mats); ax.set_xlabel('band gap (meV, with SOC)'); ax.grid(axis='x', color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.legend(loc='lower right', fontsize=6.5); ax.set_title('The band-gap problem, our validation set (T6)')
save(fig, 'G7_gaps')

# G8: relaxation: E(a) curves per functional + BFGS path on a 2D landscape
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.4, 2.6))
aa = np.linspace(5.30, 5.65, 300)
for a0, col, lab in ((5.47, ORANGE, 'PBE'), (5.437, GREEN, 'PBEsol'), (5.45, PURPLE, r'r$^2$SCAN')):
    a1.plot(aa, 60 * (aa - a0) ** 2 / a0 ** 2 * 100, color=col, label=lab); a1.plot(a0, 0, 'o', color=col, ms=4)
a1.axvline(5.431, color=INK, lw=1, ls='--'); a1.text(5.425, 2.2, 'measured (Si, 300 K)', fontsize=6.5, color=INK, ha='right')
a1.set_xlabel('lattice constant a (Å)'); a1.set_ylabel('E − E$_{min}$ (schematic)'); a1.set_ylim(0, 2.5); a1.legend(loc='upper right')
a1.set_title('(a) each functional has its own minimum')
X, Y = np.meshgrid(np.linspace(-2, 2, 200), np.linspace(-2, 2, 200))
Z = 0.6 * X ** 2 + 2.5 * Y ** 2 + 0.8 * X * Y
a2.contour(X, Y, Z, levels=12, colors=[GRID], linewidths=0.8)
p = np.array([-1.8, 1.5]); Hinv = np.eye(2) * 0.2; path = [p.copy()]
gradf = lambda q: np.array([1.2 * q[0] + 0.8 * q[1], 5.0 * q[1] + 0.8 * q[0]])
g = gradf(p)
for _ in range(6):                                     # BFGS steps (no line search: illustration)
    s = -Hinv @ g; p2 = p + s; g2 = gradf(p2); yv = g2 - g
    rho_ = 1 / (yv @ s); I = np.eye(2)
    Hinv = (I - rho_ * np.outer(s, yv)) @ Hinv @ (I - rho_ * np.outer(yv, s)) + rho_ * np.outer(s, s)
    p, g = p2, g2; path.append(p.copy())
path = np.array(path); a2.plot(path[:, 0], path[:, 1], 'o-', color=BLUE, ms=3.5, lw=1.2)
a2.plot(0, 0, '*', color=AMBER, ms=10); a2.text(0.1, -0.35, 'minimum:\nforces = 0', fontsize=6.5)
a2.set_xticks([]); a2.set_yticks([]); a2.set_xlabel('atom position / cell shape (2 of many coordinates)')
a2.set_title('(b) BFGS walks downhill using forces')
save(fig, 'G8_relax')

# G9: spin-orbit coupling splits p levels
fig, ax = plt.subplots(figsize=(4.0, 2.4))
ax.hlines(0, 0, 1, color=BLUE, lw=2.5); ax.text(0.5, 0.12, 'p level\n6 states', ha='center', fontsize=7.5)
ax.hlines(0.33, 2, 3, color=ORANGE, lw=2.5); ax.text(2.5, 0.42, '$j=3/2$: 4 states', ha='center', fontsize=7.5)
ax.hlines(-0.67, 2, 3, color=PURPLE, lw=2.5); ax.text(2.5, -0.95, '$j=1/2$: 2 states (split-off)', ha='center', fontsize=7.5)
for yy in (0.33, -0.67):
    ax.plot([1, 2], [0, yy], color=MUTED, lw=0.8, ls=':')
ax.annotate('', xy=(3.25, 0.33), xytext=(3.25, -0.67), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.9))
ax.text(3.32, -0.2, r'$\Delta_{SO}$' + '\n(Sb 5p ≈ 0.6–0.8 eV,\nSi 3p ≈ 0.04 eV)', fontsize=7)
ax.text(0.5, -1.2, 'no SOC', ha='center', color=MUTED); ax.text(2.5, -1.2, 'with SOC', ha='center', color=MUTED)
ax.set_xlim(-0.2, 4.6); ax.set_ylim(-1.3, 0.8); ax.axis('off')
ax.set_title('Spin–orbit coupling: heavy atoms split p levels', loc='left')
save(fig, 'G9_soc')

# G10: dielectric and loss function of a toy insulator (one Lorentz oscillator above a gap)
w = np.linspace(0, 30, 2000); w0, wp, gam = 4.5, 16.0, 1.2
eps = 1 + wp ** 2 / (w0 ** 2 - w ** 2 - 1j * gam * w)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.4, 2.6))
a1.plot(w, eps.imag, color=BLUE, label=r'Im $\varepsilon$: absorption (electrons excited)')
a1.plot(w, eps.real, color=MUTED, lw=1, ls='--', label=r'Re $\varepsilon$: screening')
a1.axhline(0, color=MUTED, lw=0.6); a1.set_xlabel(r'energy transfer $\omega$ (eV)'); a1.legend(loc='upper right', fontsize=6.5)
a1.set_title(r'(a) dielectric function $\varepsilon(q,\omega)$')
a2.plot(w, (-1 / eps).imag, color=ORANGE)
i = np.argmax((-1 / eps).imag); a2.annotate('plasmon: collective\noscillation of all electrons', xy=(w[i], (-1 / eps).imag[i]), xytext=(w[i] + 4, (-1 / eps).imag[i] * 0.7),
                                             fontsize=7, arrowprops=dict(arrowstyle='->', color=MUTED))
a2.set_xlabel(r'energy transfer $\omega$ (eV)'); a2.set_title(r'(b) loss function Im$[-1/\varepsilon]$: what a DM particle sees')
for ax in (a1, a2):
    ax.set_yticks([])
save(fig, 'G10_loss')
print('figures in', OUT)
