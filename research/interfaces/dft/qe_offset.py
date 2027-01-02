"""Valence-band offset of an A|B (001) interface from a periodic superlattice (Quantum ESPRESSO), Van de Walle-Martin lineup.

Why a superlattice: periodic DFT cannot hold a single interface, so we stack nA monolayers of A and nB of B; the cell then has two
A|B interfaces, both of the same kind for a nonpolar pair (Si/Ge), each far enough from the other (8+8 ML) that the middle of
each slab is bulk-like. The physical device has one Si|X interface; the lineup below is the property of that one interface.

    dEv = [Ev - Vbar]_B + Vmacro_B  -  ([Ev - Vbar]_A + Vmacro_A)

  [Ev - Vbar]_X : bulk VBM relative to the cell-averaged electrostatic potential of bulk X (same strain as in the stack),
  Vmacro_X      : macroscopic average of the same potential in the middle of the X slab of the superlattice.
The potential is V_bare(local) + V_Hartree (pp.x plot_num 11), averaged over planes and then over one monolayer twice
(window = ML spacing of A, then of B: Baldereschi et al., PRL 61, 734 (1988)).

Strain: B is grown pseudomorphically on A (in-plane lattice = PBE lattice constant of A); B's out-of-plane spacing is set by an
E(c) scan of strained bulk B. DFT gaps are wrong but the VBO is a ground-state lineup property; dEc = dEv + dEg uses experimental
or GW gaps (done in ifx, not here).

Steps (each checkpointed under --work, so a rerun resumes): a_A scan, c_B scan, bulk references, superlattice relax + SCF,
pp.x, lineup. Result: <work>/offset.json, appended to research/interfaces/results/dft_offsets.json.

Supported: diamond / zincblende A and B with the same (001) stacking (nonpolar pairs, or polar ones with the caveat that a ZB|diamond
(001) interface carries a net bond charge), and --orientation 110 for the heterovalent pairs (Si|InAs): every (110) layer holds
one cation and one anion, so the interface has equal numbers of Si-In and Si-As bonds and no net bond charge (Van de Walle & Martin,
PRB 35, 8154 (1987) used (110) for Ge|GaAs). Usage:
    python qe_offset.py --A Si --B Ge --nA 8 --nB 8 --work ~/work/interfaces/SiGe001 --np 2
    python qe_offset.py --A Si --B InAs --orientation 110 --apar mean --nA 4 --nB 4 --np 4   (nA, nB in 2-layer (110) cells)

Natural offset for a mismatched pair (--apar mean; Si|InAs is 11.6 %): both materials are strained to the mean in-plane
lattice, the lineup above gives the offset between the STRAINED materials, and each is brought back to its own equilibrium
lattice with an atomic-site reference (the electrostatic potential averaged in a 0.5 A sphere at each nucleus, a stand-in for a
core level, whose absolute deformation potential is small; Wei & Zunger, APL 72, 2011 (1998) use core levels the same way):
    Delta_X = [Ev - Vsite]_X,equilibrium - [Ev - Vsite]_X,strained,   natural dEv = strained dEv + Delta_B - Delta_A.
A second estimate takes the site potentials straight from the central layers of the superlattice ("core route"); the two agree
when the slab middles are bulk-like. The (110) strained bulk cells relax their internal coordinates (biaxial (110) strain allows
internal displacements).

Limit: the lineup needs an insulating stack. Strained to the mean lattice, Si (+6.6 %) and InAs (-5.8 %) keep PBE gaps of only
0.19 and 0.04 eV, and with PBE's natural offset (~ -0.3 eV) the InAs conduction band falls 0.45 eV below the Si valence band
(type III): the stack is a metal and a fixed-occupation lineup is not meaningful (the overlap holds for any natural offset
below ~ +0.16 eV, so for both the IP-route and the experimental values).
Every run now reports the strained band edges in the superlattice frame and flags an overlap (broken_gap). For Si|InAs use a
wide-gap bridge with smaller mismatches, dEv(InAs - Si) = dEv(AlAs - Si) + dEv(InAs - AlAs) (natural offsets are transitive to
~0.05-0.1 eV for nonpolar interfaces); research/interfaces/scripts/si_inas_offset.py combines the two.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np

RY = 13.605693122994
BOHR = 0.529177210903
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(os.path.dirname(HERE), 'results', 'dft_offsets.json')

# species of each material on the (cation, anion) sites; masses only label the species for pw.x
SPECIES = {'Si': ('Si', 'Si'), 'Ge': ('Ge', 'Ge'), 'GaP': ('Ga', 'P'), 'GaAs': ('Ga', 'As'), 'AlP': ('Al', 'P'),
           'AlAs': ('Al', 'As'), 'InAs': ('In', 'As'), 'GaSb': ('Ga', 'Sb'), 'InP': ('In', 'P'),
           'ZnTe': ('Zn', 'Te'), 'CdTe': ('Cd', 'Te'), 'HgTe': ('Hg', 'Te')}   # II-VI: wide-screen bridges (2026-12-14)
MASS = {'B': 10.811, 'Si': 28.086, 'Ge': 72.63, 'Ga': 69.723, 'P': 30.974, 'As': 74.922, 'Al': 26.982, 'In': 114.82, 'Sb': 121.76,
        'Zn': 65.38, 'Cd': 112.41, 'Hg': 200.59, 'Te': 127.60}
A_EXP = {'Si': 5.431, 'Ge': 5.658, 'GaP': 5.451, 'GaAs': 5.653, 'AlP': 5.464, 'AlAs': 5.661, 'InAs': 6.058, 'GaSb': 6.096,
         'InP': 5.869, 'ZnTe': 6.104, 'CdTe': 6.481, 'HgTe': 6.461}
# (110) biaxial strain: eps_perp = -R110 * eps_par, R110 = (C11 + 3 C12 - 2 C44) / (C11 + C12 + 2 C44) (only the E(c) scan guess)
R110 = {'Si': 0.51, 'Ge': 0.45, 'GaAs': 0.55, 'InAs': 0.67, 'GaP': 0.53, 'AlAs': 0.55, 'GaSb': 0.55, 'InP': 0.68, 'AlP': 0.55,
        'ZnTe': 0.76, 'CdTe': 0.95, 'HgTe': 0.91}   # II-VI from C11/C12/C44 (Landolt-Bornstein)
C12_C11 = {'Si': 0.385, 'Ge': 0.375, 'GaP': 0.443, 'GaAs': 0.453, 'AlP': 0.45, 'AlAs': 0.47, 'InAs': 0.543, 'GaSb': 0.455,
           'InP': 0.557, 'ZnTe': 0.571, 'CdTe': 0.686, 'HgTe': 0.683}


def env():
    qe = os.environ.get('QE_BIN', os.path.expanduser('~/opt/qe/bin'))
    mpi = os.environ.get('DMT_MPIRUN', 'mpirun --allow-run-as-root')
    pseudo = os.environ.get('IFX_PSEUDO', os.path.expanduser('~/work/interfaces/pseudo'))
    return qe, mpi, pseudo


def no_wavefunctions(text):
    """Keep pw.x from writing wavefunctions (run_pw deletes them anyway): the 16-plane films need 2 GB for a moment, which filled the disk on 2026-12-24 and took 13 later steps with it."""
    return text if 'disk_io' in text else text.replace('&control\n', "&control\n  disk_io='nowf',\n", 1)


def run_pw(tag, text, np_, wd, prog='pw.x', nk=True):
    """Run a QE program in wd unless <tag>.done exists. Returns the output text."""
    qe, mpi, _ = env()
    inp, out, done = (os.path.join(wd, f'{tag}.{s}') for s in ('in', 'out', 'done'))
    if not os.path.exists(done):
        text = no_wavefunctions(text) if prog == 'pw.x' else text
        with open(inp, 'w') as f:
            f.write(text)
        par = f'-nk {min(NK, np_) if NK else np_}' if (nk and np_ > 1) else ''
        cmd = f'cd {wd} && {mpi} -np {np_} {qe}/{prog} {par} -in {tag}.in > {tag}.out 2>&1'
        if np_ == 1 or prog != 'pw.x':
            cmd = f'cd {wd} && {qe}/{prog} -in {tag}.in > {tag}.out 2>&1'
        rc = subprocess.run(cmd, shell=True).returncode
        txt = open(out).read() if os.path.exists(out) else ''
        if rc and not (prog == 'pw.x' and 'maximum number of steps has been reached' in txt):   # nstep cap: exit 3, expected
            raise subprocess.CalledProcessError(rc, cmd)
        if prog == 'pw.x' and 'convergence NOT achieved' in txt:   # pw.x exits 0 even then
            raise RuntimeError(f'{wd}/{tag}: SCF not converged')
        open(done, 'w').close()
        # wavefunctions are never reused (VBM from the xml eigenvalues, potentials from the charge density): a 32-atom stack
        # and its ~25 scan runs would otherwise keep several GB
        import glob
        for f in glob.glob(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'wfc*.dat')) + glob.glob(os.path.join(wd, f'tmp_{tag}', f'{tag}.wfc*')):
            os.remove(f)
    return open(out).read()


def species_block(els):
    _, _, pseudo = env()
    return 'ATOMIC_SPECIES\n' + ''.join(f'  {e} {MASS[e]} {e}.upf\n' for e in els) + '\n'


def pw_input(tag, cell, symbols, frac, kpts, ecut, calc='scf', extra_ctrl='', extra_sys='', ions=False):
    _, _, pseudo = env()
    els = sorted(set(symbols), key=symbols.index)
    lines = [f"&control\n  calculation='{calc}', prefix='{tag}', outdir='./tmp_{tag}', pseudo_dir='{pseudo}',\n"
             f"  tprnfor=.true., forc_conv_thr={FTHR} {extra_ctrl}\n/\n",
             f"&system\n  ibrav=0, nat={len(symbols)}, ntyp={len(els)}, ecutwfc={ecut} {extra_sys}\n/\n",
             # local-TF mixing: plain mixing (beta 0.4) left PBE InAs (gap 0.0) at 100 iterations in the (110) cell
             "&electrons\n  conv_thr=1d-9, mixing_beta=0.3, mixing_mode='local-TF', mixing_ndim=12\n/\n"]
    if ions:
        lines.append("&ions\n/\n")
    lines.append(species_block(els))
    lines.append('CELL_PARAMETERS angstrom\n' + ''.join(f'  {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}\n' for v in cell))
    lines.append('ATOMIC_POSITIONS crystal\n' + ''.join(f'  {s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n'
                                                          for s, p in zip(symbols, frac)))
    lines.append('K_POINTS automatic\n  ' + ' '.join(str(k) for k in (*kpts, 0, 0, 0)[:6]) + '\n')
    return ''.join(lines)


def energy(out):
    e = [float(l.split('=')[1].split()[0]) for l in out.splitlines() if l.startswith('!')]
    return e[-1] * RY


TET = [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)]   # in-plane positions of the 4 (001) monolayers per cubic cell


def tet_cell(mat, a_par, c):
    """4-atom tetragonal (001) cell of a diamond/zincblende material: in-plane a_par (cubic constant), height c."""
    cat, an = SPECIES[mat]
    ap = a_par / math.sqrt(2)
    cell = [[ap, 0, 0], [0, ap, 0], [0, 0, c]]
    sym = [cat, an, cat, an]
    frac = [(x, y, k / 4) for k, (x, y) in enumerate(TET)]
    return cell, sym, frac


# (110) cell of diamond/zincblende: x = [1-10] (a/sqrt2), y = [001] (a), z = [110] (a/sqrt2, two (110) layers)
L110 = [((0.0, 0.0), (0.5, 0.75)), ((0.5, 0.5), (0.0, 0.25))]    # (cation xy, anion xy) of layer 0 at z=0 and layer 1 at z=1/2


def cell110(mat, a_par, c):
    """4-atom orthorhombic (110) cell: in-plane cubic constant a_par, out-of-plane cubic-equivalent constant c."""
    cat, an = SPECIES[mat]
    cell = [[a_par / math.sqrt(2), 0, 0], [0, a_par, 0], [0, 0, c / math.sqrt(2)]]
    sym, frac = [], []
    for k, (cxy, axy) in enumerate(L110):
        sym += [cat, an]
        frac += [(cxy[0], cxy[1], k / 2), (axy[0], axy[1], k / 2)]
    return cell, sym, frac


ORIENT = '001'
NK = None          # pw.x -nk (default: one pool per process); fewer pools = less memory
FTHR = '5d-4'      # forc_conv_thr (Ry/bohr) of every relax


def bulk_cell(mat, a_par, c):
    return cell110(mat, a_par, c) if ORIENT == '110' else tet_cell(mat, a_par, c)


def fit_min(xs, es):
    p = np.polyfit(xs, es, 3)
    r = [x.real for x in np.roots(np.polyder(p)) if abs(x.imag) < 1e-9 and min(xs) <= x.real <= max(xs)]
    xm = min(r, key=lambda x: np.polyval(p, x))
    return float(xm)


def scan_a(mat, wd, ecut, np_):
    """PBE cubic lattice constant of mat from an E(a) scan of the 4-atom tetragonal cell with c = a."""
    a0 = A_EXP[mat] * 1.01            # PBE overestimates by ~1%
    xs = [a0 * (1 + d) for d in (-0.02, -0.01, 0.0, 0.01, 0.02)]
    es = []
    for i, a in enumerate(xs):
        cell, sym, frac = tet_cell(mat, a, a)
        es.append(energy(run_pw(f'a_{mat}_{i}', pw_input(f'a_{mat}_{i}', cell, sym, frac, (8, 8, 6), ecut), np_, wd)))
    return fit_min(xs, es)


def scan_c(mat, a_par, wd, ecut, np_, a_own):
    """Out-of-plane cubic-equivalent height c of mat strained in-plane to a_par (E(c) scan)."""
    eps = a_par / a_own - 1
    if ORIENT == '110':
        c0 = a_own * (1 - R110[mat] * eps)
        rel = dict(calc='relax', ions=True)
        kp = (8, 6, 8)
    else:
        c0 = a_own * (1 - 2 * C12_C11[mat] * eps)
        rel, kp = {}, (8, 8, 6)
    xs = [c0 * (1 + d) for d in (-0.02, -0.01, 0.0, 0.01, 0.02)]
    es = []
    for i, c in enumerate(xs):
        cell, sym, frac = bulk_cell(mat, a_par, c)
        es.append(energy(run_pw(f'c_{mat}_{i}', pw_input(f'c_{mat}_{i}', cell, sym, frac, kp, ecut, **rel), np_, wd)))
    return fit_min(xs, es)


def vbm(wd, tag, nelec_occ_bands):
    """Max over k of the highest occupied band (eV), from the QE xml."""
    x = ET.parse(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'data-file-schema.xml')).getroot()
    nb = nelec_occ_bands
    best = -1e9
    for ks in x.iter('ks_energies'):
        ev = np.array(ks.find('eigenvalues').text.split(), float) * 2 * RY
        best = max(best, ev[nb - 1])
    return best


def edges(wd, tag, nocc):
    """(VBM, CBM) in eV: max over k of band nocc, min over k of band nocc + 1 (None without empty bands)."""
    x = ET.parse(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'data-file-schema.xml')).getroot()
    vb, cb = -1e9, 1e9
    for ks in x.iter('ks_energies'):
        ev = np.array(ks.find('eigenvalues').text.split(), float) * 2 * RY
        vb = max(vb, ev[nocc - 1])
        if len(ev) > nocc:
            cb = min(cb, ev[nocc])
    return vb, (cb if cb < 1e9 else None)


def nelec(wd, tag):
    x = ET.parse(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'data-file-schema.xml')).getroot()
    return int(round(float(x.find('.//nelec').text)))


def potential_cube(tag, wd):
    """pp.x plot_num=11 (V_bare + V_H) on the FFT grid as a cube; returns (data in eV, cell lengths in A)."""
    txt = (f"&inputpp\n  prefix='{tag}', outdir='./tmp_{tag}', filplot='{tag}.pot', plot_num=11\n/\n"
           f"&plot\n  iflag=3, output_format=6, fileout='{tag}.cube', nfile=1, filepp(1)='{tag}.pot', weight(1)=1.0\n/\n")
    run_pw(f'pp_{tag}', txt, 1, wd, prog='pp.x')
    from ase.io.cube import read_cube_data
    data, atoms = read_cube_data(os.path.join(wd, f'{tag}.cube'))
    return data * RY, atoms.cell.lengths()


def site_potentials(pot, atoms, r=0.5):
    """Electrostatic potential (eV) averaged over a sphere of radius r (A) around each atom, evaluated exactly in Fourier space
    (sphere form factor 3 j1(Gr)/(Gr)); orthorhombic cell, grid from 0. A real-space average over grid points inside the sphere
    depends on where each atom sits relative to the grid (+-0.3 eV between equivalent atoms at 25 Ry); this does not."""
    n = np.array(pot.shape)
    L = atoms.cell.lengths()
    F = np.fft.fftn(pot) / pot.size
    g = [2 * np.pi * np.fft.fftfreq(n[i], d=L[i] / n[i]) for i in range(3)]
    x = r * np.sqrt(g[0][:, None, None] ** 2 + g[1][None, :, None] ** 2 + g[2][None, None, :] ** 2)
    xs = np.maximum(x, 1e-8)
    FK = F * np.where(x > 1e-8, 3 * (np.sin(xs) - xs * np.cos(xs)) / xs ** 3, 1.0)
    out = []
    for p in atoms.positions:
        ph = (np.exp(1j * g[0] * p[0])[:, None, None] * np.exp(1j * g[1] * p[1])[None, :, None]
              * np.exp(1j * g[2] * p[2])[None, None, :])
        out.append(float(np.real((FK * ph).sum())))
    return np.array(out)


def potential_and_atoms(tag, wd):
    potential_cube(tag, wd)
    from ase.io.cube import read_cube_data
    data, atoms = read_cube_data(os.path.join(wd, f'{tag}.cube'))
    return data * RY, atoms


def macro_average(planar, L, windows):
    """Planar average along z (periodic) convolved with box windows (A) one after the other."""
    n = len(planar)
    dz = L / n
    v = planar.copy()
    for w in windows:
        m = max(1, int(round(w / dz)))
        k = np.ones(m) / m
        v = np.real(np.fft.ifft(np.fft.fft(v) * np.fft.fft(np.concatenate([k, np.zeros(n - m)]))))
        v = np.roll(v, -(m // 2))
    return v


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--A', default='Si')
    ap.add_argument('--B', default='Ge')
    ap.add_argument('--nA', type=int, default=8)
    ap.add_argument('--nB', type=int, default=8)
    ap.add_argument('--ecut', type=float, default=80.0)
    ap.add_argument('--np', type=int, default=2)
    ap.add_argument('--work', default=None)
    ap.add_argument('--no-relax', action='store_true')
    ap.add_argument('--results', default=RESULTS, help='JSON list the result is merged into')
    ap.add_argument('--orientation', choices=['001', '110'], default='001')
    ap.add_argument('--cB-scale', type=float, help='(110) only: c_B = a_B * this, no E(c) scan (with --B = --A: strain-correction test)')
    ap.add_argument('--apar', choices=['A', 'mean'], default='A',
                    help="in-plane lattice: A's (B pseudomorphic on A) or the mean of both, with a strain-corrected natural offset")
    ap.add_argument('--nk', type=int, help='pw.x pools (default = --np); fewer pools use less memory')
    ap.add_argument('--fthr', default='5d-4', help='forc_conv_thr of the relaxations (Ry/bohr)')
    ap.add_argument('--max-steps', type=int, default=20,
                    help='(110) superlattice: cap on ionic steps (counted across restarts), then a final SCF at the last positions')
    a = ap.parse_args()
    A, B = a.A, a.B
    global ORIENT, NK, FTHR
    ORIENT, NK, FTHR = a.orientation, a.nk, a.fthr
    wd = os.path.expanduser(a.work or os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces',
                                                   f'{A}{B}{ORIENT}' + ('_mean' if a.apar == 'mean' else '')
                                                   + (f'_c{a.cB_scale:g}' if a.cB_scale else '')))
    os.makedirs(wd, exist_ok=True)
    log = lambda *s: print(*s, flush=True)
    if ORIENT == '110':
        return main110(a, A, B, wd, log)
    if a.apar != 'A':
        sys.exit('--apar mean is implemented for --orientation 110 only')
    if (a.nA + a.nB) % 4:
        sys.exit('nA + nB must be a multiple of 4 (in-plane stacking period of the (001) monolayers)')

    aA = scan_a(A, wd, a.ecut, a.np)
    aB = scan_a(B, wd, a.ecut, a.np) if B != A else aA
    cB = scan_c(B, aA, wd, a.ecut, a.np, aB)
    log(f'PBE a_{A} = {aA:.4f} A, a_{B} = {aB:.4f} A, c_{B} on {A} = {cB:.4f} A')

    # bulk references (same 4-atom tetragonal cells as in the stack)
    ref = {}
    for mat, apar, c in ((A, aA, aA), (B, aA, cB)):
        tag = f'bulk_{mat}'
        cell, sym, frac = tet_cell(mat, apar, c)
        run_pw(tag, pw_input(tag, cell, sym, frac, (10, 10, 8), a.ecut, extra_sys=', nbnd=' + str(nbnd_for(mat, 1) + 4)),
               a.np, wd)
        ne = nelec(wd, tag)
        ev = vbm(wd, tag, ne // 2)
        pot, L = potential_cube(tag, wd)
        ref[mat] = dict(Ev=ev, Vbar=float(pot.mean()), Ev_minus_Vbar=ev - float(pot.mean()))
        log(f'{mat}: Ev - Vbar = {ref[mat]["Ev_minus_Vbar"]:.4f} eV')

    # superlattice: nA MLs of A (spacing aA/4) then nB MLs of B (spacing cB/4); interface spacing = mean
    dA, dB = aA / 4, cB / 4
    z, sym, xy = [], [], []
    zc = 0.0
    k = 0
    for i in range(a.nA):
        z.append(zc); sym.append(SPECIES[A][k % 2]); xy.append(TET[k % 4]); k += 1
        zc += dA if i < a.nA - 1 else 0.5 * (dA + dB)
    for i in range(a.nB):
        z.append(zc); sym.append(SPECIES[B][k % 2]); xy.append(TET[k % 4]); k += 1
        zc += dB if i < a.nB - 1 else 0.5 * (dA + dB)
    Lz = zc
    ap_ = aA / math.sqrt(2)
    cell = [[ap_, 0, 0], [0, ap_, 0], [0, 0, Lz]]
    frac = [(x, y, zz / Lz) for (x, y), zz in zip(xy, z)]
    tag = 'sl'
    kz = max(1, int(round(8 * aA / Lz)))
    calc = 'scf' if a.no_relax else 'relax'
    run_pw(tag, pw_input(tag, cell, sym, frac, (8, 8, kz), a.ecut, calc=calc, ions=not a.no_relax), a.np, wd)
    pot, L = potential_cube(tag, wd)
    planar = pot.mean(axis=(0, 1))
    Lz_cube = L[2]
    mac = macro_average(planar, Lz_cube, [dA, dB])
    zs = np.arange(len(planar)) * Lz_cube / len(planar)
    zA = 0.5 * (a.nA - 1) * dA                                   # middle of the A slab
    zB = z[a.nA] + 0.5 * (a.nB - 1) * dB                         # middle of the B slab
    pick = lambda z0: float(mac[np.argmin(np.abs(zs - z0))])
    VA, VB = pick(zA), pick(zB)
    # flatness check: spread of the macroscopic average over the central ML of each slab
    flat = lambda z0, d: float(np.ptp(mac[np.abs(zs - z0) < d]))
    dEv = (ref[B]['Ev_minus_Vbar'] + VB) - (ref[A]['Ev_minus_Vbar'] + VA)
    res = dict(A=A, B=B, orientation='001', nA=a.nA, nB=a.nB, ecut_Ry=a.ecut, xc='PBE', soc=False,
               a_A=aA, a_B=aB, c_B_strained=cB, strain_B=aA / aB - 1, VA=VA, VB=VB, dV=VB - VA,
               flat_A=flat(zA, dA), flat_B=flat(zB, dB), ref=ref, dEv=dEv,
               note='dEv = Ev(B) - Ev(A), B pseudomorphic on A, no SOC (VBM, not the spin-orbit-split average)')
    with open(os.path.join(wd, 'offset.json'), 'w') as f:
        json.dump(res, f, indent=1)
    np.savetxt(os.path.join(wd, 'potential_profile.dat'), np.c_[zs, planar, mac], header='z(A) planar(eV) macro(eV)')
    rows = json.load(open(a.results)) if os.path.exists(a.results) else []
    rows = [r for r in rows if not (r['A'] == A and r['B'] == B and r.get('orientation') == '001')] + [res]
    os.makedirs(os.path.dirname(os.path.abspath(a.results)), exist_ok=True)
    json.dump(rows, open(a.results, 'w'), indent=1)
    log(f'dV = {VB - VA:.4f} eV, dEv({B} - {A}) = {dEv:.4f} eV  (flatness A {res["flat_A"]:.3f}, B {res["flat_B"]:.3f} eV)')


def bulk_ref(mat, apar, c, tag, ecut, np_, wd, relax):
    """Ev, Vbar and mean site potential of bulk mat in the (110) cell (relaxed internally when strained)."""
    cell, sym, frac = bulk_cell(mat, apar, c)
    rel = dict(calc='relax', ions=True) if relax else {}
    nb = ', nbnd=' + str(nbnd_for(mat, 1) + 4)
    occ = 'fixed'
    if os.path.exists(os.path.join(wd, f'{tag}.smeared')):
        occ = 'smearing'
    try:
        if occ == 'fixed':
            run_pw(tag, pw_input(tag, cell, sym, frac, (10, 7, 10), ecut, extra_sys=nb, **rel), np_, wd)
    except RuntimeError:
        occ = 'smearing'
    if occ == 'smearing':
        # gapless in PBE (InAs: 0.0 eV without SOC): cold smearing; the VBM is still band nocc, which is the p-like Gamma15 level
        # whether or not the s level has dropped below it
        open(os.path.join(wd, f'{tag}.smeared'), 'w').close()
        run_pw(tag, pw_input(tag, cell, sym, frac, (10, 7, 10), ecut,
                             extra_sys=nb + ", occupations='smearing', smearing='mv', degauss=0.005", **rel), np_, wd)
    ev, ec = edges(wd, tag, nelec(wd, tag) // 2)
    pot, atoms = potential_and_atoms(tag, wd)
    vs = site_potentials(pot, atoms)
    return dict(Ev=ev, Ec=ec, gap=(ec - ev if ec is not None else None), occupations=occ, Vbar=float(pot.mean()),
                Vsite=float(vs.mean()), Ev_minus_Vbar=ev - float(pot.mean()), Ev_minus_Vsite=ev - float(vs.mean()))


def band_overlap(ref, VA, VB):
    """Band edges of the two strained materials in the superlattice frame (from the bulk references and the macroscopic
    potentials) and their overlap max(Ev) - min(Ec). Positive = broken gap (type III): the stack is a metal in this functional,
    charge crosses the interface and a fixed-occupation lineup is meaningless. Mean-lattice Si|InAs(110) in PBE is such a case
    (strained gaps 0.19 / 0.04 eV, natural offset ~ -0.3 eV)."""
    e = {}
    for role, V in (('A', VA), ('B', VB)):
        s = ref[role]['strained']
        ev = V + s['Ev_minus_Vbar']
        e[role] = (ev, ev + (s['gap'] if s.get('gap') is not None else 0.0))
    return e, max(e['A'][0], e['B'][0]) - min(e['A'][1], e['B'][1])


def sl110(A, B, nA, nB, apar, cA, cB):
    """(110) superlattice: 2 nA layers of A (spacing cA/sqrt8), then 2 nB layers of B; interface spacing = mean of the two.
    Returns cell, symbols, fractional positions, z (A) and the side ('A' or 'B') of each atom."""
    sA, sB = cA / math.sqrt(8), cB / math.sqrt(8)
    z, sym, xy, mat_of = [], [], [], []
    zc, k = 0.0, 0
    for role, mat, n, sp, nxt in (('A', A, 2 * nA, sA, sB), ('B', B, 2 * nB, sB, sA)):
        for i in range(n):
            cxy, axy = L110[k % 2]
            for el, q in zip(SPECIES[mat], (cxy, axy)):
                z.append(zc); sym.append(el); xy.append(q); mat_of.append(role)
            k += 1
            zc += sp if i < n - 1 else 0.5 * (sp + nxt)
    cell = [[apar / math.sqrt(2), 0, 0], [0, apar, 0], [0, 0, zc]]
    frac = [(x, y, zz / zc) for (x, y), zz in zip(xy, z)]
    return cell, sym, frac, z, mat_of


def main110(a, A, B, wd, log):
    """(110) superlattice of nA + nB two-layer cells; see the module docstring for the strain correction."""
    aA = scan_a(A, wd, a.ecut, a.np)
    aB = scan_a(B, wd, a.ecut, a.np) if B != A else aA
    apar = aA if a.apar == 'A' else 0.5 * (aA + aB)
    cA = aA if a.apar == 'A' else scan_c(A, apar, wd, a.ecut, a.np, aA)
    # --cB-scale: B's height set by hand (no E(c) scan). With B == A this is the validation of the strain correction: an
    # A | uniaxially strained A superlattice whose natural offset must be zero (Resta, Colombo & Baroni, PRB 41, 12358 (1990)).
    cB = aB * a.cB_scale if a.cB_scale else scan_c(B, apar, wd, a.ecut, a.np, aB)
    log(f'PBE a_{A} = {aA:.4f}, a_{B} = {aB:.4f}, a_par = {apar:.4f}, c_{A} = {cA:.4f}, c_{B} = {cB:.4f} A')
    ref = {}
    for role, mat, aeq, c in (('A', A, aA, cA), ('B', B, aB, cB)):
        r = dict(mat=mat, eq=bulk_ref(mat, aeq, aeq, f'bulk_{mat}_eq', a.ecut, a.np, wd, relax=False))
        strained = abs(apar / aeq - 1) > 1e-6 or abs(c / aeq - 1) > 1e-6
        # strained references relax their internal coordinates like the superlattice does; with --no-relax neither does (with
        # --cB-scale the superlattice must not relax: B is not stress-free along z, so relaxing would even out the two strains)
        r['strained'] = (bulk_ref(mat, apar, c, f'bulk_{role}_s', a.ecut, a.np, wd, relax=not a.no_relax) if strained
                         else r['eq'])
        r['Delta'] = r['eq']['Ev_minus_Vsite'] - r['strained']['Ev_minus_Vsite']
        ref[role] = r
        log(f"{role} ({mat}): Ev - Vbar (strained) = {r['strained']['Ev_minus_Vbar']:.4f}, strain correction Delta = "
            f"{r['Delta']:+.4f} eV")
    sA, sB = cA / math.sqrt(8), cB / math.sqrt(8)
    cell, sym, frac, z, mat_of = sl110(A, B, a.nA, a.nB, apar, cA, cB)
    if a.no_relax:
        tag, relax_info = 'sl', dict(converged=None, steps=0)
        run_pw(tag, pw_input(tag, cell, sym, frac, (8, 6, 1), a.ecut), a.np, wd)
    else:
        tag, relax_info = relax_capped(cell, sym, frac, a.ecut, a.np, wd, a.max_steps, log)
    pot, atoms = potential_and_atoms(tag, wd)
    planar = pot.mean(axis=(0, 1))
    Lz_cube = atoms.cell.lengths()[2]
    mac = macro_average(planar, Lz_cube, [sA, sB])
    zs = np.arange(len(planar)) * Lz_cube / len(planar)
    zlayA = sorted(set(round(zz, 6) for zz, m in zip(z, mat_of) if m == 'A'))
    zlayB = sorted(set(round(zz, 6) for zz, m in zip(z, mat_of) if m == 'B'))
    zA, zB = 0.5 * (zlayA[0] + zlayA[-1]), 0.5 * (zlayB[0] + zlayB[-1])
    pick = lambda z0: float(mac[np.argmin(np.abs(zs - z0))])
    VA, VB = pick(zA), pick(zB)
    flat = lambda z0, d: float(np.ptp(mac[np.abs(zs - z0) < d]))
    dEv_strained = (ref['B']['strained']['Ev_minus_Vbar'] + VB) - (ref['A']['strained']['Ev_minus_Vbar'] + VA)
    dEv_nat = dEv_strained + ref['B']['Delta'] - ref['A']['Delta']
    # core route: site potentials of the atoms in the two central layers of each slab (relaxed positions)
    vs = site_potentials(pot, atoms)
    zr = atoms.positions[:, 2]
    central = lambda zmid, s: np.abs(zr - zmid) < 1.01 * s
    vA = float(vs[central(zA, sA)].mean()); vB = float(vs[central(zB, sB)].mean())
    dEv_core = (ref['B']['eq']['Ev_minus_Vsite'] + vB) - (ref['A']['eq']['Ev_minus_Vsite'] + vA)
    sl_edges, overlap = band_overlap(ref, VA, VB)
    res = dict(A=A, B=B, orientation='110', apar_mode=a.apar, cB_scale=a.cB_scale, nA=a.nA, nB=a.nB, ecut_Ry=a.ecut, xc='PBE', soc=False,
               a_A=aA, a_B=aB, a_par=apar, c_A=cA, c_B=cB, VA=VA, VB=VB, dV=VB - VA, flat_A=flat(zA, sA), flat_B=flat(zB, sB),
               ref=ref, dEv_strained=dEv_strained, dEv=dEv_nat, dEv_core_route=dEv_core, Vsite_A_sl=vA, Vsite_B_sl=vB,
               sl_edges=sl_edges, band_overlap=overlap, broken_gap=bool(overlap > 0), fthr=FTHR, relax=relax_info,
               note='dEv = Ev(B) - Ev(A) natural (both at equilibrium) via the site-potential strain correction; '
                    'dEv_strained: both at a_par; no SOC (VBM, not the spin-orbit average)')
    with open(os.path.join(wd, 'offset.json'), 'w') as f:
        json.dump(res, f, indent=1)
    np.savetxt(os.path.join(wd, 'potential_profile.dat'), np.c_[zs, planar, mac], header='z(A) planar(eV) macro(eV)')
    rows = json.load(open(a.results)) if os.path.exists(a.results) else []
    rows = [r for r in rows if not (r['A'] == A and r['B'] == B and r.get('orientation') == '110'
                                    and r.get('apar_mode') == a.apar and r.get('cB_scale') == a.cB_scale)] + [res]
    json.dump(rows, open(a.results, 'w'), indent=1)
    log(f'dV = {VB - VA:.4f} eV; dEv({B} - {A}): strained {dEv_strained:.4f}, natural {dEv_nat:.4f}, core route {dEv_core:.4f} eV '
        f'(flatness A {res["flat_A"]:.3f}, B {res["flat_B"]:.3f})')
    if overlap > 0:
        log(f'WARNING: strained band edges overlap by {overlap:.3f} eV (broken gap): the stack is metallic in PBE and the lineup '
            'above is not meaningful')


def last_positions(out_txt, nat):
    """Fractional positions of the last ATOMIC_POSITIONS block printed in a pw.x relax output (None if there is none)."""
    i = out_txt.rfind('ATOMIC_POSITIONS')
    if i < 0:
        return None
    lines = out_txt[i:].splitlines()[1:nat + 1]
    return [tuple(float(v) for v in l.split()[1:4]) for l in lines]


def relax_capped(cell, sym, frac, ecut, np_, wd, max_steps, log):
    """Superlattice relax that (1) resumes from the last printed positions when an earlier run was stopped (sl.out without
    sl.done; the old output is kept as sl.out.prev<k>), (2) stops after max_steps ionic steps in total (pw.x nstep; at nstep
    BFGS ends without moving the ions, so density and positions on disk still belong together), and (3) after any other
    unconverged ending runs an SCF ('sl_final') at the last printed positions. That matters because after each SCF pw.x moves
    the ions and writes the new positions, so a density and positions taken mid-relax belong to different steps; a lineup
    from that pair carries a spurious dipole (~2 eV for a 0.01 A shift of an InAs slab). Soft interface modes keep BFGS
    crawling for many steps (Si|AlAs: max force 2.5e-3 Ry/bohr, energy -0.15 mRy/step from step 12 to 17) while the lineup
    changes by ~0.01 eV. Returns (tag of the run to take the potential from, info)."""
    import glob
    nat = len(sym)
    done_steps, k = 0, 0
    for f in sorted(glob.glob(os.path.join(wd, 'sl.out.prev*'))):
        done_steps += open(f).read().count('\n!')
        k += 1
    out = os.path.join(wd, 'sl.out')
    start = frac
    if os.path.exists(out) and not os.path.exists(os.path.join(wd, 'sl.done')):
        txt = open(out).read()
        n = txt.count('\n!')
        pos = last_positions(txt, nat)
        if n and pos:
            os.rename(out, os.path.join(wd, f'sl.out.prev{k}'))
            done_steps += n
            log(f'resuming the superlattice relax after {done_steps} ionic steps (positions from sl.out.prev{k})')
    prevs = sorted(glob.glob(os.path.join(wd, 'sl.out.prev*')))
    if prevs:
        start = last_positions(open(prevs[-1]).read(), nat)
    left = max(1, max_steps - done_steps)
    # A superlattice with a (nearly) gapless PBE layer (strained InAs: 0.04 eV) can leave fixed occupations sloshing between two
    # levels: AlAs|InAs at the step-9 positions stalled at 1.5e-4 Ry for 36 iterations (2026-12-14). Then use the same cold smearing
    # as the gapless bulk references (marker sl.smeared, written by hand or after a failed fixed-occupation SCF).
    smear = ", occupations='smearing', smearing='mv', degauss=0.005"
    es = smear if os.path.exists(os.path.join(wd, 'sl.smeared')) else ''
    if not os.path.exists(os.path.join(wd, 'sl.done')):
        try:
            run_pw('sl', pw_input('sl', cell, sym, start, (8, 6, 1), ecut, calc='relax', ions=True,
                                  extra_ctrl=f', nstep={left}', extra_sys=es), np_, wd)
        except (RuntimeError, subprocess.CalledProcessError):     # relax: pw.x exits non-zero when an SCF does not converge
            if es or 'convergence NOT achieved' not in open(out).read():
                raise
            log('superlattice SCF did not converge with fixed occupations: rerunning with cold smearing (0.005 Ry)')
            open(os.path.join(wd, 'sl.smeared'), 'w').close(); es = smear
            run_pw('sl', pw_input('sl', cell, sym, start, (8, 6, 1), ecut, calc='relax', ions=True,
                                  extra_ctrl=f', nstep={left}', extra_sys=es), np_, wd)
    txt = open(out).read()
    steps = done_steps + txt.count('\n!')
    f = [l for l in txt.splitlines() if 'Total force' in l]
    tf = float(f[-1].split()[3]) if f else None
    if 'bfgs converged' in txt:
        return 'sl', dict(converged=True, steps=steps, total_force_final=tf)
    if 'maximum number of steps has been reached' in txt:
        # at nstep BFGS stops without moving the ions (terminate_bfgs), so the saved density and positions belong together
        log(f'relax stopped at the cap ({steps} ionic steps, total force {tf} Ry/bohr, forc_conv_thr {FTHR})')
        return 'sl', dict(converged=False, steps=steps, total_force_final=tf)
    pos = last_positions(txt, nat) or start
    log(f'relax ended after {steps} ionic steps without converging: final SCF at the last positions')
    run_pw('sl_final', pw_input('sl_final', cell, sym, pos, (8, 6, 1), ecut, extra_sys=es), np_, wd)
    f = [l for l in open(os.path.join(wd, 'sl_final.out')).read().splitlines() if 'Total force' in l]
    return 'sl_final', dict(converged=False, steps=steps, total_force_final=float(f[-1].split()[3]) if f else None)


def nbnd_for(mat, ncell):
    val = {'Si': 4, 'Ge': 14, 'Ga': 13, 'P': 5, 'As': 15, 'Al': 3, 'In': 13, 'Sb': 15,
           'Zn': 20, 'Cd': 20, 'Hg': 20, 'Te': 16}      # z_valence of the PseudoDojo SR files in interfaces/pseudo
    cat, an = SPECIES[mat]
    return ncell * 2 * (val[cat] + val[an]) // 2


if __name__ == '__main__':
    main()
