"""How much of a deep acceptor can silicon hold? Formation energies of substitutional and interstitial X in Si (PBE, 64 atoms).

The reach grows with the number of neutral acceptors, so a level at the right depth is only useful if the solubility is high.
  E_sub = E(Si63 X) - 63/64 E(Si64) - E(X metal)       X takes the place of a silicon atom
  E_int = E(Si64 X) - E(Si64) - E(X metal)             neutral X on the tetrahedral interstitial site (atoms there diffuse fast,
                                                       are not acceptors, and act as donors that empty the acceptors)
All energies at 90 Ry (60 Ry squeezes Cd metal by 24 %); E(Si63 X) is the 90 Ry energy of acceptor_levels.py (same cell and k mesh). Solubility relative to indium (2.7e17 cm-3, reach.md):
  E_int(q) = E(Si64 X, q+) - E(Si64) - E(X metal) + q (Ev + E_F)      X between the atoms after giving q electrons away; Ev from the In marker,
                                                       q (q + 1) x 0.11 eV for the periodic images of the charge
  N(X) = N(In) exp(-(E_sub(X) - E_sub(In)) / kT)       same vibrational and melting entropy assumed for all: factor ~10 uncertainty
Limits: the X-rich phase is the elemental solid (silicides such as Cu3Si and Mg2Si are more stable: upper limits for Cu, Mg);
Hg is a gas at these temperatures (upper limit); B has no simple reference and is left out; neutral defects only.

    python solubility.py --metals --np 4          # Si64 and the elemental solids (minutes)
    python solubility.py --interstitial Cd --np 4 # 65-atom relaxation (resumable)
    python solubility.py --charged Zn --np 4      # the same atom as a donor (needs the neutral run)
    python solubility.py --summary                # -> ../results/solubility.{json,md}
"""
import argparse
import json
import os
import sys

import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.data import atomic_masses, atomic_numbers

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import acceptor_levels as A                                    # noqa: E402
sys.path.insert(0, os.path.join(HERE, '..', '..', 'interfaces', 'dft'))
from qe_offset import site_potentials                          # noqa: E402
Q = A.Q

RES = os.path.join(HERE, '..', 'results', 'solubility.json')
WORK = os.path.join(A.WORK, 'solubility')
KB, N_IN, ECUT = 8.617333e-5, 2.7e17, 90
ODD = ('Cu', 'Ag', 'Au', 'Al', 'Ga', 'In', 'Tl')              # odd electron number on the interstitial site: spin-polarised


DONOR = {'Be': 2, 'Mg': 2, 'Zn': 2, 'Cd': 2, 'Hg': 2, 'Cu': 1, 'Ag': 1, 'Au': 1}      # electrons given away between the atoms
E_IMAGE = 14.4 * 2.837 / (2 * 11.7 * 2 * A.A_SI) * (1 - (1 - 1 / 11.7) / 3)             # Lany-Zunger correction for charge 1 (eV)

BOIL = {'Zn': (115.3e3, 1180.), 'Cd': (99.9e3, 1040.), 'Hg': (59.1e3, 629.9), 'Mg': (128.0e3, 1363.)}      # heat of vaporisation (J/mol), boiling point (K)


def vapour_pressure(el, T):
    """Pressure (atm) of X vapour over the liquid (Clausius-Clapeyron from the boiling point); 0 for the metals that do not boil below 1700 K."""
    return float(np.exp(BOIL[el][0] / 8.314 * (1 / BOIL[el][1] - 1 / T))) if el in BOIL else 0.


def bct(el, a, c):
    return Atoms(el, scaled_positions=[(0, 0, 0)], cell=[[-a / 2, a / 2, c / 2], [a / 2, -a / 2, c / 2], [a / 2, a / 2, -c / 2]], pbc=True)


def gallium():
    from ase.spacegroup import crystal
    return crystal('Ga', [(0, 0.1549, 0.081)], spacegroup=64, cellpar=[4.519, 7.658, 4.526, 90, 90, 90], primitive_cell=True)


def rhombohedral(el, a, al):
    from ase.geometry import cellpar_to_cell
    return Atoms(el, scaled_positions=[(0, 0, 0)], cell=cellpar_to_cell([a, a, a, al, al, al]), pbc=True)


METALS = {'Al': lambda: bulk('Al', 'fcc', a=4.05), 'Cu': lambda: bulk('Cu', 'fcc', a=3.615), 'Ag': lambda: bulk('Ag', 'fcc', a=4.085),
          'Au': lambda: bulk('Au', 'fcc', a=4.078), 'Be': lambda: bulk('Be', 'hcp', a=2.286, c=3.584),
          'Mg': lambda: bulk('Mg', 'hcp', a=3.209, c=5.211), 'Zn': lambda: bulk('Zn', 'hcp', a=2.665, c=4.947),
          'Cd': lambda: bulk('Cd', 'hcp', a=2.979, c=5.617), 'Tl': lambda: bulk('Tl', 'hcp', a=3.457, c=5.525),
          'In': lambda: bct('In', 3.253, 4.947), 'Ga': gallium, 'Hg': lambda: rhombohedral('Hg', 3.005, 70.53)}


def metal_text(tag, s, el, dk=0.17):
    k = [max(1, int(np.ceil(2 * np.pi * np.linalg.norm(b) / dk))) for b in s.cell.reciprocal()]
    return (f"&control\n calculation='vc-relax', prefix='{tag}', outdir='./tmp_{tag}', pseudo_dir='{A.PSEUDO}', disk_io='nowf', nstep=60\n/\n"
            f"&system\n ibrav=0, nat={len(s)}, ntyp=1, ecutwfc={ECUT}, occupations='smearing', smearing='mv', degauss=0.01\n/\n"
            f"&electrons\n conv_thr=1d-9, mixing_beta=0.4\n/\n&ions\n/\n&cell\n/\n"
            f'ATOMIC_SPECIES\n {el} {atomic_masses[atomic_numbers[el]]:.3f} {el}.upf\nCELL_PARAMETERS angstrom\n' +
            ''.join(' %.10f %.10f %.10f\n' % tuple(v) for v in s.cell) + 'ATOMIC_POSITIONS crystal\n' +
            ''.join(' %s %.10f %.10f %.10f\n' % (el, *p) for p in s.get_scaled_positions()) +
            'K_POINTS automatic\n %d %d %d 0 0 0\n' % tuple(k))


def load():
    return json.load(open(RES)) if os.path.exists(RES) else {}


def save(key, val):
    r = load(); r[key] = val
    json.dump(r, open(RES, 'w'), indent=1)
    print(key, json.dumps(val), flush=True)


def metals(np_, only=None):
    os.makedirs(WORK, exist_ok=True)
    if 'Si64' not in load() and not only:
        Q.NK = 1
        s = A.cell('Si')
        t = A.text('si64', s, 'Si', 0, 'scf', ECUT).replace('ntyp=2', 'ntyp=1')
        sp = f" Si {atomic_masses[14]:.3f} Si.upf\n"
        save('Si64', A.energy(Q.run('si64', t.replace(sp + sp, sp), np_, WORK))); Q.clean(WORK, 'si64')
    for el in only or METALS:
        if 'metal_' + el in load():
            continue
        Q.NK = np_
        s = METALS[el]()
        txt = Q.run('m_' + el, metal_text('m_' + el, s, el), np_, WORK)
        assert 'End final coordinates' in txt, el                    # the last energy is the SCF in the final cell
        save('metal_' + el, dict(E=A.energy(txt) / len(s), natoms=len(s))); Q.clean(WORK, 'm_' + el)


def interstitial(el, np_):
    if 'int_' + el in load():
        return
    os.makedirs(WORK, exist_ok=True)
    Q.NK = 1
    s = A.cell('Si')
    s = Atoms(el, positions=[np.full(3, A.A_SI / 2)], cell=s.cell, pbc=True) + s      # tetrahedral site, X first
    t = 'i_' + el
    spin = A.SPIN
    A.SPIN = ODD
    try:
        f = A.relaxed(Q.run(t, A.text(t, Q.resume_positions(WORK, t, s), el, 0, 'relax'), np_, WORK), s)      # 60 Ry
        txt = Q.run(t + '_90', A.text(t + '_90', f, el, 0, 'scf', ECUT), np_, WORK)
    finally:
        A.SPIN = spin
    save('int_' + el, dict(E=A.energy(txt), bond=float(np.sort(f.get_distances(0, range(1, len(f)), mic=True))[:4].mean()))); Q.clean(WORK, t); Q.clean(WORK, t + '_90')


def far_sites(s):
    """Atoms farthest from atom 0 (one symmetry shell)."""
    d = s.get_distances(0, range(len(s)), mic=True)
    return s[[int(i) for i in np.where(d > d.max() - 0.02)[0]]]


def far_potential(tag, s):
    """Potential (eV) averaged over 1 A around the farthest atoms, exact in Fourier space. A.v_far averages grid points, which is only good for an atom exactly on
    a grid point (always so for the acceptors, not for the relaxed atoms here: 0.39 eV wrong for Zn)."""
    from ase.io.cube import read_cube_data
    cache = os.path.join(WORK, f'vexact_{tag}.json')
    if not os.path.exists(cache):
        Q.run(f'pp_{tag}', f"&inputpp\n prefix='{tag}', outdir='./tmp_{tag}', filplot='{tag}.pot', plot_num=11\n/\n"
              f"&plot\n iflag=3, output_format=6, fileout='{tag}.cube'\n/\n", 1, WORK, 'pp.x')
        v, _ = read_cube_data(os.path.join(WORK, f'{tag}.cube'))
        json.dump(float(site_potentials(v * A.RY, far_sites(s), r=1.0).mean()), open(cache, 'w'))
    return json.load(open(cache))


def reference(np_):
    """Exact minus grid average for an atom on a grid point (Si64): puts far_potential on the scale of the acceptor runs."""
    if 'V_offset' in load():
        return
    Q.NK = 1; s = A.cell('Si'); t = 'si64_v'
    sp = f" Si {atomic_masses[14]:.3f} Si.upf\n"
    Q.run(t, A.text(t, s, 'Si', 0, 'scf', ECUT).replace('ntyp=2', 'ntyp=1').replace(sp + sp, sp), np_, WORK)
    exact = far_potential(t, s)
    os.remove(os.path.join(WORK, f'pp_{t}.done'))                                         # v_far writes the same cube again and deletes it
    grid = A.v_far(WORK, t, s)
    save('V_Si64', grid); save('V_offset', exact - grid); Q.clean(WORK, t)


def charged(el, np_):
    if 'intq_' + el in load():
        return
    reference(np_)
    Q.NK = 1; q = DONOR[el]
    s = A.cell('Si')
    s = Atoms(el, positions=[np.full(3, A.A_SI / 2)], cell=s.cell, pbc=True) + s
    out = os.path.join(WORK, f'i_{el}.out')                                               # neutral geometry (lost with an old container: from the bond length)
    f0 = A.relaxed(open(out).read(), s) if os.path.exists(out) else A.start_from_bond(s, load()['int_' + el]['bond'])
    spin = A.SPIN
    try:
        A.SPIN = ODD
        t0 = f'iqv_{el}'
        Q.run(t0, A.text(t0, f0, el, 0, 'scf', ECUT), np_, WORK)
        v = far_potential(t0, f0) - load()['V_offset']
        for x in ('cube', 'pot'):
            if os.path.exists(os.path.join(WORK, f'{t0}.{x}')):
                os.remove(os.path.join(WORK, f'{t0}.{x}'))
        A.SPIN = ()                                                                       # closed shells
        t = f'iq_{el}'
        f = A.relaxed(Q.run(t, A.text(t, Q.resume_positions(WORK, t, f0), el, q, 'relax'), np_, WORK), s)
        txt = Q.run(t + '_90', A.text(t + '_90', f, el, q, 'scf', ECUT), np_, WORK)
    finally:
        A.SPIN = spin
    save('intq_' + el, dict(q=q, E=A.energy(txt), V_far=v, bond=float(np.sort(f.get_distances(0, range(1, len(f)), mic=True))[:4].mean())))
    for x in (t0, t, t + '_90'):
        Q.clean(WORK, x)


def charged_energy(r, levels, el, EF):
    """Formation energy (eV) of the q+ interstitial with the Fermi level EF above the valence top."""
    d = r['intq_' + el]; q = d['q']
    ev = d['V_far'] + levels['In']['ecut90']['D'] - A.MEASURED['In']                      # valence top on the scale of this cell
    return d['E'] - r['Si64'] - r['metal_' + el]['E'] + q * (ev + EF) + q * (q + 1) * E_IMAGE


def acceptor_share(r, levels, el, EF, T, level):
    """Fraction of X on silicon sites at temperature T: neutral and singly charged states of both sites. level: (0/-) level above the valence top."""
    mu = r['metal_' + el]['E']; b = 1 / (KB * T)
    es = levels[el]['ecut90']['E0'] - 63 / 64 * r['Si64'] - mu; ei = r['int_' + el]['E'] - r['Si64'] - mu
    n_s = np.exp(-b * es) * (1 + np.exp(b * (EF - level)))
    n_i = np.exp(-b * ei) + (np.exp(-b * charged_energy(r, levels, el, EF)) if 'intq_' + el in r else 0)
    return float(n_s / (n_s + n_i))


def table(r, levels, T=(1350., 1550.)):
    """{X: (E_sub, E_int or None, N at both temperatures)} from the stored energies (eV)."""
    out = {}
    for el in METALS:
        if 'metal_' + el in r and 'ecut90' in levels.get(el, {}):
            mu = r['metal_' + el]['E']
            out[el] = [levels[el]['ecut90']['E0'] - 63 / 64 * r['Si64'] - mu, r['int_' + el]['E'] - r['Si64'] - mu if 'int_' + el in r else None]
    ref = out['In'][0]
    return {el: (es, ei, [N_IN * float(np.exp(-(es - ref) / (KB * t))) for t in T]) for el, (es, ei) in out.items()}


def summary():
    lev = json.load(open(A.RES))
    t = table(load(), lev)
    L = ['# Solubility of acceptors in Si from formation energies (PBE, 64 atoms, relative to indium)', '',
         '`dft/solubility.py`. N = 2.7e17 cm-3 (In) x exp(-(E_sub - E_sub(In)) / kT); a factor ~10 uncertainty. Interstitial atoms are fast diffusers and '
         'not acceptors: E_int below E_sub means that most of X does not act as an acceptor.', '',
         'N is the value next to the liquid metal. Zn, Cd, Hg and Mg boil below 1550 K: N needs the vapour pressure p in a sealed tube, and falls to N / p at 1 atm.', '',
         '| X | substitutional (eV) | interstitial (eV) | N at 1350 K (cm-3) | N at 1550 K (cm-3) | p at 1350 K (atm) | N at 1350 K and 1 atm |', '|---|---|---|---|---|---|---|']
    for el in sorted(t, key=lambda e: t[e][0]):
        es, ei, n = t[el]
        p = vapour_pressure(el, 1350.)
        L.append('| %s | %.2f | %s | %.1e | %.1e | %s | %.1e |' % (el, es, '-' if ei is None else '%.2f' % ei, *n, '%.1f' % p if p else '-', n[0] / max(p, 1.)))
    r = load()
    if any(k.startswith('intq_') for k in r):
        L += ['', '## Interstitial X as a donor', '',
              'Share of X on silicon sites (acceptors), with the Fermi level EF above the valence top. +-0.3 eV on the charged energies, i.e. a factor ~10 on the ratio.', '',
              '| X | q | E_int(q) at EF = 0 (eV) | share at 1550 K, EF = 0.15 | EF = 0.33 (intrinsic) | EF = 0.5 |', '|---|---|---|---|---|---|']
        for el in t:
            if 'intq_' + el in r and 'int_' + el in r:
                lv = A.MEASURED.get(el) or A.marker(lev, el)[0]
                L.append('| %s | %d+ | %.2f | %s |' % (el, r['intq_' + el]['q'], charged_energy(r, lev, el, 0.),
                                                     ' | '.join('%.2f' % acceptor_share(r, lev, el, ef, 1550., lv) for ef in (.15, .33, .5))))
    open(RES.replace('.json', '.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--metals', action='store_true'); ap.add_argument('--only', nargs='*'); ap.add_argument('--interstitial'); ap.add_argument('--charged')
    ap.add_argument('--np', type=int, default=4); ap.add_argument('--summary', action='store_true')
    a = ap.parse_args()
    if a.metals:
        metals(a.np, a.only)
    if a.interstitial:
        interstitial(a.interstitial, a.np)
    if a.charged:
        charged(a.charged, a.np)
    if a.summary:
        summary()
