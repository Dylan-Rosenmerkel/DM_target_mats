"""First acceptor level (0/-) of substitutional impurities in Si from 64-atom supercells, calibrated on measured levels.

Target (research/deep_acceptors/README.md): a neutral acceptor near Ev + 0.46 eV would run at ~70 K, where CCDs still work.

Method. For impurity X in a 2x2x2 conventional cell (PBE, PseudoDojo SR, 60 Ry, one irreducible k point of the shifted 2x2x2 mesh
under T_d symmetry):  relax X0;  one SCF of X- in the X0 geometry;  relax X-.
  D(X)  = E(X-) - E(X0) - V_far(X0)      electron added to the acceptor, referred to the electrostatic potential at the Si
                                          atom farthest from X (each cell has its own average potential)
  level = 0.156 eV + D(X) - D(In)         marker method: finite-size, image-charge and band-filling errors are common to all
                                          singly charged acceptors and cancel; then a linear map fitted to B, Al, Ga, In, Tl
  E_FC  = E(X-; X0 geometry) - E(X-)      optical minus thermal threshold. The DM threshold is the optical one, dark counts
                                          follow the thermal one, so a small E_FC is wanted.
Zn 0.319, Cu 0.430 and Au 0.62 eV (measured) are not in the fit: they test it. Multi-hole centres (group II, IB) run spin-polarised.
Cutoff (2026-12-26): 60 Ry is far from converged for the d electrons of Zn and Cd (0.9 and 2.7 eV per atom in the metals; 90 Ry: 0.0002 and
0.02 eV). --recut 90 repeats the final X0 and X- energies at 90 Ry in the 60 Ry geometries and stores the largest force there.
Limits: PBE, T_d symmetry kept (no Jahn-Teller distortion), no spin-orbit; expect ~0.05-0.1 eV.

    python acceptor_levels.py --el In --np 4        # one impurity (resumable)
    python acceptor_levels.py --el In --recut 90    # D at 90 Ry in the relaxed geometries
    python acceptor_levels.py --summary             # table and fit -> ../results/dft_levels.{json,md}
"""
import argparse
import json
import os
import re
import sys

import numpy as np
from ase.build import bulk
from ase.data import atomic_masses, atomic_numbers

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'interfaces', 'dft'))
import qe_slab_ip as Q                                        # noqa: E402

RES = os.path.join(HERE, '..', 'results', 'dft_levels.json')
A_SI, ECUT, RY = 5.469, 60.0, 13.605693                        # PBE lattice constant (A), Ry, eV
MEASURED = {'B': 0.0444, 'Al': 0.069, 'Ga': 0.072, 'In': 0.156, 'Tl': 0.246, 'Zn': 0.319, 'Cu': 0.430, 'Au': 0.62,
            'Be': 0.191, 'Ag': 0.625}                       # Ag: DLTS Ec - 0.54...0.55 eV with a gap of 1.17 eV (sources in ../README.md)
FIT = ('B', 'Al', 'Ga', 'In', 'Tl')
SPIN = ('Be', 'Mg', 'Zn', 'Cd', 'Hg', 'Cu', 'Ag', 'Au')
WORK = os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'deep_acceptors')
PSEUDO = os.environ.get('IFX_PSEUDO_SR', os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'pseudo'))


def zval(el):
    return float(re.search(r'z_valence="\s*([\d.Ee+-]+)', open(os.path.join(PSEUDO, el + '.upf')).read(20000)).group(1))


def cell(el):
    s = bulk('Si', 'diamond', a=A_SI, cubic=True) * (2, 2, 2)
    s.symbols[0] = el
    return s


def text(tag, s, el, q, calc, ecut=None):
    nel = zval(el) + 4 * (len(s) - 1) - q
    spin = f' nspin=2, starting_magnetization(1)=0.3,' if el in SPIN else ''
    return (f"&control\n calculation='{calc}', prefix='{tag}', outdir='./tmp_{tag}', pseudo_dir='{PSEUDO}', disk_io='nowf',\n"
            f" tprnfor=.true., forc_conv_thr=1d-3, etot_conv_thr=1d-5, nstep=40\n/\n"
            f"&system\n ibrav=0, nat={len(s)}, ntyp=2, ecutwfc={ecut or ECUT}, tot_charge={q}, nbnd={int(nel / 2) + 14},{spin}\n"
            f" occupations='smearing', smearing='gauss', degauss=0.002\n/\n"
            f"&electrons\n conv_thr=1d-9, mixing_beta=0.4, electron_maxstep=150\n/\n&ions\n/\n"
            'ATOMIC_SPECIES\n' + ''.join(f' {e} {atomic_masses[atomic_numbers[e]]:.3f} {e}.upf\n' for e in (el, 'Si')) +
            'CELL_PARAMETERS angstrom\n' + ''.join(' %.10f %.10f %.10f\n' % tuple(v) for v in s.cell) +
            'ATOMIC_POSITIONS angstrom\n' + ''.join(' %s %.10f %.10f %.10f\n' % (a, *p) for a, p in zip(s.get_chemical_symbols(), s.positions)) +
            'K_POINTS automatic\n 2 2 2 1 1 1\n')


def energy(txt):
    return float(re.findall(r'^!\s+total energy\s+=\s+(-?[\d.]+)', txt, re.M)[-1]) * RY


def relaxed(txt, s):
    """Last ATOMIC_POSITIONS block of a finished relaxation."""
    L = txt.splitlines()
    i = [k for k, l in enumerate(L) if l.startswith('ATOMIC_POSITIONS (angstrom)')]
    if i:
        s = s.copy()
        s.positions = [[float(x) for x in l.split()[1:4]] for l in L[i[-1] + 1:i[-1] + 1 + len(s)]]
    return s


def v_far(wd, tag, s):
    """Electrostatic potential (V_bare + V_H, eV) averaged over 1 A around the Si atom farthest from the impurity."""
    from ase.io.cube import read_cube_data
    cache = os.path.join(wd, f'vfar_{tag}.json')                 # the cube is deleted after use: a restart must not need it
    if os.path.exists(cache):
        return json.load(open(cache))
    Q.run(f'pp_{tag}', f"&inputpp\n prefix='{tag}', outdir='./tmp_{tag}', filplot='{tag}.pot', plot_num=11\n/\n"
          f"&plot\n iflag=3, output_format=6, fileout='{tag}.cube'\n/\n", 1, wd, 'pp.x')
    v, at = read_cube_data(os.path.join(wd, f'{tag}.cube'))
    d = s.get_distances(0, range(len(s)), mic=True)
    p = s.positions[int(np.argmax(d))]
    n, L = np.array(v.shape), s.cell.lengths()
    g = np.stack(np.meshgrid(*[np.arange(k) * l / k for k, l in zip(n, L)], indexing='ij'), -1) - p
    g -= L * np.round(g / L)
    val = float(v[(g**2).sum(-1) < 1.0].mean()) * RY
    json.dump(val, open(cache, 'w'))
    for f in (f'{tag}.cube', f'{tag}.pot'):
        os.remove(os.path.join(wd, f))
    return val


def run(el, np_):
    allr = json.load(open(RES)) if os.path.exists(RES) else {}
    if 'D' in allr.get(el, {}):
        return
    Q.NK = 1
    wd = os.path.join(WORK, 'levels', el); os.makedirs(wd, exist_ok=True)
    s = cell(el)
    t0 = Q.run('q0', text('q0', Q.resume_positions(wd, 'q0', s), el, 0, 'relax'), np_, wd)
    s0 = relaxed(t0, s)
    v0 = v_far(wd, 'q0', s0)
    tv = Q.run('qm_vert', text('qm_vert', s0, el, -1, 'scf'), np_, wd)
    tm = Q.run('qm', text('qm', Q.resume_positions(wd, 'qm', s0), el, -1, 'relax'), np_, wd)
    sm = relaxed(tm, s0)
    bond = lambda x: float(np.sort(x.get_distances(0, range(1, len(x)), mic=True))[:4].mean())      # noqa: E731
    e0, ev, em = energy(t0), energy(tv), energy(tm)
    mag = re.findall(r'absolute magnetization\s+=\s+([\d.]+)', t0)
    r = dict(E0=e0, Em_vert=ev, Em=em, V_far=v0, D=em - e0 - v0, E_FC=ev - em, bond0=bond(s0), bondm=bond(sm),
             mag=float(mag[-1]) if mag else 0.0, ecut=ECUT, natoms=len(s))
    allr = json.load(open(RES)) if os.path.exists(RES) else {}
    allr[el] = r
    json.dump(allr, open(RES, 'w'), indent=1)
    print(el, json.dumps(r), flush=True)
    for t in ('q0', 'qm_vert', 'qm'):
        Q.clean(wd, t)


def start_from_bond(s, bond):
    """The four neighbours of atom 0 at the known bond length: a repeated relaxation (lost files) needs only a few steps."""
    s = s.copy()
    v = s.get_distances(0, range(len(s)), mic=True, vector=True); d = np.linalg.norm(v, axis=1)
    for i in np.argsort(d)[1:5]:
        s.positions[i] = s.positions[0] + v[i] * bond / d[i]
    return s


def max_force(txt, nat):
    """Largest force on an atom (eV/A) in the last force block; the 'Total force =' line is not an atom."""
    F = re.findall(r'^\s+atom\s+\d+\s+type\s+\d+\s+force =\s+(\S+)\s+(\S+)\s+(\S+)', txt, re.M)[-nat:]
    assert len(F) == nat, len(F)
    return float(np.linalg.norm(np.array(F, float), axis=1).max()) * RY / 0.529177


def recut(el, np_, ecut):
    allr = json.load(open(RES)); r = allr[el]; key = 'ecut%d' % ecut
    if key in r:
        return
    Q.NK = 1
    wd = os.path.join(WORK, 'levels', el); os.makedirs(wd, exist_ok=True)
    s = cell(el); g, e, f = {}, {}, {}
    for t, q, b in (('q0', 0, 'bond0'), ('qm', -1, 'bondm')):
        g[t] = relaxed(Q.run(t, text(t, Q.resume_positions(wd, t, start_from_bond(s, r[b])), el, q, 'relax'), np_, wd), s)
        out = Q.run(f'{t}_{ecut}', text(f'{t}_{ecut}', g[t], el, q, 'scf', ecut), np_, wd)
        e[t] = energy(out)
        f[t] = max_force(out, len(s))
    v0 = v_far(wd, f'q0_{ecut}', g['q0'])
    allr = json.load(open(RES))
    allr[el][key] = dict(E0=e['q0'], Em=e['qm'], V_far=v0, D=e['qm'] - e['q0'] - v0, fmax0=f['q0'], fmaxm=f['qm'])
    json.dump(allr, open(RES, 'w'), indent=1)
    print(el, key, json.dumps(allr[el][key]), flush=True)
    for t in ('q0', 'qm', f'q0_{ecut}', f'qm_{ecut}'):
        Q.clean(wd, t)


def marker(r, k, ref='In', key='ecut90'):
    """Level of k from the marker ref; at the high cutoff when both have it. Returns (level, high cutoff used)."""
    hi = key in r[k] and key in r[ref]
    d = lambda x: r[x][key]['D'] if hi else r[x]['D']                             # noqa: E731
    return MEASURED[ref] + d(k) - d(ref), hi


def summary():
    r = {k: v for k, v in json.load(open(RES)).items() if 'D' in v}
    if 'In' not in r:
        print('no In reference yet'); return
    raw = {k: marker(r, k)[0] for k in r}
    cut = {k: 90 if marker(r, k)[1] else 60 for k in r}
    f = [k for k in FIT if k in raw]
    if len(f) >= 3:
        b, a = np.polyfit([raw[k] for k in f], [MEASURED[k] for k in f], 1)
        rms = float(np.sqrt(np.mean([(a + b * raw[k] - MEASURED[k]) ** 2 for k in f])))
    else:
        a, b, rms = 0.0, 1.0, float('nan')
    L = ['# First acceptor level (0/-) of substitutional impurities in Si (PBE, 64 atoms, In marker)', '',
         'level = %.3f + %.3f x marker value, fitted to %s (rms %.3f eV). Be, Zn, Cu, Ag, Au are tests, not fitted. `dft/acceptor_levels.py`.' % (a, b, ', '.join(f), rms), '',
         '| X | marker level (eV) | calibrated (eV) | measured (eV) | optical - thermal (eV) | X-Si bond, neutral / charged (A) | abs. moment | cutoff (Ry) |', '|---|---|---|---|---|---|---|---|']
    for k in sorted(raw, key=raw.get):
        L.append('| %s | %.3f | %.3f | %s | %.3f | %.3f / %.3f | %.2f | %d |' % (k, raw[k], a + b * raw[k], MEASURED.get(k, '-'), r[k]['E_FC'], r[k]['bond0'], r[k]['bondm'], r[k]['mag'], cut[k]))
    hi = [k for k in raw if 'ecut90' in r[k]]
    if hi:
        L += ['', 'Change of D = E(X-) - E(X0) - V from 60 to 90 Ry (meV): ' + ', '.join('%s %+.0f' % (k, 1e3 * (r[k]['ecut90']['D'] - r[k]['D'])) for k in hi) +
              '. Only differences between elements change a level. Largest force at 90 Ry in the 60 Ry geometry (eV/A): ' +
              ', '.join('%s %.2f' % (k, max(r[k]['ecut90']['fmax0'], r[k]['ecut90']['fmaxm'])) for k in hi) + '.']
    open(RES.replace('.json', '.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--el'); ap.add_argument('--np', type=int, default=4); ap.add_argument('--summary', action='store_true')
    ap.add_argument('--recut', type=float, help='repeat the final energies at this cutoff (Ry)')
    a = ap.parse_args()
    if a.el:
        run(a.el, a.np)
        if a.recut:
            recut(a.el, a.np, int(a.recut))
    if a.summary:
        summary()
