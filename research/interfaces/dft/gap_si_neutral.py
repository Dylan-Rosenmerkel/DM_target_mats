"""GaP on Si(001) through a contact without a dipole: two transition planes instead of one (Harrison, Kraut, Waldrop & Grant, PRB 18, 4402 (1978)).

Why: the phosphorus contact (one half P, half Si plane, qe_mixed001.py) lifts the film by 0.31 eV but holds a filled level 0.31 eV above Ev(Si) that catches holes.
Count nuclear charges against silicon (Ga -1, P +1). Planes from silicon into the film, charge per site, and the field behind each plane (their running sum):
    V   : Si | Si3P1 (+1/4) | Ga3Si1 (-3/4) | P (+1) | Ga (-1) | ...      field +1/4, -1/2, +1/2, -1/2, ...
    III : Si | Si3Ga1 (-1/4) | P3Si1 (+3/4) | Ga (-1) | P (+1) | ...      the same with the signs swapped
The potential then swings evenly around silicon's (planes at 0, -1/4, +1/4, -1/4, ...): no field and no step, as at the (110) face. Expected: Ev(GaP) - Ev(Si) = -0.31 eV
and no level far above Ev(Si). One P (or Ga) in four sits in the last silicon plane, one Si in four in the first film plane, placed so that it does not touch that P (or Ga).
80 atoms: 4 per plane, 20 planes; both contacts alike. PBE, 60 Ry, a = a_Si; bulk references of cufes2.py (same settings).

    python gap_si_neutral.py --variant V --np 4        -> ../results/dft_gap_si_neutral.json
"""
import argparse
import json
import os
import shutil
import subprocess
import xml.etree.ElementTree as ET

import numpy as np

import cufes2 as C

Q = C.Q
RES = os.path.join(C.HERE, '..', 'results', 'dft_gap_si_neutral.json')
WORK = os.path.join(os.path.dirname(C.WORK), 'gap_si_neutral')
NSI, NFILM = 7, 9                                               # pure silicon planes, pure film planes between the transition planes
CONTACT = (NSI, NSI + 1, NSI + NFILM + 2, NSI + NFILM + 3)      # their plane numbers


def sites(i):
    """In-plane positions (units of a) of the 4 atoms of plane i (spacing a/4) in the cell (1, 1), (1, -1)."""
    p = i // 2
    s = [(0, 0), (.5, .5)] if p % 2 == 0 else [(0, .5), (.5, 0)]
    s = [(x + dx, y) for x, y in s for dx in (0, 1)]
    return [(x + .25 * (i % 2), y + .25 * (i % 2)) for x, y in s]


def neighbours(i, j, k):
    """Sites of plane k = i +- 1 bonded to atom j of plane i."""
    T = np.array([[1, 1], [1, -1]]); out = []
    for m, q in enumerate(sites(k)):
        d = (np.array(q) - sites(i)[j]) @ np.linalg.inv(T); d = (d - np.round(d)) @ T
        w = min(np.hypot(*(d + np.array(s) @ T)) for s in [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1)])
        if w < .36:
            out.append(m)
    return out


def cell(variant):
    N = NSI + NFILM + 4; ga, p = ('Ga', 'P') if variant == 'V' else ('P', 'Ga')
    pl = [['Si'] * 4 for _ in range(N)]
    for i in range(NSI + 1, NSI + NFILM + 3):
        pl[i] = [ga if i % 2 == 0 else p] * 4
    a, b, c, d = CONTACT
    for si, film in ((a, b), (d, c)):                           # one foreign atom in the silicon plane, one Si in the film plane that does not touch it
        pl[si][0] = p; pl[film][min(set(range(4)) - set(neighbours(si, 0, film)))] = 'Si'
    sym = [s for q in pl for s in q]; cart = np.array([(x, y, i / 4) for i in range(N) for x, y in sites(i)]); L = np.array([[1, 1, 0], [1, -1, 0], [0, 0, N / 4]], float)
    return C.A_SI * L, sym, cart @ np.linalg.inv(L) % 1, np.repeat(np.arange(N), 4)


def line_up(sym, plane, V, gap, si):
    """Ev(GaP) - Ev(Si) from the middle planes; Ga and P sites separately."""
    sym = np.array(sym); s = (plane >= 2) & (plane <= NSI - 3); f = (plane >= NSI + 4) & (plane <= NSI + NFILM - 1)
    EvSi = si['Ev'] + V[s].mean() - si['Vcat']
    d = [gap['Ev'] + V[f & (sym == e)].mean() - gap[k] - EvSi for e, k in (('Ga', 'Vcat'), ('P', 'Van'))]
    return float(np.mean(d)), [float(x) for x in d], float(EvSi)


def shares(rho, z):
    """Part of |psi|^2 in the silicon, on the four contact planes and in the film (nearest atomic plane)."""
    g = np.arange(len(rho)) / len(rho); q = np.abs((g[:, None] - z[None] + .5) % 1 - .5).argmin(1); c = np.isin(q, CONTACT)
    return dict(Si=round(float(rho[q < NSI].sum() / rho.sum()), 3), contact=round(float(rho[c].sum() / rho.sum()), 3), GaP=round(float(rho[(q >= NSI) & ~c].sum() / rho.sum()), 3))


def states(tag, wd, L, sym, pos, plane, EvSi, np_, below=3, above=3):
    """Energies against Ev(Si) and layer shares of the states around the gap at Gamma."""
    from ase.io.cube import read_cube_data
    qe, mpi, _ = Q.env(); t = tag + '_g'; dst = os.path.join(wd, f'tmp_{t}', f'{t}.save')
    shutil.rmtree(dst, ignore_errors=True); shutil.copytree(os.path.join(wd, f'tmp_{tag}', f'{tag}.save'), dst)
    open(os.path.join(wd, t + '.in'), 'w').write(C.text(t, L, sym, pos, (1, 1, 1), 60, 0, 'nscf').replace(' tprnfor=.true.,', ''))
    subprocess.run(f'cd {wd} && {mpi} -np {np_} {qe}/pw.x -nk 1 -in {t}.in > {t}.out 2>&1', shell=True, check=True)
    bs = ET.parse(os.path.join(dst, 'data-file-schema.xml')).getroot().find('.//band_structure'); n = int(round(float(bs.find('nelec').text) / 2))
    e = np.array(bs.find('ks_energies').find('eigenvalues').text.split(), float) * C.HA; out = []
    z = np.array([np.angle(np.exp(2j * np.pi * pos[plane == i, 2]).mean()) / 2 / np.pi % 1 for i in range(plane.max() + 1)])
    for b in range(n - below + 1, n + above + 1):
        open(os.path.join(wd, 'psi.in'), 'w').write(f"&inputpp\n prefix='{t}', outdir='./tmp_{t}', filplot='psi', plot_num=7, kpoint(1)=1, kband(1)={b}\n/\n"
                                                    "&plot\n iflag=3, output_format=6, fileout='psi.cube'\n/\n")
        subprocess.run(f'cd {wd} && {qe}/pp.x -in psi.in > psi.out 2>&1', shell=True, check=True)
        rho, _ = read_cube_data(os.path.join(wd, 'psi.cube')); out.append(dict(E=round(float(e[b - 1] - EvSi), 3), filled=b <= n, share=shares(np.abs(rho).sum(axis=(0, 1)), z)))
    shutil.rmtree(os.path.join(wd, f'tmp_{t}'))
    return out


def main(variant, np_):
    wd = WORK; os.makedirs(wd, exist_ok=True); r = json.load(open(RES)) if os.path.exists(RES) else {}; b = C.load(); L, sym, frac, plane = cell(variant); t = 'neutral_' + variant
    out = Q.run_pw(t, C.text(t, L, sym, C.resume(t, wd, len(sym), frac), (2, 2, 1), 60, 0, 'relax'), np_, wd); pos = np.array(Q.last_positions(out, len(sym)))
    x = r.setdefault(variant, {})
    if 'dEv' not in x:
        s = C.stack(t, sym, pos, plane, wd); d, by, EvSi = line_up(sym, plane, np.array(s['V']), b['ecut60']['GaP'], b['full']['Si'])
        x.update(dEv=d, by_site=by, EvSi=EvSi, gap=s['gap'], V=s['V'], sym=sym, frac=pos.tolist()); json.dump(r, open(RES, 'w'), indent=1)
    if 'states' not in x:
        x['states'] = states(t, wd, L, sym, pos, plane, x['EvSi'], np_); json.dump(r, open(RES, 'w'), indent=1)
    for q in x['states']:
        print(q)
    print('%s: Ev(GaP) - Ev(Si) = %.3f eV (Ga %.3f, P %.3f), top filled state %+.2f eV, stack gap %.2f eV' % (variant, x['dEv'], *x['by_site'], max(q['E'] for q in x['states'] if q['filled']), x['gap']), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--variant', choices=['V', 'III'], required=True); ap.add_argument('--np', type=int, default=4); ap.add_argument('--nk', type=int, default=2)          # 4 pools need 16 GB
    a = ap.parse_args(); Q.NK = a.nk; main(a.variant, a.np)
