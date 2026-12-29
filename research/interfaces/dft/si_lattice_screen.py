"""Narrow-gap crystals that fit silicon's lattice: relaxed lattice and gap in PBE.

Why now: an Al-P double layer inside the silicon shifts the bands of ANY film by up to about 0.013 eV per 1 % of a layer (coverage_check.py). A wrong band position no longer excludes a material; what is left is the fit to
the lattice, the gap (0.3 to 0.6 eV) and the absorption. Three families that fit (001) silicon, a = 5.431 A, or sqrt2 a = 7.680 A turned by 45 degrees:
    pyrites with 20 valence electrons per metal and pair: FeS2 (measured 5.418 A, gap 0.95 eV: control), CoPS, CoAsS (ordered as in ullmannite: every pair is P-S or As-S)
    skutterudite CoP3 (measured 7.707 A, gap ~0.45 eV from resistivity: control for the turned fit)
    half-Heusler compounds with 18 valence electrons; many of these small ones crystallise in the TiNiSi structure instead, so they would have to be forced by the substrate. Not checked here.
PBE gaps of the pyrites and of CoP3 come out too small, those of half-Heusler compounds are close to measured. No spin polarisation: all are closed shells.

    python si_lattice_screen.py --np 4 --nk 4      -> ../results/si_lattice_screen.json"""
import argparse
import json
import os
import re

import numpy as np

import cufes2 as C

Q = C.Q
RES = os.path.join(C.HERE, '..', 'results', 'si_lattice_screen.json')
WD = os.path.join(os.path.dirname(C.WORK), 'si_lattice')
A_PBE, A_EXP = 5.469, 5.431
HH = [('V', 'Co', 'Si', 5.45), ('V', 'Co', 'Ge', 5.60), ('Ti', 'Co', 'P', 5.45), ('Ti', 'Co', 'As', 5.65), ('Ti', 'Ni', 'Si', 5.60), ('Ti', 'Ni', 'Ge', 5.70), ('V', 'Fe', 'P', 5.35), ('V', 'Fe', 'As', 5.55), ('Nb', 'Co', 'Si', 5.65),
      ('Nb', 'Fe', 'P', 5.55), ('Mn', 'Co', 'Al', 5.50), ('Cr', 'Co', 'Al', 5.50), ('Cr', 'Fe', 'Si', 5.40), ('Sc', 'Ni', 'P', 5.70), ('Sc', 'Co', 'S', 5.65)]
LIST = {**{x + y + z: ('hh', (x, y, z), a, None) for x, y, z, a in HH if (x, y, z) not in (('Mn', 'Co', 'Al'), ('Cr', 'Co', 'Al'))},
        'FeS2': ('pyrite', ('Fe', 'S', 'S'), 5.418, 5.418), 'CoPS': ('pyrite', ('Co', 'P', 'S'), 5.42, 5.422), 'CoAsS': ('pyrite', ('Co', 'As', 'S'), 5.58, 5.58), 'CoP3': ('skutterudite', ('Co', 'P'), 7.707, 7.707)}
FCC = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
BCC = np.array([[-.5, .5, .5], [.5, -.5, .5], [.5, .5, -.5]])


def structure(name):
    """cell (A), symbols, fractional positions, cubic lattice constant / fit to silicon (1 or sqrt2)."""
    kind, el, a, _ = LIST[name]
    if kind == 'hh':
        cart = np.array([(0, 0, 0), (.25, .25, .25), (.5, .5, .5)]); return a * FCC, list(el), cart @ np.linalg.inv(FCC) % 1, 1.
    if kind == 'pyrite':
        u = .385; m = [(0, 0, 0), (.5, 0, .5), (0, .5, .5), (.5, .5, 0)]; x = np.array([(u, u, u), (.5 - u, -u, .5 + u), (-u, .5 + u, .5 - u), (.5 + u, .5 - u, -u)])
        return a * np.eye(3), [el[0]] * 4 + [el[1]] * 4 + [el[2]] * 4, np.vstack([m, x, -x]) % 1, 1.
    y, z = .145, .348; co = [(.25, .25, .25), (.75, .75, .25), (.75, .25, .75), (.25, .75, .75)]                                    # Im-3, origin on the empty cage
    p = [(0, s * y, t * z) for s in (1, -1) for t in (1, -1)]; p = p + [(v[2], v[0], v[1]) for v in p] + [(v[1], v[2], v[0]) for v in p]
    return a * BCC, [el[0]] * 4 + [el[1]] * 12, np.array(co + p) @ np.linalg.inv(BCC) % 1, 2 ** .5


def valence(e):
    return float(re.search(r'z_valence\s*=\s*"\s*([\d.E+-]+)', open(os.path.join(Q.env()[2], e + '.upf')).read()).group(1))


def text(tag, cell, sym, frac, k, calc, ecut=90):
    els = sorted(set(sym), key=sym.index); n = int(round(sum(valence(e) for e in sym)))
    return (f"&control\n calculation='{calc}', prefix='{tag}', outdir='./tmp_{tag}', pseudo_dir='{Q.env()[2]}', tprnfor=.true., tstress=.true., disk_io='low', forc_conv_thr=1d-3, etot_conv_thr=1d-4, nstep=40\n/\n"
            f"&system\n ibrav=0, nat={len(sym)}, ntyp={len(els)}, ecutwfc={ecut}, nbnd={n // 2 + 8}, occupations='smearing', smearing='gauss', degauss=0.002\n/\n"
            "&electrons\n conv_thr=1d-9, mixing_beta=0.3, electron_maxstep=150\n/\n&ions\n/\n&cell\n press_conv_thr=0.3\n/\n"
            'ATOMIC_SPECIES\n' + ''.join(f' {e} 30.0 {e}.upf\n' for e in els) + 'CELL_PARAMETERS angstrom\n' + ''.join(' %.9f %.9f %.9f\n' % tuple(v) for v in cell) +
            'ATOMIC_POSITIONS crystal\n' + ''.join(' %s %.9f %.9f %.9f\n' % (s, *p) for s, p in zip(sym, frac)) + 'K_POINTS automatic\n %d %d %d 0 0 0\n' % ((k,) * 3))


def final_cell(out):
    b = re.findall(r'CELL_PARAMETERS \(angstrom\)\n((?:.+\n){3})', out)[-1]; return np.array([[float(x) for x in q.split()] for q in b.strip().split('\n')])


def main(np_):
    os.makedirs(WD, exist_ok=True); r = json.load(open(RES)) if os.path.exists(RES) else {}
    for n in LIST:
        if n in r:
            continue
        kind, el, a0, measured = LIST[n]; cell, sym, frac, fit = structure(n); k = {'hh': (8, 14), 'pyrite': (4, 7), 'skutterudite': (4, 6)}[kind]
        try:
            for i in (1, 2):                                                          # twice, so that the basis belongs to the final cell
                out = Q.run_pw(f'{n}_vc{i}', text(f'{n}_vc{i}', cell, sym, frac, k[0], 'vc-relax'), np_, WD); cell, frac = final_cell(out), Q.last_positions(out, len(sym))
            Q.run_pw(n, text(n, cell, sym, frac, k[1], 'scf'), np_, WD); Ev, Ec = C.edges(n, WD)
        except Exception as e:                                                        # noqa: BLE001  one failed compound must not stop the list
            r[n] = dict(error=str(e)[:200]); json.dump(r, open(RES, 'w'), indent=1); print(n, 'FAILED', str(e)[:120], flush=True); continue
        a = float(abs(np.linalg.det(cell)) * {'hh': 4, 'pyrite': 1, 'skutterudite': 2}[kind]) ** (1 / 3)
        r[n] = dict(kind=kind, a=a, mismatch=a / fit / A_PBE - 1, measured=measured and measured / fit / A_EXP - 1, gap=float(Ec - Ev)); json.dump(r, open(RES, 'w'), indent=1)
        print(f'{n}: a {a:.3f} A, against silicon {100 * r[n]["mismatch"]:+.1f} %' + (f' (measured {100 * r[n]["measured"]:+.1f} %)' if measured else '') + f', PBE gap {r[n]["gap"]:+.2f} eV', flush=True)


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--np', type=int, default=4); q.add_argument('--nk', type=int); a = q.parse_args(); Q.NK = a.nk; main(a.np)
