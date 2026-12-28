"""Test of the functional: valence-band offset of CuGaS2, a sister of CuFeS2 without iron, for which a photoemission value exists.

Measured: Ev(GaAs) - Ev(CuGaS2) about 1.1 eV on GaAs(001) (JJAP 40, L428, 2001). With Ev(GaAs) - Ev(GaP) = 0.47 eV (Vurgaftman et al., JAP 89, 5815, 2001) that is
Ev(CuGaS2) - Ev(GaP) = -0.63 eV. Calculated here as for CuFeS2 (cufes2.py, stages str, sl, hyb): PBE stack along [110], then the HSE06 shift of both bulk valence tops.
If HSE06 meets the measured value, the copper-sulfur valence top is described and the HSE06 position of CuFeS2 (-0.24 eV against PBE+U) is the one to use;
if PBE meets it, the PBE+U position is. The test says nothing about the iron states.
Second pair, measured directly: Ev(CuInS2) - Ev(ZnSe) = +0.4 +- 0.1 eV (photoemission, ZnSe on epitaxial CuInS2, MRS Proc.); strained to ZnSe.

    python cugas2.py --np 4 --nk 4 [--pair CuInS2]      -> ../results/dft_cugas2.json, dft_cuins2.json
"""
import argparse
import json
import os
import shutil

import numpy as np

import cufes2 as C
from cufes2 import Q, hybrid

# film cell measured, times the PBE / measured lattice of the substrate; the sulfur position is relaxed. a: PBE lattice of the substrate.
# hse: HSE06 - PBE of its valence top (GaP: dft_hse_edges_sr.json, same definition; None: calculated here). so: a third of its spin-orbit splitting (raises its valence top).
PAIRS = {'CuGaS2': dict(metal='Ga', sub=('Ga', 'P'), a=C.A_SI, own=(5.351 * C.SCALE, 10.478 * C.SCALE), measured=-1.1 + 0.47, hse=-0.452, so=0.03),
         'CuInS2': dict(metal='In', sub=('Zn', 'Se'), a=5.74, own=(5.523 * 5.74 / 5.668, 11.13 * 5.74 / 5.668), measured=0.4, hse=None, so=0.13)}
P = PAIRS['CuGaS2']
RES = os.path.join(C.HERE, '..', 'results', 'dft_cugas2.json')
WORK = os.path.join(os.path.dirname(C.WORK), 'cugas2')


def choose(name):
    global P, RES, WORK
    P = PAIRS[name]; RES = RES.replace('cugas2', name.lower()); WORK = WORK.replace('cugas2', name.lower()); C.A_SI = P['a']


def ga(sym):
    """Element names of the pair: the second metal for iron, the substrate atoms for Ga and P."""
    return [P['metal'] if s.startswith('Fe') else {'Ga': P['sub'][0], 'P': P['sub'][1]}.get(s, s) for s in sym]


def summary(r):
    """Ev(film) - Ev(substrate) (eV) in PBE and with HSE06 on both sides, with the spin-orbit term of the substrate, against the measured value."""
    p = r['offset']['own_lattice'] - P['so']; sub = P['hse'] if P['hse'] is not None else r['sub_hse']['Ev'] - r['sub_pbe']['Ev']
    return dict(pbe=p, hse=p + r['hyb_hse']['Ev'] - r['hyb_pbe']['Ev'] - sub, measured=P['measured'], gap_pbe=r['hyb_pbe']['gap'], gap_hse=r['hyb_hse']['gap'])


def main(np_, wd):
    r = json.load(open(RES)) if os.path.exists(RES) else {'U': 0}

    def keep(k, v):
        r[k] = v; json.dump(r, open(RES, 'w'), indent=1); print(k, {a: b for a, b in v.items() if not isinstance(b, list)} if isinstance(v, dict) else v, flush=True)

    def relax(t, cell, sym, start, k, ecut):
        out = Q.run_pw(t, C.text(t, cell, sym, C.resume(t, wd, len(sym), start), k, ecut, 0, 'relax'), np_, wd)
        return Q.energy(out), np.array(Q.last_positions(out, len(sym))).tolist()

    own, so, f0 = C.own_cell(*P['own']); so = ga(so)
    if 'own_U0' not in r:
        f = relax('own', own, so, f0, (3, 3, 3), 60)[1]
        keep('own_U0', dict(C.reference('own_ref', own, so, f, (4, 4, 4), 0, np_, wd, 60), frac=f))
    t3 = np.array([.5, .5, 1.]); sym, start, _ = C.zincblende(t3, lambda p: True); sym = ga(sym); E = r.setdefault('E', {})
    for s in (0.94, 0.96, 0.98):
        if str(s) not in E:
            E[str(s)] = relax('str_%g' % s, C.A_SI * np.array([C.T1, C.T2, C.squeeze(t3, s)]), sym, start, (3, 3, 3), 90); keep('E', E)
        start = E[str(s)][1]
    if 'str' not in r:
        r['squeeze'] = C.minimum({k: v[0] for k, v in E.items()}, .92, 1.); near = min(E, key=lambda x: abs(float(x) - r['squeeze']))
        keep('str', C.reference('str_ref', C.A_SI * np.array([C.T1, C.T2, C.squeeze(t3, r['squeeze'])]), sym, E[near][1], (4, 4, 4), 0, np_, wd, 60))
    c8 = C.A_SI * np.array([C.T1, C.T2, t3]); s8, f8, _ = C.zincblende(t3, lambda p: False); s8 = ga(s8)
    for t in ('hyb_pbe', 'hyb_hse') + (('sub_pbe', 'sub_hse') if P['hse'] is None else ()):
        if t not in r:
            inp = C.text(t, *((own, so, r['own_U0']['frac']) if t[:3] == 'hyb' else (c8, s8, f8)), (2, 2, 2), 60, 0)
            if t.endswith('hse'):                               # starts from the PBE density
                a, b = (os.path.join(wd, f'tmp_{x}', f'{x}.save') for x in (t[:4] + 'pbe', t)); os.makedirs(b, exist_ok=True)
                for f in (f for f in os.listdir(a) if f.startswith('charge-density')):
                    shutil.copy(os.path.join(a, f), b)
            Q.run_pw(t, hybrid(inp, 2, 120.0) if t.endswith('hse') else inp, np_, wd)
            Ev, Ec = C.edges(t, wd); keep(t, dict(Ev=float(Ev - Q.potential_and_atoms(t, wd)[0].mean()), gap=float(Ec - Ev)))
    if 'sl' not in r:
        cell, ss, frac, plane = C.superlattice(r['squeeze']); ss = ga(ss); pos = relax('sl', cell, ss, frac, (2, 2, 1), 60)[1]
        r['GaP'] = json.load(open(C.RES))['ecut60']['GaP'] if P['hse'] is not None else C.reference('sub_ref', c8, s8, f8, (4, 4, 4), 0, np_, wd, 60); keep('sl', C.stack('sl', ss, np.array(pos), plane, wd))
    keep('offset', C.offset(r, 4, 4)); keep('summary', summary(r))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--np', type=int, default=4); ap.add_argument('--nk', type=int); ap.add_argument('--pair', choices=list(PAIRS), default='CuGaS2')
    a = ap.parse_args(); Q.NK = a.nk; choose(a.pair); os.makedirs(WORK, exist_ok=True); main(a.np, WORK)
