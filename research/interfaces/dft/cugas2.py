"""Test of the functional: valence-band offset of CuGaS2, a sister of CuFeS2 without iron, for which a photoemission value exists.

Measured: Ev(GaAs) - Ev(CuGaS2) about 1.1 eV on GaAs(001) (JJAP 40, L428, 2001). With Ev(GaAs) - Ev(GaP) = 0.47 eV (Vurgaftman et al., JAP 89, 5815, 2001) that is
Ev(CuGaS2) - Ev(GaP) = -0.63 eV. Calculated here as for CuFeS2 (cufes2.py, stages str, sl, hyb): PBE stack along [110], then the HSE06 shift of both bulk valence tops.
If HSE06 meets the measured value, the copper-sulfur valence top is described and the HSE06 position of CuFeS2 (-0.24 eV against PBE+U) is the one to use;
if PBE meets it, the PBE+U position is. The test says nothing about the iron states.

    python cugas2.py --np 4 --nk 4      -> ../results/dft_cugas2.json
"""
import argparse
import json
import os
import shutil

import numpy as np

import cufes2 as C
from cufes2 import Q, hybrid

RES = os.path.join(C.HERE, '..', 'results', 'dft_cugas2.json')
WORK = os.path.join(os.path.dirname(C.WORK), 'cugas2')
A_OWN, C_OWN = 5.351 * C.SCALE, 10.478 * C.SCALE               # measured cell in the PBE silicon frame; the sulfur position is relaxed
MEASURED, GAP_HSE = -1.1 + 0.47, -0.452                        # GAP_HSE: HSE06 - PBE of Ev(GaP) (dft_hse_edges_sr.json, same definition)


def ga(sym):
    return ['Ga' if s.startswith('Fe') else s for s in sym]


def summary(r):
    """Ev(CuGaS2) - Ev(GaP) (eV) in PBE and with HSE06 on both sides, against the measured value."""
    p = r['offset']['own_lattice']; h = p + r['hyb_hse']['Ev'] - r['hyb_pbe']['Ev'] - GAP_HSE
    return dict(pbe=p, hse=h, measured=MEASURED, gap_pbe=r['hyb_pbe']['gap'], gap_hse=r['hyb_hse']['gap'])


def main(np_, wd):
    r = json.load(open(RES)) if os.path.exists(RES) else {'U': 0}

    def keep(k, v):
        r[k] = v; json.dump(r, open(RES, 'w'), indent=1); print(k, {a: b for a, b in v.items() if not isinstance(b, list)} if isinstance(v, dict) else v, flush=True)

    def relax(t, cell, sym, start, k, ecut):
        out = Q.run_pw(t, C.text(t, cell, sym, C.resume(t, wd, len(sym), start), k, ecut, 0, 'relax'), np_, wd)
        return Q.energy(out), np.array(Q.last_positions(out, len(sym))).tolist()

    own, so, f0 = C.own_cell(A_OWN, C_OWN); so = ga(so)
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
    for t in ('hyb_pbe', 'hyb_hse'):
        if t not in r:
            inp = C.text(t, own, so, r['own_U0']['frac'], (2, 2, 2), 60, 0)
            if t == 'hyb_hse':                                  # starts from the PBE density
                a, b = (os.path.join(wd, f'tmp_{x}', f'{x}.save') for x in ('hyb_pbe', t)); os.makedirs(b, exist_ok=True)
                for f in (f for f in os.listdir(a) if f.startswith('charge-density')):
                    shutil.copy(os.path.join(a, f), b)
            Q.run_pw(t, hybrid(inp, 2, 120.0) if t == 'hyb_hse' else inp, np_, wd)
            Ev, Ec = C.edges(t, wd); keep(t, dict(Ev=float(Ev - Q.potential_and_atoms(t, wd)[0].mean()), gap=float(Ec - Ev)))
    if 'sl' not in r:
        cell, ss, frac, plane = C.superlattice(r['squeeze']); ss = ga(ss); pos = relax('sl', cell, ss, frac, (2, 2, 1), 60)[1]
        r['GaP'] = json.load(open(C.RES))['ecut60']['GaP']; keep('sl', C.stack('sl', ss, np.array(pos), plane, wd))
    keep('offset', C.offset(r, 4, 4)); keep('summary', summary(r))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--np', type=int, default=4); ap.add_argument('--nk', type=int)
    a = ap.parse_args(); Q.NK = a.nk; os.makedirs(WORK, exist_ok=True); main(a.np, WORK)
