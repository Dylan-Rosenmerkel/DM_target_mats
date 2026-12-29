"""Does a contact hold bound states that would trap holes? Top filled and lowest empty states at Gamma of a finished relaxed stack:
their energy against silicon's bulk valence band, and where along z they live.

A thin silicon layer pushes its own hole states below the bulk valence band, so a filled state ABOVE Ev(Si) that sits on the contact planes is a bound
interface state: a hole arriving from the film can fall into it. Non-self-consistent run in the stored density, wavefunctions read directly, then deleted.

    python interface_states.py --run mixed001/GaP_III --np 4         -> results/interface_states.json, <run>/states.npz
    python interface_states.py --run mixed001/GaP_III --thick 8 --np 4

The silicon layer is only 1.2 nm thick, so the levels of its two contacts couple: the top filled state is their in-phase combination and lies HIGHER than the
level of a single contact. --thick 8 puts 8 more bulk planes into the middle of the silicon (relaxed contacts kept, one SCF) to separate the two.
"""
import argparse
import json
import os
import shutil

import numpy as np
from scipy.io import FortranFile

import strain_refs as S

M, C, Q = S.M, S.C, S.Q
RES = os.path.join(M.HERE, '..', 'results', 'interface_states.json')


def planar(path, n=600):
    """|psi|^2 along z (sum = 1) for every band of a QE wavefunction file at one k-point, norm-conserving pseudopotentials."""
    f = FortranFile(path); f.read_record('u1'); ngw, igwx, npol, nbnd = f.read_ints('i4'); f.read_record('f8'); g = f.read_ints('i4').reshape(-1, 3)
    _, col = np.unique(g[:, 0] * 100000 + g[:, 1], return_inverse=True); out = []
    for _ in range(nbnd):
        c = f.read_record('c16').reshape(npol, -1); r = np.zeros(n)
        for s in range(npol):
            a = np.zeros((col.max() + 1, n), complex); np.add.at(a, (col.ravel(), g[:, 2] % n), c[s]); r += (np.abs(np.fft.ifft(a, axis=1))**2).sum(0)
        out.append(r / r.sum())
    return np.array(out)


def thicker(zp, H, sym, frac, na, k):
    """k (a multiple of 4) bulk planes inserted behind the middle silicon plane; the contacts keep their relaxed positions."""
    assert k % 4 == 0
    d, m = S.middle(zp, 0, na), (na - 1) // 2; Hn = H + k * d; i = C.PER * (m + 1)
    up = lambda q, s: [(x, y, (z * H + s) / Hn) for x, y, z in q]                                             # noqa: E731
    new = [(x, y, (zp[m] + (j + 1) * d) / Hn) for j in range(k) for x, y in C.SITES[(m + 1 + j) % 4]]
    frac = up(frac[:i], 0) + new + up(frac[i:], k * d)
    return np.array([p[2] for p in frac]).reshape(-1, C.PER).mean(1) * Hn, Hn, sym[:i] + ['Si'] * (C.PER * k) + sym[i:], frac


def main(run, np_, extra=2, thick=0):
    if run.endswith('_2x1'):
        C.use_2x1()
    if run.endswith('_3x1'):
        C.use_3x1()
    kind, tag = run.split('/'); wd = os.path.join(S.W, kind, tag); r = json.load(open(S.RES(kind)))[tag]
    zp, H = S.spacings(wd); na = (9 if kind == 'mixed001' else {'Si_AlP1_pn': 11}.get(tag, 9)); txt = open(os.path.join(wd, 'relax.in')).read()
    sym = [q.split()[0] for q in txt.split('ATOMIC_POSITIONS')[1].split('\n')[1:1 + C.PER * len(zp)]]; frac = Q.last_positions(open(os.path.join(wd, 'relax.out')).read(), len(sym))
    ec = M.ECUT if kind == 'mixed001' else C.ecut(sym)
    if thick:
        zp, H, sym, frac = thicker(zp, H, sym, frac, na, thick); na += thick; wd += '_si%d' % na; run += '_si%d' % na; os.makedirs(wd, exist_ok=True)
        C.pw('relax', 'relax', wd, np_, C.lattice(H), sym, frac, C.KRELAX, ec)
    nocc = sum(C.ZV[s] for s in sym) // 2; sv = os.path.join(wd, 'tmp_loc', 'loc.save')
    if not os.path.exists(os.path.join(wd, 'states.npz')):
        os.makedirs(sv, exist_ok=True); [shutil.copy(os.path.join(wd, 'tmp_relax', 'relax.save', f), sv) for f in ('charge-density.dat', 'data-file-schema.xml')]
        t = Q.pw_input('loc', C.lattice(H), sym, frac, (1, 1, 1), ec, calc='nscf', extra_sys=', nbnd=%d' % (nocc + extra))
        open(os.path.join(wd, 'loc.in'), 'w').write(t); qe, mpi, _ = Q.env()
        if os.system(f'cd {wd} && {mpi} -np {np_} {qe}/pw.x -nk 1 -in loc.in > loc.out 2>&1'):
            raise SystemExit('pw.x failed, see %s/loc.out' % wd)
        import xml.etree.ElementTree as ET
        e = np.array(ET.parse(os.path.join(sv, 'data-file-schema.xml')).getroot().find('.//ks_energies/eigenvalues').text.split(), float) * 2 * Q.RY
        np.savez(os.path.join(wd, 'states.npz'), e=e, rho=planar(os.path.join(sv, 'wfc1.dat'))[-extra - 8:], zp=zp, H=H, nocc=nocc); shutil.rmtree(os.path.join(wd, 'tmp_loc'))
    q = np.load(os.path.join(wd, 'states.npz')); rho = q['rho']; n = rho.shape[1]; z = np.arange(n) * H / n
    V, L = Q.potential_cube('relax', wd); v = V.mean(axis=(0, 1)); X = r['X']
    dx = json.load(open(os.path.join(S.W, 'contact001', X, 'bulk.json')))['c'] / 4 if kind == 'mixed001' else C.D[X]
    vm = Q.macro_average(v, H, [M.D_SI, 2 * dx if kind == 'mixed001' else dx]); zv = np.arange(len(vm)) * H / len(vm)
    ev = float(vm[np.abs(zv - 0.5 * (zp[0] + zp[na - 1])) < 1.4].mean()) + S.bulk_ev('Si', S.middle(zp, 0, na), ec, np_)
    a = [0.5 * (zp[na - 1] + zp[na]), 0.5 * (zp[na + 1] + zp[na + 2])]                                      # the two contact planes
    b = [0.5 * (zp[-3] + zp[-2]), 0.5 * (zp[-1] + H)] if kind == 'mixed001' else [0.5 * (zp[-4] + zp[-3]), 0.5 * (zp[-2] + zp[-1])]
    con = ((z > a[0]) & (z < a[1])) | ((z > b[0]) & (z < b[1])); si = (z < a[0]) | (z >= b[1]); rows = []
    for i in range(len(rho)):
        k = i - len(rho) + int(q['nocc']) + extra                                                          # band index from 0
        rows.append(dict(filled=bool(k < q['nocc']), E=float(q['e'][k] - ev), silicon=float(rho[i][si].sum()), contact=float(rho[i][con].sum()), film=float(rho[i][~si & ~con].sum())))
    share = float(con.mean()); d = json.load(open(RES)) if os.path.exists(RES) else {}
    d[run] = dict(states=rows, contact_share_of_cell=share); json.dump(d, open(RES, 'w'), indent=1)
    print('%s: contact planes are %.0f %% of the cell' % (run, 100 * share))
    for q in rows:
        print('  %s E - Ev(Si) %+.3f eV   silicon %.2f  contact %.2f  film %.2f' % ('filled' if q['filled'] else 'empty ', q['E'], q['silicon'], q['contact'], q['film']))


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--run', required=True); q.add_argument('--np', type=int, default=4)
    q.add_argument('--thick', type=int, default=0, help='extra silicon planes, a multiple of 4'); a = q.parse_args(); main(a.run, a.np, thick=a.thick)
