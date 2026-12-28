"""Does the filled contact level keep its height when the functional is better than PBE?

PBE makes gaps too small, and it may place a localized state wrongly against silicon's valence band. Here one relaxed stack (atoms fixed) is solved twice on the
same k mesh, with PBE and with the hybrid HSE06, and the states at Gamma are compared. Two references:
  silicon states   the filled states of the same stack that live mostly in silicon (they follow silicon's valence band; the k and q mesh errors cancel)
  bulk             mean potential in the middle of the silicon layer plus bulk Ev - Vbar, with the bulk HSE shift from results/dft_hse_edges_sr.json

    python contact_hse.py --run mixed001/InP_GaP_III_onGaP_half --np 4        -> results/contact_hse.json
    python contact_hse.py --film InAs --wet GaP --start GaP --half --np 4
    python contact_hse.py --film InAs --wet GaP --start GaP --ns 2 --nb 13 --pbe-only --np 4      (spacer of two gallium planes, PBE levels only)
The second form first relaxes a stack whose film has no PBE gap (InAs squeezed onto silicon) with a small smearing; HSE06 then opens the gap, so the level and the
film's conduction band can be compared directly. No line-up is derived from it.
"""
import argparse
import json
import os
import re
import shutil
import xml.etree.ElementTree as ET

import numpy as np

import hybrid_edge_shift as HY
import interface_states as I

S, M, C, Q = I.S, I.M, I.C, I.Q
RES = os.path.join(M.HERE, '..', 'results', 'contact_hse.json')
HSE = os.path.join(M.HERE, '..', 'results', 'dft_hse_edges_sr.json')
EXTRA, KEEP = 6, 18                       # empty bands; states kept for the comparison (the top ones)


def stack(run):
    """Relaxed geometry of a finished mixed001 run (also a *_si17 one): symbols, positions, plane heights, length, silicon planes, cutoff."""
    wd = os.path.join(S.W, run); txt = open(os.path.join(wd, 'relax.in')).read(); m = re.search(r'_si(\d+)$', run)
    pos = [q.split() for q in re.split(r'ATOMIC_POSITIONS[^\n]*\n', txt)[1].split('K_POINTS')[0].strip().split('\n')]; sym = [q[0] for q in pos]
    frac = [tuple(float(x) for x in q[1:4]) for q in pos] if m else Q.last_positions(open(os.path.join(wd, 'relax.out')).read(), len(sym))
    H = float(re.split(r'CELL_PARAMETERS[^\n]*\n', txt)[1].split('\n')[2].split()[2])
    return sym, frac, np.array([p[2] for p in frac]).reshape(-1, 2).mean(1) * H, H, int(m.group(1)) if m else 9, M.ECUT


def inputs(sym, frac, H, ec, nocc, ecutfock=80, nq=2, smear=False):
    """PBE and HSE inputs on the same Gamma-centred 2 x 2 x 1 mesh; the hybrid starts from the PBE density."""
    t = lambda tag: Q.pw_input(tag, C.lattice(H), sym, frac, (2, 2, 1), ec, extra_ctrl=", disk_io='low'", extra_sys=', nbnd=%d' % (nocc + EXTRA) + (', ' + HY.SMEAR_OCC) * smear)   # noqa: E731
    h = HY.hybrid(t('hse'), nq, ecutfock).replace('nqx3=%d' % nq, 'nqx3=1').replace('conv_thr=1d-9', 'conv_thr=5d-7')          # the outer loop stops at an exchange error of this size: ~1 meV
    return dict(pbe=t('pbe'), hse=h.replace('x_gamma_extrapolation=.true.', 'x_gamma_extrapolation=.false.'))      # one q point along z: no extrapolation


def solve(tag, text, wd, np_):
    """One SCF; eigenvalues at Gamma and where the states live, wavefunctions deleted afterwards."""
    f = os.path.join(wd, tag + '.npz')
    if not os.path.exists(f):
        open(os.path.join(wd, tag + '.in'), 'w').write(text); qe, mpi, _ = Q.env(); sv = os.path.join(wd, 'tmp_' + tag, tag + '.save')
        rc = os.system(f'cd {wd} && {mpi} -np {np_} {qe}/pw.x -nk 1 -in {tag}.in > {tag}.out 2>&1'); out = open(os.path.join(wd, tag + '.out')).read()
        if rc or 'convergence NOT achieved' in out or 'convergence has been achieved' not in out or (tag == 'hse' and 'EXX self-consistency reached' not in out):
            raise SystemExit('pw.x failed or not converged, see %s/%s.out' % (wd, tag))
        e = np.array(ET.parse(os.path.join(sv, 'data-file-schema.xml')).getroot().find('.//ks_energies/eigenvalues').text.split(), float) * 2 * Q.RY
        np.savez(f, e=e, rho=I.planar(os.path.join(sv, 'wfc1.dat')))
        [os.remove(os.path.join(p, x)) for p, _, fs in os.walk(os.path.join(wd, 'tmp_' + tag)) for x in fs if 'wfc' in x]
    q = np.load(f); return q['e'], q['rho']


def pair(rp, rh):
    """For every PBE state the hybrid state with the most similar density profile (one to one)."""
    from scipy.optimize import linear_sum_assignment
    d = np.array([[np.abs(a - b).sum() for b in rh] for a in rp]) + 0.02 * np.abs(np.subtract.outer(np.arange(len(rp)), np.arange(len(rh))))
    return linear_sum_assignment(d)[1]


def compare(ep, eh, w_si, nocc, lo):
    """Shift PBE -> HSE of the top filled pair against the silicon-like filled states (> 60 % silicon, the two highest below the pair)."""
    si = [i for i in range(nocc - 3, lo - 1, -1) if w_si[i - lo] > 0.6][:2]; top = [nocc - 2, nocc - 1]
    a, b = np.mean([ep[i] for i in top]) - np.mean([ep[i] for i in si]), np.mean([eh[i] for i in top]) - np.mean([eh[i] for i in si])
    return dict(silicon_states=si, above_silicon_pbe=float(a), above_silicon_hse=float(b), shift=float(b - a))


def relax_film(X, wet, start, half, np_, ns=1, nb=9):
    """Relaxed stack of a film without a PBE gap; returns the run name."""
    tag = '_'.join([X] + [wet] * bool(wet) + ['III'] + ['on' + str(start) + str(ns) * (ns > 1)] * bool(start) + ['half'] * half); wd = os.path.join(S.W, 'hse_films', tag); os.makedirs(wd, exist_ok=True)
    if not (os.path.exists(os.path.join(wd, 'relax.done')) and os.path.exists(os.path.join(wd, 'relax.cube'))):
        C.SMEAR = M.SMEAR; c, sym, frac = M.cell(X, 'III', M.K.bulk(X, np_, gapless=True)['c'], 9, nb, wet, False, start, half, ns)
        C.slab(tag, wd, c, sym, frac, M.ECUT, sum(C.ZV[x] for x in sym) // 2, np_); C.SMEAR = ''
    return 'hse_films/' + tag


def main(run, np_, ecutfock, smear=False, ns=1, pbe_only=False):
    """ns: cation planes of the spacer, left out of the film share. pbe_only: levels with PBE (HSE06 moved them by +0.03 eV in both stacks tried, 2026-12-25)."""
    sym, frac, zp, H, na, ec = stack(run); nocc = sum(C.ZV[s] for s in sym) // 2
    wd = os.path.join(S.W, 'contact_hse', run.split('/')[1]); os.makedirs(wd, exist_ok=True); t = inputs(sym, frac, H, ec, nocc, ecutfock, smear=smear); r = {}; tags = ('pbe',) if pbe_only else ('pbe', 'hse')
    for tag in tags:
        if tag == 'hse' and not os.path.exists(os.path.join(wd, 'hse.npz')):
            d = os.path.join(wd, 'tmp_hse', 'hse.save'); os.makedirs(d, exist_ok=True); shutil.copy(os.path.join(wd, 'tmp_pbe', 'pbe.save', 'charge-density.dat'), d)
        e, rho = solve(tag, t[tag], wd, np_); V, _ = Q.potential_cube(tag, wd); v = V.mean(axis=(0, 1)); r[tag] = (e, rho, v)
    lo = nocc + EXTRA - KEEP; n = r['pbe'][1].shape[1]; z = np.arange(n) * H / n; a, b = 0.5 * (zp[na - 1] + zp[na]), 0.5 * (zp[-1] + H); si = (z < a) | (z >= b)
    r.setdefault('hse', r['pbe']); p = pair(r['pbe'][1][lo:], r['hse'][1][lo:]); eh = r['hse'][0].copy(); eh[lo:] = r['hse'][0][lo:][p]; w = r['pbe'][1][lo:][:, si].sum(1)
    k = 2 * (ns - 1); f = (z >= 0.5 * (zp[na + 1 + k] + zp[na + 2 + k])) & (z < 0.5 * (zp[-3 - k] + zp[-2 - k])); wh = r['hse'][1][lo:][p]                     # inner film planes, without the two contacts
    out = compare(r['pbe'][0], eh, w, nocc, lo); hs = json.load(open(HSE))['Si']['dEv']; dx = M.D_SI
    for tag in tags:                                                                                 # bulk reference
        vm = Q.macro_average(r[tag][2], H, [M.D_SI]); zv = np.arange(len(vm)) * H / len(vm); mid = 0.5 * (zp[0] + zp[na - 1])
        ev = float(vm[np.abs(zv - mid) < dx].mean()) + S.bulk_ev('Si', S.middle(zp, 0, na), ec, np_) + (hs if tag == 'hse' else 0)
        e = r[tag][0] if tag == 'pbe' else eh; out['level_' + tag] = [float(e[i] - ev) for i in (nocc - 2, nocc - 1)]; out['empty_' + tag] = float(e[nocc] - ev)
        out['gap_gamma_' + tag] = float(r[tag][0][nocc] - r[tag][0][nocc - 1])
    out['states'] = [dict(pbe=float(r['pbe'][0][lo + i] - r['pbe'][0][nocc - 1]), hse=float(eh[lo + i] - eh[nocc - 1]), silicon=float(w[i]), silicon_hse=float(wh[i][si].sum()), film_hse=float(wh[i][f].sum())) for i in range(KEEP)]
    if pbe_only:
        out = {k: v for k, v in out.items() if 'hse' not in k and k != 'shift'}; out['states'] = [dict(pbe=q['pbe'], silicon=q['silicon'], film=q['film_hse']) for q in out['states']]
    d = json.load(open(RES)) if os.path.exists(RES) else {}; d[run] = out; json.dump(d, open(RES, 'w'), indent=1)
    [shutil.rmtree(os.path.join(wd, x)) for x in ('tmp_pbe', 'tmp_hse') if os.path.isdir(os.path.join(wd, x))]
    if pbe_only:
        return print('%s: level against bulk Ev(Si), PBE %+.3f eV; next empty state %+.3f eV' % (run, np.mean(out['level_pbe']), out['empty_pbe']))
    print('%s: level above the silicon states PBE %.3f, HSE %.3f, shift %+.3f eV; against bulk Ev(Si) PBE %+.3f, HSE %+.3f' % (
        run, out['above_silicon_pbe'], out['above_silicon_hse'], out['shift'], np.mean(out['level_pbe']), np.mean(out['level_hse'])))


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--run'); q.add_argument('--film'); q.add_argument('--wet'); q.add_argument('--start'); q.add_argument('--half', action='store_true'); q.add_argument('--np', type=int, default=4); q.add_argument('--ecutfock', type=float, default=80)
    q.add_argument('--ns', type=int, default=1, help='cation planes of the --start material'); q.add_argument('--nb', type=int, default=9, help='film planes'); q.add_argument('--pbe-only', action='store_true')
    a = q.parse_args(); main(relax_film(a.film, a.wet, a.start, a.half, a.np, a.ns, a.nb) if a.film else a.run, a.np, a.ecutfock, bool(a.film), a.ns, a.pbe_only)
