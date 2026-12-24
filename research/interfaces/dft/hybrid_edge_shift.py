"""Hybrid-functional (HSE06) correction of the bulk band edges, for materials where G0W0@PBE is not meaningful because PBE
closes the gap (InAs, Ge), with Si computed the same way as the common reference.

Basic idea. The slab calculation (qe_slab_ip.py) places the PBE valence-band top on the vacuum scale through the average
electrostatic potential Vbar of the bulk: Ev_vac = [Ev - Vbar]_bulk + (Vbar - Vvac)_slab. A better functional changes the
first term much more than the second (the charge density, hence the potential lineup, barely changes), so the correction is
a bulk quantity:
    dEv = [Ev - Vbar]_HSE - [Ev - Vbar]_PBE      (same structure, same pseudopotentials, scalar-relativistic)
and likewise dEc. Offsets between two materials then use dEv(X) - dEv(Si), both from HSE (Alkauskas, Broqvist & Pasquarello,
PRL 101, 046405 (2008) use the same alignment). HSE06 gives InAs a gap of ~0.4 eV (exp 0.415) where PBE gives none, so for
InAs it is a usable starting point; GW@HSE would be the next step.

Vbar is the cell average of V_bare + V_Hartree (pp.x plot_num=11), the same definition as in qe_slab_ip.py.
Writes <work>/<mat>/hse_edges.json and merges it into results/dft_hse_edges.json.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qe_slab_ip as Q                                          # noqa: E402

RESULTS = os.path.join(os.path.dirname(HERE), 'results', 'dft_hse_edges.json')
ECUT_HSE = 60.0          # Ry: edge shifts are differences between two functionals at the same cutoff
# near-zero-gap materials (PBE inverts InAs, closes Ge): with fixed occupations the s- and p-like states at Gamma swap
# occupation from one EXX cycle to the next and the SCF stalls (InAs, 80 Ry, k4/q2: dE stuck at 2e-5 Ry for 200 steps).
# A small Marzari-Vanderbilt smearing (2 mRy = 27 meV) and gentler mixing remove the sloshing; both functionals use it.
SMEAR = {'InAs', 'Ge'}
SMEAR_OCC = "occupations='smearing', smearing='mv', degauss=0.002"


def hybrid(text, nq, ecutfock):
    """Turn a PBE pw.x input into an HSE06 one (ACE, Gygi-Baldereschi divergence treatment)."""
    exx = (f", input_dft='hse', nqx1={nq}, nqx2={nq}, nqx3={nq}, ecutfock={ecutfock}, "
           "exxdiv_treatment='gygi-baldereschi', x_gamma_extrapolation=.true.")
    text, n = re.subn(r"(&system\n[^/]*?)(\n/)", lambda m: m.group(1) + exx + m.group(2), text, count=1)
    assert n == 1
    # start from the converged PBE density (copied in by main): a cold start of the inner SCF of semimetallic PBE-InAs did not
    # converge in 100 steps at 80 Ry
    text, n = re.subn(r"(&electrons\n[^/]*?)(\n/)", lambda m: m.group(1) + ", startingpot='file', electron_maxstep=200"
                      + m.group(2), text, count=1)
    assert n == 1
    return text


def converged(wd, tag):
    """pw.x exits normally even when an SCF (or the EXX outer loop) did not converge: check the output, and on failure remove
    the cache marker so a rerun recomputes instead of reusing a bad result."""
    out = open(os.path.join(wd, f'{tag}.out')).read()
    if 'convergence NOT achieved' in out or 'convergence has been achieved' not in out:
        for f in (f'{tag}.done', f'pp_{tag}.done'):
            if os.path.exists(os.path.join(wd, f)):
                os.remove(os.path.join(wd, f))
        raise RuntimeError(f'{wd}/{tag}: SCF not converged')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mat', required=True)
    ap.add_argument('--k', type=int, default=6, help='Gamma-centred k grid (must be a multiple of --nq)')
    ap.add_argument('--nq', type=int, default=3, help='q grid of the Fock operator')
    ap.add_argument('--ecutfock', type=float, default=120.0)
    ap.add_argument('--ecut', type=float, default=ECUT_HSE)
    ap.add_argument('--np', type=int, default=2)
    ap.add_argument('--work', default=os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'hse'))
    ap.add_argument('--results', default=RESULTS)
    ap.add_argument('--smear', action=argparse.BooleanOptionalAction, default=None,
                    help='small MV smearing (default: on for the PBE-gapless InAs, Ge)')
    ap.add_argument('--sr', action='store_true',
                    help='scalar-relativistic PseudoDojo set ($IFX_PSEUDO_SR, default $DMT_WORK/interfaces/pseudo, files <El>.upf, '
                         'the set qe_offset.py uses) instead of the FR set; needed for Ga, Zn, Cd, Hg. Use a separate --results file')
    a = ap.parse_args()
    if a.sr:
        os.environ['IFX_PSEUDO_FR'] = os.environ.get('IFX_PSEUDO_SR', os.path.join(
            os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'pseudo'))
        for el in ('Si', 'Ge', 'Al', 'Ga', 'In', 'As', 'Zn', 'Cd', 'Hg', 'Te', 'Sr', 'Sb', 'Pt', 'S', 'Fe', 'Mg', 'Cr', 'Mo', 'P'):
            Q.PSEUDO[el] = el
        for el, name in list(Q.PSEUDO.items()):          # any other FR name (Se-d_r, Bi-d_r, ...) whose SR file exists
            if name.endswith('_r') and os.path.exists(os.path.join(os.environ['IFX_PSEUDO_FR'], el + '.upf')):
                Q.PSEUDO[el] = el
    assert a.k % a.nq == 0, 'k grid must be a multiple of the q grid'
    mat = a.mat
    Q.ensure_mat(mat)
    Q.ECUT = a.ecut
    wd = os.path.join(a.work, mat, f'k{a.k}_q{a.nq}'); os.makedirs(wd, exist_ok=True)
    B = Q.bulk_cell(mat)
    kk = (a.k,) * 3
    res = dict(mat=mat, k=a.k, nq=a.nq, ecut_Ry=a.ecut, ecutfock_Ry=a.ecutfock, functional='HSE06 vs PBE, scalar-relativistic')
    smear = mat in SMEAR if a.smear is None else a.smear
    res['occupations'] = SMEAR_OCC if smear else 'fixed'
    res['pseudo'] = 'PseudoDojo SR (ONCV)' if a.sr else 'PseudoDojo FR (ONCV), run scalar-relativistic'
    for tag in ('pbe', 'hse'):
        t = Q.pw_text(tag, B, kk)
        if smear:
            assert "occupations='fixed'" in t
            t = t.replace("occupations='fixed'", SMEAR_OCC).replace('mixing_beta=0.3', 'mixing_beta=0.1')
        if tag == 'hse':
            t = hybrid(t, a.nq, a.ecutfock)
            dst = os.path.join(wd, 'tmp_hse', 'hse.save')
            if not os.path.exists(os.path.join(wd, 'hse.done')):
                os.makedirs(dst, exist_ok=True)
                for f in os.listdir(os.path.join(wd, 'tmp_pbe', 'pbe.save')):
                    if f.startswith('charge-density'):
                        shutil.copy(os.path.join(wd, 'tmp_pbe', 'pbe.save', f), dst)
        Q.run(tag, t, a.np, wd)
        converged(wd, tag)
        v, _ = Q.potential(wd, tag)
        vb, cb = Q.edges(wd, tag, False)
        res[f'{tag}_Ev_minus_Vbar'] = float(vb - v.mean())
        res[f'{tag}_Ec_minus_Vbar'] = float(cb - v.mean())
        res[f'{tag}_gap'] = float(cb - vb)                     # on the k grid (indirect gaps: grid estimate)
    for tag in ('pbe', 'hse'):
        Q.clean(wd, tag)
    res['dEv'] = res['hse_Ev_minus_Vbar'] - res['pbe_Ev_minus_Vbar']
    res['dEc'] = res['hse_Ec_minus_Vbar'] - res['pbe_Ec_minus_Vbar']
    json.dump(res, open(os.path.join(wd, 'hse_edges.json'), 'w'), indent=1)
    allr = json.load(open(a.results)) if os.path.exists(a.results) else {}
    allr[mat] = res
    os.makedirs(os.path.dirname(os.path.abspath(a.results)), exist_ok=True)
    json.dump(allr, open(a.results, 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
