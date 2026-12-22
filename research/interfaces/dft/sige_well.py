"""Hole barrier of thin SiGe layers inside Si(001): the threshold of a SiGe/Si internal-photoemission absorber.

A few monolayers (ML) of Ge or SiGe, strained to Si(001), hold holes: the valence band of Ge lies above that of Si. Exciting a hole
out of the layer costs phi, and the hole is then in silicon's own valence band. phi is set by Ge content and thickness, and it sets
both the DM threshold and the operating temperature (research/interfaces/scripts/effective_qe.py).

    phi = E_well(top hole state at Gamma) - Ev(Si spacer),     Ev(Si spacer) = Vmacro(middle of the spacer) + [Ev - Vbar](bulk Si)

PBE, scalar-relativistic, 1x1 (001) cell (one atom per ML, so an alloy layer is an ordered sequence of Si and Ge planes), a_par =
a(Si). Spin-orbit is added afterwards: a strained layer's top state is heavy-hole-like and rises by Dso/3 of the atoms it sits on,
+0.10 eV x (Ge weight) + 0.015 x (Si weight), against +0.015 in the spacer; the Ge weight is the share of the state's charge within
half a layer of the Ge planes (pp.x plot_num 7). Doping lowers phi further (hole Fermi energy); that is not included.

    python sige_well.py --well Ge4 --np 4          names: Ge<n> = n pure Ge ML; S<n> = n ML alternating Ge/Si (50 %)
    python sige_well.py --summary
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'src'))
import qe_offset as Q                                        # noqa: E402
from dmtargets import paths                                  # noqa: E402

RES = os.path.join(HERE, '..', 'results', 'sige_well.json')
A_SI, ECUT, SPACER = 5.469, 60, 24                           # A (PBE), Ry, Si ML between wells
D_SI, D_GE = A_SI / 4, 1.480                                 # layer spacings: Si-Si; Ge-Ge strained to Si (start value, relaxed)
DSO = dict(Si=0.044, Ge=0.296)
ZVAL = dict(Si=4, Ge=14)                                    # the Ge pseudopotential keeps the 3d electrons


def layers(well):
    n = int(''.join(c for c in well if c.isdigit()))
    w = ['Ge'] * n if well.startswith('Ge') else ['Ge' if i % 2 == 0 else 'Si' for i in range(n)]
    pad = (-(len(w) + SPACER)) % 4                           # the stacking repeats every 4 ML
    return w + ['Si'] * (SPACER + pad), n


def cell(well):
    sp, n = layers(well)
    d = [D_GE if a == b == 'Ge' else D_SI if a == b == 'Si' else 0.5 * (D_GE + D_SI) for a, b in zip(sp, sp[1:] + sp[:1])]
    z, H = np.concatenate([[0], np.cumsum(d)[:-1]]), float(np.sum(d))
    ap = A_SI / np.sqrt(2)
    return [[ap, 0, 0], [0, ap, 0], [0, 0, H]], sp, [(*Q.TET[i % 4], z[i] / H) for i in range(len(sp))], n


def run(well, np_):
    wd = os.path.join(str(paths.WORK), 'interfaces', 'sige_well', well); os.makedirs(wd, exist_ok=True)
    c, sym, frac, n = cell(well)
    nocc = sum(ZVAL[x] for x in sym) // 2
    out = os.path.join(wd, 'relax.out')
    if not os.path.exists(os.path.join(wd, 'relax.done')) and os.path.exists(out):       # container reset: go on from the last step
        p = Q.last_positions(open(out).read(), len(sym))
        if p is not None:
            frac = p
    Q.FTHR = '1d-3'
    Q.run_pw('relax', Q.pw_input('relax', c, sym, frac, (6, 6, 1), ECUT, calc='relax', ions=True), np_, wd)
    frac = Q.last_positions(open(out).read(), len(sym))
    c2, s2, f2 = Q.tet_cell('Si', A_SI, A_SI)
    Q.run_pw('si', Q.pw_input('si', c2, s2, f2, (8, 8, 6), ECUT, extra_sys=', nbnd=12'), np_, wd)
    ev_si = Q.vbm(wd, 'si', 8) - float(Q.potential_cube('si', wd)[0].mean())
    Q.run_pw('scf', Q.pw_input('scf', c, sym, frac, (8, 8, 1), ECUT, extra_sys=', nbnd=%d' % (nocc + 6)), np_, wd)
    import xml.etree.ElementTree as ET
    x = ET.parse(os.path.join(wd, 'tmp_scf', 'scf.save', 'data-file-schema.xml')).getroot()
    ks = [k for k in x.iter('ks_energies') if np.allclose(np.array(k.find('k_point').text.split(), float), 0, atol=1e-8)][0]
    top = np.array(ks.find('eigenvalues').text.split(), float)[nocc - 6:nocc] * 2 * Q.RY
    vb, cb = Q.edges(wd, 'scf', nocc)                         # PBE gap of the stack; <= 0 means the fixed occupations are not valid
    pot, L = Q.potential_cube('scf', wd)
    v = pot.mean(axis=(0, 1)); vm = Q.macro_average(v, L[2], [A_SI / 4, A_SI / 4])
    z = np.arange(len(vm)) * L[2] / len(vm)
    zf = np.array([p[2] for p in frac]) * L[2]
    mid = 0.5 * (zf[n - 1] + zf[0] + L[2])                    # middle of the Si spacer
    k = np.abs(z - mid) < 1.5 * A_SI / 4
    Ev = float(vm[k].mean()) + ev_si
    # charge of the top state: rerun at Gamma only for its wave function (run_pw deletes wavefunctions)
    wts = None
    try:
        g = Q.pw_input('gam', c, sym, frac, (1, 1, 1), ECUT, calc='nscf', extra_sys=', nbnd=%d' % (nocc + 2))
        wts = ge_weight(wd, g, nocc, sym, zf, L[2], np_)
    except Exception as e:                                   # noqa: BLE001
        print('Ge weight failed:', e)
    r = dict(well=well, nGe=sym[:n].count('Ge'), n_ML=n, nat=len(sym), thickness_A=float(zf[n - 1] - zf[0]), phi_SR=float(top[-1] - Ev),
             levels_SR=[float(t - Ev) for t in top], spacer_flatness=float(np.ptp(vm[k])), stack_gap=float(cb - vb), Ge_weight=wts)
    if wts is not None:
        r['phi_SO'] = r['phi_SR'] + (wts * DSO['Ge'] + (1 - wts) * DSO['Si'] - DSO['Si']) / 3
    a = json.load(open(RES)) if os.path.exists(RES) else {}
    a[well] = r; json.dump(a, open(RES, 'w'), indent=1)
    print(r)


M_HH = 0.277                                                      # heavy hole of Si along [001], 1/(gamma1 - 2 gamma2)


def isolated(phi, nat):
    """Barrier of one well far from its periodic copies (eV). Heavy hole, thin well (delta potential), period L: k tanh(k L/2) = k0."""
    k = np.sqrt(M_HH * phi / 3.80998)                              # 1/A; hbar^2/2m0 = 3.80998 eV A^2
    return phi * np.tanh(k * nat * 1.3675 / 2) ** 2


def ge_weight(wd, text, nocc, sym, zf, Lz, np_):
    """Share of the top valence state's charge within half a layer of the Ge planes."""
    import shutil
    import subprocess
    from ase.io.cube import read_cube_data
    qe, mpi, _ = Q.env()
    src, dst = os.path.join(wd, 'tmp_scf', 'scf.save'), os.path.join(wd, 'tmp_gam', 'gam.save')
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir(src):
        if not f.startswith('wfc'):
            shutil.copy(os.path.join(src, f), dst)
    open(os.path.join(wd, 'gam.in'), 'w').write(text)
    subprocess.run(f'cd {wd} && {mpi} -np {np_} {qe}/pw.x -in gam.in > gam.out 2>&1', shell=True, check=True)
    open(os.path.join(wd, 'psi.in'), 'w').write(f"&inputpp\n  prefix='gam', outdir='./tmp_gam', filplot='psi', plot_num=7, kpoint(1)=1, kband(1)={nocc}\n/\n"
                                                "&plot\n  iflag=3, output_format=6, fileout='psi.cube'\n/\n")
    subprocess.run(f'cd {wd} && {qe}/pp.x -in psi.in > psi.out 2>&1', shell=True, check=True)
    rho, _ = read_cube_data(os.path.join(wd, 'psi.cube'))
    shutil.rmtree(os.path.join(wd, 'tmp_gam'))
    p = np.abs(rho).sum(axis=(0, 1)); z = np.arange(len(p)) * Lz / len(p)
    d = np.abs((z[:, None] - zf[None] + Lz / 2) % Lz - Lz / 2)
    return float(p[np.array(sym)[d.argmin(axis=1)] == 'Ge'].sum() / p.sum())


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--well'); ap.add_argument('--np', type=int, default=4); ap.add_argument('--summary', action='store_true')
    a = ap.parse_args()
    if a.summary:
        print('| well | Ge ML | thickness (A) | phi SR (eV) | phi with spin-orbit (eV) | isolated well (eV) | Ge weight | T for 50 layers (K) |\n|---|---|---|---|---|---|---|---|')
        for k, r in json.load(open(RES)).items():
            f = (r.get('phi_SO') or r['phi_SR']) * isolated(r['phi_SR'], r['nat']) / r['phi_SR']
            print('| %s | %d | %.1f | %.3f | %s | %.3f | %s | %.0f |' % (k, r['nGe'], r['thickness_A'], r['phi_SR'], '%.3f' % r['phi_SO'] if 'phi_SO' in r else '-', f,
                  '%.2f' % r['Ge_weight'] if r['Ge_weight'] else '-', f / 0.0059))
    else:
        run(a.well, a.np)
