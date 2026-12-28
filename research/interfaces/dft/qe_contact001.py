"""Explicit II-VI | Si(001) contacts with a one-atom-thick interlayer that makes the bond charge exactly right.

Why an interlayer. Every Si atom gives 1 electron per bond, Cd 0.5, S 1.5. A Si-S bond then holds 2.5 electrons instead of 2 and a Si-Cd bond
1.5, so a flat CdS|Si(001) contact is charged and does not exist as such. Replacing the last silicon plane by arsenic (1.25 per bond)
gives Si-As 2.25 and As-Cd 1.75: the excess and the deficit sit on the same atom and cancel. Gallium (0.75) does the same towards sulphur.
Both contacts are flat, neutral and 1x1; arsenic-terminated Si(001) is an established starting surface for growth of II-VI and III-V films.

    As contact:  ... Si Si As | Cd S Cd ... Cd | As Si Si ...        (II-VI slab ends with Cd on both sides)
    Ga contact:  ... Si Si Ga | S Cd S ... S | Ga Si Si ...          (ends with S)

The As and Ga planes carry opposite dipoles, so the band line-up depends on the plane: a knob for the threshold E_int = Ec(X) - Ev(Si) of
the interface transition (scripts/type2_screen.py). Both interfaces of the stack are equivalent (S4 axis through the slab centre): no net field.

    Ev(X) - Ev(Si) = Vmacro_X + [Ev_av - Vbar]_X,strained + shift_strain - Vmacro_Si - [Ev - Vbar]_Si

The film is strained to Si in the cell (a real film is relaxed by dislocations). Ev_av, the mean of the three top valence bands at Gamma, removes the
strain splitting; the remaining volume term a_v tr(eps) uses a_v = 1 +- 1 eV (about 0.05 eV). HSE shifts and experimental gaps are added as in
the vacuum-level route (qe_slab_ip.py), so the two routes differ only by the real contact.

    python qe_contact001.py --X CdS --layer As --np 4
    python qe_contact001.py --summary
"""
import argparse
import json
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'src'))
import qe_offset as Q                                        # noqa: E402
from dmtargets import paths                                  # noqa: E402

RES = os.path.join(HERE, '..', 'results', 'contact001.json')
A_SI, ECUT = 5.469, 60                                       # PBE lattice constant of Si (as in sige_well.py), Ry
Q.SPECIES.update(CdS=('Cd', 'S'), CdSe=('Cd', 'Se')); Q.MASS.update(S=32.06, Se=78.971)
Q.A_EXP.update(CdS=5.818, CdSe=6.077)
BOND = {('Si', 'Si'): 2.368, ('As', 'Si'): 2.44, ('As', 'Cd'): 2.68, ('Cd', 'S'): 2.56, ('Cd', 'Se'): 2.68, ('Ga', 'Si'): 2.42,
        ('Ga', 'S'): 2.31, ('Ga', 'Se'): 2.44}               # A, start values
GAP = dict(CdS=2.42, CdSe=1.74)                              # eV, experiment (qe_slab_ip.py)
DSO = dict(CdS=0.068, CdSe=0.42, Si=0.044)                   # spin-orbit splitting, eV
C12_C11 = 0.69
A_V = 1.0                                                    # eV, volume deformation potential of Ev (+-1)
VALENCE = dict(Si=4, As=5, Ga=3, Cd=2, S=6, Se=6)


def layers(X, lay, n_si=11, n_x=11):
    cat, an = Q.SPECIES[X]
    first, second = (cat, an) if lay == 'As' else (an, cat)
    return ['Si'] * n_si + [lay] + [first if i % 2 == 0 else second for i in range(n_x)] + [lay]


def bond_excess(sp):
    """Sum over all bonds of (electrons - 2); zero for a neutral stack."""
    q = [VALENCE[s] / 4 for s in sp]
    return sum(2 * (a + b - 2) for a, b in zip(q, q[1:] + q[:1]))


def spacing(a, b, c_x=None):
    if c_x and {a, b} <= {'Cd', 'S', 'Se'}:
        return c_x / 4
    if a == b == 'Si':
        return A_SI / 4
    return float(np.sqrt(BOND[tuple(sorted((a, b)))]**2 - (A_SI / np.sqrt(2) / 2)**2))


def cell(X, lay, c_x):
    sp = layers(X, lay)
    assert len(sp) % 4 == 0 and abs(bond_excess(sp)) < 1e-9
    d = [spacing(a, b, c_x) for a, b in zip(sp, sp[1:] + sp[:1])]
    z, H = np.concatenate([[0], np.cumsum(d)[:-1]]), float(np.sum(d))
    ap = A_SI / np.sqrt(2)
    return [[ap, 0, 0], [0, ap, 0], [0, 0, H]], sp, [(*Q.TET[i % 4], z[i] / H) for i in range(len(sp))]


def gamma_top(wd, tag, nocc):
    x = ET.parse(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'data-file-schema.xml')).getroot()
    ks = [k for k in x.iter('ks_energies') if np.allclose(np.array(k.find('k_point').text.split(), float), 0, atol=1e-8)][0]
    return np.array(ks.find('eigenvalues').text.split(), float)[nocc - 3:nocc + 1] * 2 * Q.RY


def bulk(X, np_, gapless=False):
    """Strained film material: height c on Si, [Ev_av - Vbar], splitting, tr(eps). Shared by both contacts of X.
    gapless: return the lattice of a film without a PBE gap too (its valence levels are then not usable, nothing is stored)."""
    wd = os.path.join(str(paths.WORK), 'interfaces', 'contact001', X); os.makedirs(wd, exist_ok=True)
    f = os.path.join(wd, 'bulk.json')
    if os.path.exists(f):
        return json.load(open(f))
    a = Q.scan_a(X, wd, ECUT, np_)
    c_lin, c_bond = a * (1 - 2 * C12_C11 * (A_SI / a - 1)), 4 * float(np.sqrt((a * np.sqrt(3) / 4)**2 - (A_SI / np.sqrt(8))**2))
    xs = 0.5 * (c_lin + c_bond) * (1 + np.array([-0.04, -0.02, 0.0, 0.02, 0.04])); es = []
    for i, c in enumerate(xs):
        es.append(Q.energy(Q.run_pw(f'c{i}', Q.pw_input(f'c{i}', *Q.tet_cell(X, A_SI, c), (8, 8, 6), ECUT), np_, wd)))
    xs, d = list(xs), xs[1] - xs[0]
    while es[0] == min(es) or es[1] == min(es):              # large mismatch (InAs, 11.6 %): the linear estimate starts too high; go down until the minimum has two points on each side
        t = 'c%.4f' % (xs[0] - d); xs.insert(0, xs[0] - d); es.insert(0, Q.energy(Q.run_pw(t, Q.pw_input(t, *Q.tet_cell(X, A_SI, xs[0]), (8, 8, 6), ECUT), np_, wd)))
    i = int(np.argmin(es)); c = Q.fit_min(xs[max(0, i - 2):i + 3], es[max(0, i - 2):i + 3])
    nocc = sum(ZV[s] for s in Q.tet_cell(X, A_SI, c)[1]) // 2
    Q.run_pw('ref', Q.pw_input('ref', *Q.tet_cell(X, A_SI, c), (8, 8, 6), ECUT, extra_sys=', nbnd=%d' % (nocc + 4)), np_, wd)
    t = gamma_top(wd, 'ref', nocc); V = float(Q.potential_cube('ref', wd)[0].mean())
    r = dict(a=a, c=c, tr_eps=2 * (A_SI / a - 1) + c / a - 1, Ev_av=float(t[:3].mean()) - V, Ev_levels=[float(v - V) for v in t[:3]], gap_PBE=float(t[3] - t[2]))
    if r['gap_PBE'] < 0.01 and gapless:
        return r
    if r['gap_PBE'] < 0.01:                                  # squeezed InAs: the split p states cross the conduction band, the 'three top levels' are not the valence band
        raise SystemExit('%s on silicon has no PBE gap: %s' % (X, r))
    json.dump(r, open(f, 'w'), indent=1)
    return r


ZV = dict(Si=4, As=15, Ga=13, Cd=20, S=6, Se=16)            # electrons kept by the pseudopotentials


def run(X, lay, np_):
    b = bulk(X, np_)
    wd = os.path.join(str(paths.WORK), 'interfaces', 'contact001', X + '_' + lay); os.makedirs(wd, exist_ok=True)
    c, sym, frac = cell(X, lay, b['c'])
    nocc = sum(ZV[s] for s in sym) // 2
    out = os.path.join(wd, 'relax.out')
    if not os.path.exists(os.path.join(wd, 'relax.done')) and os.path.exists(out):       # container reset: go on from the last step
        frac = Q.last_positions(open(out).read(), len(sym)) or frac
    Q.FTHR = '1d-3'
    Q.run_pw('relax', Q.pw_input('relax', c, sym, frac, (6, 6, 1), ECUT, calc='relax', ions=True), np_, wd)
    frac = Q.last_positions(open(out).read(), len(sym))
    Q.run_pw('si', Q.pw_input('si', *Q.tet_cell('Si', A_SI, A_SI), (8, 8, 6), ECUT, extra_sys=', nbnd=12'), np_, wd)
    ev_si = Q.vbm(wd, 'si', 8) - float(Q.potential_cube('si', wd)[0].mean())
    Q.run_pw('scf', Q.pw_input('scf', c, sym, frac, (8, 8, 1), ECUT, extra_sys=', nbnd=%d' % (nocc + 6)), np_, wd)
    vb, cb = Q.edges(wd, 'scf', nocc)
    pot, L = Q.potential_cube('scf', wd)
    r = dict(X=X, layer=lay, nat=len(sym), stack_gap=float(cb - vb), **lineup(pot.mean(axis=(0, 1)), L[2], sym, frac, b, ev_si))
    a = json.load(open(RES)) if os.path.exists(RES) else {}
    a[X + '|' + lay] = r; json.dump(a, open(RES, 'w'), indent=1)
    print(r)


def lineup(v, Lz, sym, frac, b, ev_si):
    """Band line-up from the plane-averaged potential. A II-VI repeat is a cation plus an anion plane (c/2)."""
    vm = Q.macro_average(v, Lz, [A_SI / 4, b['c'] / 2])
    z = np.arange(len(vm)) * Lz / len(vm); zf = np.array([p[2] for p in frac]) * Lz
    isx = np.array([s in ('Cd', 'S', 'Se') for s in sym]); iss = np.array([s == 'Si' for s in sym])
    m = {}
    for k, sel in (('Si', iss), ('X', isx)):
        mid = 0.5 * (zf[sel].min() + zf[sel].max()); w = np.abs(z - mid) < 1.5
        m[k] = float(vm[w].mean()); m['flat_' + k] = float(np.ptp(vm[w]))
    dEv = m['X'] + b['Ev_av'] - A_V * b['tr_eps'] - m['Si'] - ev_si
    return dict(dEv_PBE_natural=float(dEv), flat_Si=m['flat_Si'], flat_X=m['flat_X'], ev_si=ev_si, tr_eps=b['tr_eps'])


def summary():
    ip = json.load(open(os.path.join(HERE, '..', 'results', 'dft_ip.json'))); hs = json.load(open(os.path.join(HERE, '..', 'results', 'dft_hse_edges_sr.json')))
    print('| film | contact | Ev(X) - Ev(Si), PBE | with HSE and spin-orbit | E_int = Ec(X) - Ev(Si) (eV) | through vacuum | shift by the contact | stack gap (PBE) |\n|---|---|---|---|---|---|---|---|')
    for r in json.load(open(RES)).values():
        X = r['X']; fix = hs[X]['dEv'] + DSO[X] / 3 - hs['Si']['dEv'] - DSO['Si'] / 3
        d = r['dEv_PBE_natural'] + fix; vac = ip[X]['Ev_vac_SR'] - ip['Si_001']['Ev_vac_SR'] + fix
        print('| %s | %s | %.2f | %.2f | %.2f | %.2f | %+.2f | %.2f |' % (X, r['layer'], r['dEv_PBE_natural'], d, d + GAP[X], vac + GAP[X], d - vac, r['stack_gap']))


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--X'); p.add_argument('--layer', choices=['As', 'Ga']); p.add_argument('--np', type=int, default=4)
    p.add_argument('--summary', action='store_true')
    a = p.parse_args()
    summary() if a.summary else run(a.X, a.layer, a.np)
