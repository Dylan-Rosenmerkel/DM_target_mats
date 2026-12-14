"""Intra-valley Bloch form factor of the Si conduction band from DFT: F_c(q) = |<u_{k0 - q/2} | u_{k0 + q/2}>|^2, lowest
conduction band, k0 = the valley minimum (0.848 X along z, results/valley_check_wan16sp3.json), q along the valley axis (l),
perpendicular (t), and at 45 degrees.

Why: effective-mass theory replaces the Bloch states by plane waves, so every carrier-carrier and carrier-donor vertex of the
band-gap narrowing (bgn_rpa.py) carries 1 instead of <u_k | u_k+q>. The DFT valence screening eps_M(q) (eps_si_gpaw.py) makes
the interaction STRONGER at the same q; the form factor makes it WEAKER. Both are of order (q a / 2 pi)^2, so they belong
together. The pair is centred on k0 (the centre of mass of a typical pair in the valley); q_l <= 0.3 1/A keeps both ends
inside the valley (the zone edge X is 0.176 1/A beyond k0).

The weight 1 - F_c goes almost entirely to the VALENCE bands at k0 + q/2: it is the k.p mixing that makes the transverse
mass light (mt = 0.19), so it is large across the valley (q_t) and small along it (q_l). The data follow a Lorentzian,
1/F_c - 1 = a_l q_l^2 + a_t q_t^2, fitted on the l and t lines and checked at 45 degrees.

Valence band (minority hole): F_v(q) = (1/3) sum_{n, n' in the top three valence bands} |<u_{n, -q/2} | u_{n', q/2}>|^2 at Gamma,
the probability that the hole stays in the p-like manifold (the Luttinger HH/LH overlap factors of bgn_rpa.py conserve
probability inside it). Isotropic up to q ~ 0.15 1/A, then [100] falls faster than [111]: fitted as
1/F_v - 1 = a_v q^2 + b_v q^4 to the angular average 0.4 y_100 + 0.6 y_111 (lowest cubic harmonic; it predicts
y_110 = 0.25 y_100 + 0.75 y_111, checked) for q <= 0.3 1/A, held Lorentzian (y ~ q^2) beyond.
No spin-orbit coupling in this DFT run (the 44 meV split-off band is inside the manifold, so the sum over it is insensitive).

QE nscf (PBE, SG15 ONCV, 40 Ry; the SCF of the Auger code, $DMT_WORK/pcc_fp/auger/si) at the needed k; norm-conserving, so
<u|u'> = sum_G c*_G c'_G over common Miller indices. Writes results/bloch_overlap.json.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'auger'))
from direct_eeh import qe_nscf  # noqa: E402
from si_bands import A_EXP, read_wfc  # noqa: E402

RES = os.path.join(HERE, '..', 'results')
X = 2 * np.pi / A_EXP
K0 = 0.8483 * X
QS = np.array([0.02, 0.05, 0.08, 0.11, 0.14, 0.18, 0.22, 0.26, 0.30])
CB = 4                                                   # band index of the lowest conduction band (8 valence electrons)


def kpoints():
    k0 = np.array([0, 0, K0])
    ks, lab = [k0], [('0', 0.0)]
    for name, d in (('l', np.array([0, 0, 1.])), ('t', np.array([1., 0, 0])), ('d', np.array([1., 0, 1.]) / np.sqrt(2))):
        for q in QS:
            ks += [k0 - 0.5 * q * d, k0 + 0.5 * q * d]
            lab += [(name, -q), (name, q)]
    return np.array(ks), lab


def overlap(wa, wb, band=CB):
    ia = {tuple(m): i for i, m in enumerate(wa['mill'])}
    pairs = [(ia[tuple(m)], j) for j, m in enumerate(wb['mill']) if tuple(m) in ia]
    a, b = np.array([p[0] for p in pairs]), np.array([p[1] for p in pairs])
    ca, cb = wa['evc'][:, a], wb['evc'][:, b]
    M = np.conj(ca) @ cb.T                               # all band pairs
    return M


def lorentz_fit(ql, qt, F):
    y = 1 / np.asarray(F) - 1
    A = np.vstack([ql ** 2, qt ** 2]).T
    return np.linalg.lstsq(A / y[:, None], np.ones_like(y), rcond=None)[0]        # relative least squares


def vb_fit(vb):
    y = {d: np.array([1 / x['F'] - 1 for x in vb if x['dir'] == d]) for d in ('100', '110', '111')}
    q = np.array([x['q'] for x in vb if x['dir'] == '100'])
    ya = 0.4 * y['100'] + 0.6 * y['111']
    A = np.vstack([q ** 2, q ** 4]).T
    a_v, b_v = np.linalg.lstsq(A / ya[:, None], np.ones_like(ya), rcond=None)[0]
    pred110 = 0.25 * y['100'] + 0.75 * y['111']
    Fa = 1 / (1 + ya); Fm = 1 / (1 + a_v * q ** 2 + b_v * q ** 4)
    return dict(form='1/(1 + a_v q^2 + b_v q^4) for q <= 0.3 1/A (angular average), Lorentzian beyond; q in 1/A',
                a_v=float(a_v), b_v=float(b_v), qmax=float(q.max()), max_rel_err_fit=float(np.max(np.abs(Fm / Fa - 1))),
                max_rel_err_110_harmonic=float(np.max(np.abs((1 + y['110']) / (1 + pred110) - 1))),
                max_rel_anisotropy=float(np.max(np.abs((1 + y['100']) / (1 + y['111']) - 1))))


def main():
    if '--fit' in sys.argv:                                  # refit from the saved overlaps
        fn = os.path.join(RES, 'bloch_overlap.json')
        out = json.load(open(fn)); out['vb_fit'] = vb_fit(out['vb']); print(out['vb_fit'])
        json.dump(out, open(fn, 'w'), indent=1)
        return
    work = os.path.join(os.path.expandvars(os.environ.get('DMT_WORK', os.path.expanduser('~/work'))), 'pcc_fp')
    scf = os.path.join(work, 'auger', 'si')
    ks, lab = kpoints()
    save = qe_nscf(ks, os.path.join(work, 'bgn_bloch'), 12, scf)
    wf = [read_wfc(os.path.join(save, f'wfc{i + 1}.dat')) for i in range(len(ks))]
    out = dict(k0_X=K0 / X, cb_band=CB, cb=[], vb=[])
    for name in ('l', 't', 'd'):
        for q in QS:
            i, j = lab.index((name, -q)), lab.index((name, q))
            M = overlap(wf[i], wf[j])
            F = float(abs(M[CB, CB]) ** 2)
            other_cb = float(np.sum(np.abs(M[CB, 5:]) ** 2))
            val = float(np.sum(np.abs(M[CB, :4]) ** 2))
            out['cb'].append(dict(dir=name, q=float(q), F=F, to_higher_cb=other_cb, to_valence=val))
            print(f'CB {name} q {q:.2f}  F {F:.5f}  higher CB {other_cb:.5f}  valence {val:.5f}', flush=True)
    p = out['cb']
    ql = np.array([x['q'] if x['dir'] == 'l' else (x['q'] / np.sqrt(2) if x['dir'] == 'd' else 0) for x in p])
    qt = np.array([x['q'] if x['dir'] == 't' else (x['q'] / np.sqrt(2) if x['dir'] == 'd' else 0) for x in p])
    F = np.array([x['F'] for x in p])
    fit = np.array([x['dir'] != 'd' for x in p])
    a_l, a_t = lorentz_fit(ql[fit], qt[fit], F[fit])
    Fm = 1 / (1 + a_l * ql ** 2 + a_t * qt ** 2)
    out['cb_fit'] = dict(form='1/(1 + a_l q_l^2 + a_t q_t^2), q in 1/A', a_l=float(a_l), a_t=float(a_t),
                         max_rel_err_fitted=float(np.max(np.abs(Fm[fit] / F[fit] - 1))),
                         max_rel_err_45deg=float(np.max(np.abs(Fm[~fit] / F[~fit] - 1))))
    print(out['cb_fit'], flush=True)
    # valence band at Gamma
    dirs = {'100': np.array([1., 0, 0]), '110': np.array([1., 1, 0]) / np.sqrt(2), '111': np.array([1., 1, 1]) / np.sqrt(3)}
    kv, lv = [], []
    for name, d in dirs.items():
        for q in QS:
            kv += [-0.5 * q * d, 0.5 * q * d]
            lv += [(name, -q), (name, q)]
    save = qe_nscf(np.array(kv), os.path.join(work, 'bgn_bloch_vb'), 12, scf)
    wv = [read_wfc(os.path.join(save, f'wfc{i + 1}.dat')) for i in range(len(kv))]
    for name in dirs:
        for q in QS:
            i, j = lv.index((name, -q)), lv.index((name, q))
            M = overlap(wv[i], wv[j])
            Fv = float(np.sum(np.abs(M[1:4, 1:4]) ** 2) / 3)
            to_cb = float(np.sum(np.abs(M[1:4, 4:]) ** 2) / 3)
            out['vb'].append(dict(dir=name, q=float(q), F=Fv, to_conduction=to_cb))
            print(f'VB {name} q {q:.2f}  F {Fv:.5f}  to CB {to_cb:.5f}', flush=True)
    out['vb_fit'] = vb_fit(out['vb'])
    print(out['vb_fit'], flush=True)
    json.dump(out, open(os.path.join(RES, 'bloch_overlap.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
