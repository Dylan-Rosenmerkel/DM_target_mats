import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import qe_dipole001 as C                                     # noqa: E402


def test_neutral_fourfold_and_paired():
    for X in ('Si', 'Ge'):
        for cov in (0, 1, 2):
            c, sym, frac, host = C.cell(X, 'Al', 'P', cov)
            assert len(sym) == 48 and sum(C.VAL[s] for s in sym) == 192
            r = np.array(frac) * np.diag(c); L = np.diag(c); nn = []
            for i in range(48):
                d = r - r[i]; d -= L * np.round(d / L); q = np.linalg.norm(d, axis=1)
                nn.append([sym[j] for j in np.flatnonzero((q > .1) & (q < 2.8))])
            assert all(len(x) == 4 for x in nn)
            for s, x in zip(sym, nn):                        # every donor touches as many acceptors as the coverage: charges sit on neighbours
                if s == 'P':
                    assert x.count('Al') == cov


def test_step_of_a_synthetic_dipole():
    """Two opposite charged sheets at each interface: the macroscopic step must come out with the right size and sign."""
    c, sym, frac, host = C.cell('Ge', 'Al', 'P', 1); Lz = c[2][2]; n = 512; z = np.arange(n) * Lz / n
    zp = np.array([f[2] for f in frac]).reshape(-1, 2).mean(axis=1) * Lz
    lo, hi = 0.5 * (zp[11] + zp[12]), 0.5 * (zp[-2] + zp[-1])
    v = np.where((z > lo) & (z < hi), -0.6, 0.0) + 0.3 * np.cos(2 * np.pi * z / C.D['Si']) * (z < lo - 2)
    r = C.step(v, Lz, frac, host, 'Ge')
    assert abs(r['step'] + 0.6) < 0.02 and r['flat_Si'] < 0.05 and r['flat_X'] < 0.02
    c, sym, frac, host = C.cell('Si', 'Al', 'P', 1); Lz = c[2][2]; z = np.arange(n) * Lz / n
    v = np.where((z > 11.5 * C.D['Si']) & (z < 22.5 * C.D['Si']), -0.6, 0.0)
    assert abs(C.step(v, Lz, frac, host, 'Si')['step'] + 0.6) < 0.02


def test_two_thirds_coverage_is_fourfold_and_neutral():
    keep = {k: getattr(C, k) for k in ('SITES', 'KSCF', 'KRELAX', 'AB', 'PER')}
    try:
        C.use_3x1(); c, sym, frac, host = C.cell('Ge', 'Al', 'P', 2, na=7, nb=5); r = np.array(frac) @ np.array(c); assert len(sym) == 48 and sum(C.VAL[s] for s in sym) == 192 and C.name('Ge', 'Al', 'P', 1, 'pn') == 'Ge_AlP1_pn_3x1'
        shift = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) @ np.array(c); touch = []
        for i, s in enumerate(sym):
            d = np.linalg.norm(r[None] + shift[:, None] - r[i], axis=2); j = np.argwhere((d > .1) & (d < 2.8))[:, 1]; assert len(j) == 4
            touch += [sum(sym[q] == 'Al' for q in j)] * (s == 'P')
        assert sorted(touch) == [1, 2, 2, 2]; assert C.name('Ge', 'Al', 'P', 2, 'pn') == 'Ge_AlP2_pn_3x1' and abs(C.ideal_step(4 / 3) - .919) < .01
    finally:
        for k, v in keep.items():
            setattr(C, k, v)


def test_thicker_silicon_in_the_3x1_cell():
    import interface_states as I
    keep = {k: getattr(C, k) for k in ('SITES', 'KSCF', 'KRELAX', 'AB', 'PER')}
    try:
        C.use_3x1(); c, sym, frac, host = C.cell('Ge', 'Al', 'P', 2, na=9, nb=7); H = c[2][2]; zp = np.array([p[2] for p in frac]).reshape(-1, 3).mean(1) * H
        z, Hn, s2, f2 = I.thicker(zp, H, sym, frac, 9, 4); assert len(s2) == len(f2) == len(sym) + 12 == 72 and s2.count('Al') == sym.count('Al') == 4 and np.allclose(np.diff(z)[:8], C.D['Si'])
        r = np.array(f2) @ np.array(C.lattice(Hn)); shift = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) @ np.array(C.lattice(Hn))
        for a in r:
            d = np.linalg.norm(r[None] + shift[:, None] - a, axis=2); assert ((d > .1) & (d < 2.8)).sum() == 4
    finally:
        for k, v in keep.items():
            setattr(C, k, v)


def test_step_finds_the_layers_in_the_3x1_cell():
    import coverage_check as K
    try:
        for shape in ('axa', '3x1'):
            for X in ('Si', 'Ge'):
                K.use(shape); c, sym, frac, host = C.cell(X, 'Al', 'P', 1, na=7, nb=5); Lz = c[2][2]; zp = np.array([p[2] for p in frac]).reshape(-1, C.PER).mean(1) * Lz; z = np.arange(600) * Lz / 600
                r = C.step(np.where((z > (zp[7] + zp[8]) / 2) & (z < (zp[13] + zp[14]) / 2 + .1), -.5, 0.), Lz, frac, host, X); assert abs(r['step'] + .5) < .01 and max(r['flat_Si'], r['flat_X']) < .02
    finally:
        K.use('axa')


def test_names_of_the_cells():
    import coverage_check as K
    try:
        for shape, end in (('axa', ''), ('2x1', '_2x1'), ('3x1', '_3x1')):
            K.use(shape); assert C.name('Ge', 'Al', 'P', 1, 'pn') == 'Ge_AlP1_pn' + end
    finally:
        K.use('axa')


def test_every_element_has_a_mass():
    assert not set(C.ZV) - set(C.Q.MASS)          # boron was missing: the input could not be written
