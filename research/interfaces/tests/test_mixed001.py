import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import qe_mixed001 as M                                      # noqa: E402


def field_and_potential(side, n=4000):
    """Point-charge planes, one charge unit per atom, eps = 1 units: electron potential energy, zero in silicon."""
    c, sym, frac = M.cell('GaP', side, 5.6, 9, 9); L = c[2][2]
    q = {'Si': 0, 'P': 1, 'Ga': -1}; z = np.arange(n) * L / n; E = np.zeros(n)
    for s, f in zip(sym, frac):
        E += q[s] * (z > f[2] * L)
    return z, L, frac, E, np.cumsum(E) * L / n                # electron energy = +int E dz


def test_neutral_fourfold_no_wrong_bonds():
    for side in ('III', 'V'):
        c, sym, frac = M.cell('GaP', side, 5.5)
        assert len(sym) == 40 and sum(M.C.VAL[s] for s in sym) == 160
        r = np.array(frac) * np.diag(c); L = np.diag(c)
        for i in range(40):
            d = r - r[i]; d -= L * np.round(d / L); q = np.linalg.norm(d, axis=1); nn = [sym[j] for j in np.flatnonzero((q > .1) & (q < 2.8))]
            assert len(nn) == 4 and (sym[i] == 'Si' or sym[i] not in nn)          # no Ga-Ga or P-P bonds


def test_quarter_dipole_and_sign():
    for side in ('III', 'V'):
        z, L, frac, E, V = field_and_potential(side)
        assert abs(E[-1]) < 1e-9 and abs(V[-1]) < 0.05        # neutral, no net field across the cell
        s = M.step(V, L, frac, 9, 9, 5.6)
        assert abs(abs(s['step']) - 0.25 * 2 * 1.4) < 0.05 and s['flat_X'] < 0.05          # 2 atoms per plane, 1.4 A
        assert np.sign(s['step']) == np.sign(M.ideal('GaP', side)) == (-1 if side == 'III' else 1)


def test_indium_arsenic_contact():
    bond = M.K.BOND
    for side, mix, touch in (('III', 'In', 'As'), ('V', 'As', 'In')):
        pl = M.planes('GaP', side, 9, 9, 'InAs'); assert pl[9] == pl[-1] == ('Si', mix) and pl[10] == pl[18] == (touch, touch)
        assert pl[:9] == M.planes('GaP', side, 9, 9)[:9] and pl[11:18] == M.planes('GaP', side, 9, 9)[11:18]
        c, sym, frac = M.cell('GaP', side, 5.54, wet='InAs'); assert sum(M.C.VAL[s] for s in sym) == 160
        r = np.array(frac) * np.diag(c); L = np.diag(c)
        for i in range(40):
            d = r - r[i]; d -= L * np.round(d / L); q = np.linalg.norm(d, axis=1); nn = np.flatnonzero((q > .1) & (q < 3.0))
            assert len(nn) == 4
            for j in nn:
                assert abs(q[j] - bond.get(tuple(sorted((sym[i], sym[j]))), 2.37)) < 0.16          # start bonds sensible


def test_thicker_silicon_keeps_contacts_and_bonds():
    import interface_states as I
    c, sym, frac = M.cell('GaP', 'III', 5.55); H = c[2][2]; zp = np.array([p[2] for p in frac]).reshape(-1, 2).mean(1) * H
    z2, H2, s2, f2 = I.thicker(zp, H, sym, frac, 9, 8)
    assert len(s2) == 56 and s2.count('Si') == sym.count('Si') + 16 and len(z2) == 28
    d = np.diff(np.r_[z2, H2]); assert abs(d[:16] - d[3]).max() < 1e-9 and np.allclose(np.diff(np.r_[zp, H])[8:], d[16:])
    L = np.array([5.469, 5.469, H2]); q = np.array(f2)                       # every atom keeps four neighbours
    r = q[:, None] - q[None]; r = (r - np.round(r)) * L; n = ((np.linalg.norm(r, axis=2) < 2.7).sum(1) - 1); assert (n == 4).all()


def test_gallium_phosphide_start_layer_under_gaas():
    c, sym, frac = M.cell('GaAs', 'III', 5.9, wet='GaP'); pl = [tuple(sym[i:i + 2]) for i in range(0, 40, 2)]
    assert pl[9] == ('Si', 'Ga') and pl[10] == ('P', 'P') and pl[11] == ('Ga', 'Ga') and pl[12] == ('As', 'As') and pl[18] == ('P', 'P')


def test_core_route_weights_both_sublattices_equally():
    import core_route as R
    v = [0.] * 10 + [-50., -70.] * 4 + [-50.] + [0.]                          # film planes 10..18, alternating species
    assert abs(R.middle(v, 10, 9) + 60) < 1e-12
    assert abs(R.a_eq('Si') - 5.469) < 1e-3 and abs(R.a_eq('GaAs') - 5.748) < 1e-3


def test_boron_and_aluminium_contacts():
    for wet, mix in (('BP', 'B'), ('AlP', 'Al')):
        c, sym, frac = M.cell('GaP', 'III', 5.54, wet=wet); assert sum(M.C.VAL[s] for s in sym) == 160 and sym.count(mix) == 2
        pl = [tuple(sym[i:i + 2]) for i in range(0, 40, 2)]; assert pl[9] == pl[19] == ('Si', mix) and pl[10] == pl[18] == ('P', 'P') and pl[11] == ('Ga', 'Ga')
        L = np.diag(c); r = np.array(frac) * L; i = sym.index(mix); d = r - r[i]; d -= L * np.round(d / L)
        q = np.sort(np.linalg.norm(d, axis=1))[1:6]; assert 2.0 < q[0] and q[3] < 2.5 < q[4]


def test_buried_boron_same_atoms_one_plane_deeper():
    assert sorted(M.cell('GaP', 'III', 5.54, wet='GaP', sub=True)[1]) == sorted(M.cell('GaP', 'III', 5.54)[1])       # gallium: comparable with GaP_III
    c, sym, frac = M.cell('GaP', 'III', 5.54, wet='BP', sub=True); c0, s0, _ = M.cell('GaP', 'III', 5.54, wet='BP')
    pl = [tuple(sym[i:i + 2]) for i in range(0, 40, 2)]; assert sorted(sym) == sorted(s0) and abs(c[2][2] - c0[2][2]) < 0.6
    assert pl[8] == pl[0] == ('Si', 'B') and pl[9] == pl[19] == ('Si', 'Si') and pl[10] == pl[18] == ('P', 'P')
    L = np.diag(c); r = np.array(frac) * L
    for i in range(40):                                                       # every atom keeps four sensible bonds
        d = r - r[i]; d -= L * np.round(d / L); q = np.sort(np.linalg.norm(d, axis=1))[1:6]; assert 2.0 < q[0] and q[3] < 2.6 < q[4]


def test_boron_in_rows_2x1():
    old = M.C.SITES, M.C.KSCF, M.C.KRELAX, M.C.AB; c0 = M.cell('GaP', 'III', 5.54, wet='BP')
    M.C.use_2x1()
    try:
        c, sym, frac = M.cell('GaP', 'III', 5.54, wet='BP')
    finally:
        M.C.SITES, M.C.KSCF, M.C.KRELAX, M.C.AB = old
    assert sym == c0[1] and abs(c[0][0] * c[1][1] - c0[0][0][0]**2) < 1e-9 and c[2] == c0[0][2]
    L = np.diag(c); r = np.array(frac) * L; near = []
    for i in range(40):
        d = r[:, None] + np.array([[a, b, h] for a in (-1, 0, 1) for b in (-1, 0, 1) for h in (-1, 0, 1)]) * L - r[i]; q = np.linalg.norm(d, axis=2)
        k = np.argwhere((q > .1) & (q < 2.6)); assert len(k) == 4; near.append(sorted(sym[j] for j, _ in k))
    b = lambda i: near[i].count('B')                                         # noqa: E731
    assert sorted(map(b, (20, 21))) == [0, 2] and [b(36), b(37)] == [1, 1]    # P: two boron or none at one contact, one each at the other
    assert [b(16), b(17)] == [1, 1] and sorted(map(b, (0, 1))) == [0, 2]      # silicon below: the other way round


def test_strain_energy_of_the_fixed_cell_height():
    import order_energy as O
    e = O.strain_energy(dict(eps_Si=-0.0152, eps_X=-0.0163), 5.469**2 * 26.2); assert 0.08 < e < 0.10 and O.strain_energy(dict(eps_Si=0, eps_X=0), 784) == 0


def test_antimonide_film_on_buried_boron():
    c, sym, frac = M.cell('AlSb', 'III', 7.0, wet='BP', sub=True)
    assert {s: sym.count(s) for s in set(sym)} == {'Si': 20, 'B': 2, 'P': 4, 'Al': 8, 'Sb': 6}
    assert 5 * (sym.count('P') + sym.count('Sb')) + 3 * (sym.count('B') + sym.count('Al')) + 4 * 20 == 160       # two electrons per bond, 80 bonds


def test_deeper_contact_atom_adds_the_same_shift_under_all_films():
    import json
    d = json.load(open(M.RES)); x = [d[f + '_BP_III_sub']['strain']['dEv_av'] - d[f + '_BP_III']['strain']['dEv_av'] for f in ('GaP', 'GaAs', 'InP')]
    assert all(-0.54 < v < -0.47 for v in x) and max(x) - min(x) < 0.03


def test_one_gallium_plane_between_the_contact_and_an_indium_film():
    a, b = M.planes('InP', 'III', 9, 9, 'GaP'), M.planes('InP', 'III', 9, 9, 'GaP', start='GaP')
    assert [i for i in range(20) if a[i] != b[i]] == [11, 17] and b[11] == b[17] == ('Ga', 'Ga') and b[10] == ('P', 'P')
    (ca, _, _), (cb, sym, _) = M.cell('InP', 'III', 6.458, wet='GaP'), M.cell('InP', 'III', 6.458, wet='GaP', start='GaP')
    assert cb[2][2] < ca[2][2] and sym.count('Ga') == 2 + 4 and sym.count('In') == 4                     # shorter Ga-P bonds
    h = M.planes('InP', 'III', 9, 9, 'GaP', start='GaP', half=True)
    assert h[11] == h[17] == ('Ga', 'In') and [i for i in range(20) if h[i] != a[i]] == [11, 17]        # half of the plane


def test_spacer_of_two_gallium_planes():
    p = M.planes('InAs', 'III', 9, 13, 'GaP', start='GaP', ns=2)
    assert [q[0] for q in p[9:]] == ['Si', 'P', 'Ga', 'P', 'Ga', 'As', 'In', 'As', 'In', 'As', 'Ga', 'P', 'Ga', 'P', 'Si'] and p[9] == p[-1] == ('Si', 'Ga')
    c, sym, frac = M.cell('InAs', 'III', 6.926, 9, 13, 'GaP', start='GaP', ns=2)
    z = np.array([q[2] for q in frac]).reshape(-1, 2).mean(1) * c[2][2]; d = np.diff(z)
    assert len(sym) == 48 and np.allclose(d[10:13], d[10]) and np.allclose(d[10:22], d[10:22][::-1]) and d[14] == max(d)       # both contacts alike, InAs planes furthest apart
    b = M.planes('InAs', 'III', 9, 13, 'BP', start='GaP', ns=2); assert b[9] == ('Si', 'B') and b[10:13] == p[10:13]


def test_one_arsenic_plane_after_the_gallium_plane():
    a, b = (M.planes('InP', 'III', 9, 9, 'GaP', start='GaP', after=x) for x in (None, 'InAs'))
    assert [i for i in range(20) if a[i] != b[i]] == [12, 16] and b[12] == b[16] == ('As', 'As') and b[10:12] == [('P', 'P'), ('Ga', 'Ga')] and b[14] == ('P', 'P')
    c, sym, frac = M.cell('InP', 'III', 6.458, wet='GaP', start='GaP', after='InAs'); d = np.diff(np.array([q[2] for q in frac]).reshape(-1, 2).mean(1)) * c[2][2]
    assert np.allclose(d[10:18], d[10:18][::-1]) and d[12] == max(d) and sym.count('As') == 4
