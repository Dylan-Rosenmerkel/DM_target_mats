"""Tests for the interface toolkit: run with  cd research/interfaces && python -m pytest tests -q"""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ifx.materials import load, by_name, calibrate_butler_ginley          # noqa: E402
from ifx.align import offset                                               # noqa: E402
from ifx.lattice import match                                              # noqa: E402
from ifx.device1d import Layer, solve                                      # noqa: E402
from ifx.stack import search                                               # noqa: E402

M = load()
B = by_name(M)


def test_ea_rule_si_ge():
    o = offset(B['Si'], B['Ge'])
    assert o.dEv == pytest.approx(0.51, abs=1e-6)      # chi + Eg: (4.05 + 1.12) - (4.00 + 0.66)
    assert o.kind == 'II'


def test_alignment_types():
    assert offset(B['Si'], B['SiO2']).kind == 'I'
    assert offset(B['GaSb'], B['InAs']).kind == 'III'   # the textbook broken-gap pair


def test_butler_ginley_calibration_reasonable():
    off, rms, rows = calibrate_butler_ginley(M)
    assert len(rows) >= 15 and rms < 0.8


def test_lattice_gap_si():
    assert match(B['GaP'], B['Si'])['strain'] < 0.005
    assert match(B['CaF2'], B['Si'])['strain'] < 0.01
    assert match(B['SiO2'], B['Si']) is None


def test_alloy_endpoints_continuous():
    s1 = B['Si0.9Ge0.1']
    assert 5.431 < s1.a < 5.46 and 1.0 < s1.Eg < 1.12


def _single(L_um, Ld_um, n=400):
    D = 1000 * 8.617333e-5 * 135       # mu = 1000
    tau = (Ld_um * 1e-4) ** 2 / D
    return Layer('X', L_um, -4.0, -5.0, 1000.0, tau, 1.0, n=n)


def test_diffusion_analytic():
    L, Ld = 10.0, 4.0
    r = solve([_single(L, Ld)], V_drive=0.0, S_back=0.0)
    exact = np.cosh(r.x / Ld) / np.cosh(L / Ld)
    assert np.max(np.abs(r.phi - exact)) < 2e-3


def test_no_recombination_collects_everything():
    a = Layer('A', 2.0, -4.0, -5.0, 1000.0, 1e9, 1.0)
    b = Layer('B', 2.0, -3.9, -5.1, 1000.0, 1e9, 1.0)      # 0.1 eV electron barrier
    r = solve([a, b], V_drive=0.0, S_int=0.0, S_back=0.0)
    assert r.cce_min > 0.999


def test_grading_beats_abrupt_step():
    tau = 1e-8
    a = Layer('A', 2.0, -4.3, -4.4, 1000.0, tau, 0.1)
    b_abrupt = Layer('B', 0.2, -4.1, -5.1, 1000.0, tau, 0.3)
    b_grade = Layer('B', 0.2, -4.3, -4.4, 1000.0, tau, 0.3, Ec_right=-4.1, Ev_right=-5.1)
    si = Layer('Si', 1.0, -4.1, -5.2, 1400.0, tau, 0.26)
    r1 = solve([a, b_abrupt, si], V_drive=0.5)
    r2 = solve([a, b_grade, si], V_drive=0.5)
    assert r2.cce_absorber > r1.cce_absorber


def test_growth_symmetry_filter():
    """Non-vdW epitaxy needs the same in-plane symmetry: wurtzite GaN(0001) matches Si(111) but not Si(001) (rotational
    domains), while a vdW film (Bi2Se3) is exempt on either face."""
    from ifx import lattice as Lt, stack as St
    by = {m.name: m for m in M}
    assert Lt.match(by['GaN'], by['Si'], only={'(001)', '(0001)'}) is not None          # area/length coincidence exists
    assert Lt.match(by['GaN'], by['Si'], only={'(001)', '(0001)'}, same_symmetry=True) is None
    assert Lt.match(by['GaN'], by['Si'], only={'(111)', '(0001)'}, same_symmetry=True) is not None
    ok, st = St.interface(by['Bi2Se3'], by['Si'], 'h', 0.04, only={'(001)', '(0001)'})
    assert ok and st['vdw']
    ok, _ = St.interface(by['GaN'], by['Si'], 'e', 0.04, only={'(001)', '(0001)'})
    assert not ok


def test_stack_search_runs():
    st, cands = search(M, target='SrSn2As2', end='Si', carrier='e', max_layers=2, max_strain=0.04, top=3)
    assert st and st[0].layers[0] == 'SrSn2As2' and st[0].layers[-1] == 'Si'


# --- charge-loss physics and optimiser (2026-12-10) ---------------------------------------------------------------------
def test_matthews_blakeslee():
    from ifx.optimize import critical_thickness_nm
    assert 0.7 < critical_thickness_nm(0.0418, 5.431) < 1.5        # Ge on Si: ~1 nm
    assert 8 < critical_thickness_nm(0.0083, 5.431) < 20           # Si0.8Ge0.2 on Si: ~10-15 nm (MB)
    assert critical_thickness_nm(0.0, 5.431) == float('inf')


def test_tunnel_factor_limits():
    from ifx.device1d import tunnel_factor, KB
    kT = KB * 135
    assert tunnel_factor(0.2, 50.0, 0.1, kT) < 1.2                  # thick barrier: ~thermionic (only the top kT tunnels)
    assert tunnel_factor(0.2, 2.0, 0.1, kT) > 1e3                   # 2 nm spike: tunnelling dominates


def test_breakdown_conserves_carriers():
    from ifx import device1d as dd
    L = [dd.Layer('a', 2, -4.0, -5.0, 500, 1e-8, 0.2, 12), dd.Layer('b', 0.5, -3.95, -5.2, 300, 1e-9, 0.3, 11),
         dd.Layer('c', 1, -4.0, -5.1, 1000, 1e-7, 0.3, 11.7)]
    r = dd.solve(L, 'e', V_drive=2.0, S_list=[1e4, 1e3], S_back=1e3, breakdown=True)
    bd = r.info['breakdown']
    assert abs(bd['total'] - 1.0) < 1e-6
    assert abs(bd['collected'] - r.cce_absorber) < 1e-6


def test_dipole_lowers_barrier():
    from ifx import device1d as dd
    L = [dd.Layer('a', 5, -4.0, -5.0, 1000, 1e-6, 0.1, 30), dd.Layer('b', 1, -3.8, -5.0, 1000, 1e-7, 0.3, 11.7)]
    c0 = dd.solve(L, 'e', V_drive=5, S_list=[1e4]).cce_absorber
    c1 = dd.solve(L, 'e', V_drive=5, S_list=[1e4], dipole_list=[0.15]).cce_absorber
    assert c0 < 0.05 and c1 > 0.5


def test_gradable_families():
    from ifx import materials as MM
    mats = {m.name: m for m in MM.load()}
    assert MM.same_family(mats, 'Si', 'Si0.7Ge0.3') and MM.same_family(mats, 'Ge', 'Si')
    assert not MM.same_family(mats, 'SrSn2As2', 'ZnO')


def test_lowT_limits():
    from ifx import lowT
    # dark current falls with T and with Eg
    a = lowT.dark_flux(0.04, 0.1, 0.1, 135.0); b = lowT.dark_flux(0.04, 0.1, 0.1, 10.0)
    assert b < a and lowT.dark_flux(1.12, 0.26, 0.39, 135.0) < a
    # a 0.6 eV abrupt step is opaque at Si-safe fields, a 0.05 eV one is not
    assert lowT.triangular_transmission(0.6, 3e5, 0.3) < 1e-20 < lowT.triangular_transmission(0.05, 3e5, 0.3)
    # thicker oxide tunnels less; T_max increases with the gap
    assert lowT.oxide_transmission(3.0, 1.0, 0.4) < lowT.oxide_transmission(3.0, 0.5, 0.4)
    assert lowT.T_max(0.04, 0.1, 0.1) < lowT.T_max(0.66, 0.12, 0.21)


def test_gesn_family():
    from ifx import materials as MM
    by = {m.name: m for m in MM.load()}
    g = by['Ge0.75Sn0.25']
    assert by['Ge'].a < g.a < by['a-Sn'].a and 0.0 < g.Eg < by['Ge'].Eg and g.Ev > by['Ge'].Ev
    assert MM.same_family(by, 'Ge', 'Ge0.75Sn0.25')


def test_energy_filter_barrier():
    from ifx import lowT
    assert lowT.phi_min(10) < lowT.phi_min(40) < lowT.phi_min(135)
    assert 0.6 < lowT.phi_min(135) < 0.85 and lowT.fowler_yield(0.1, 0.2) == 0.0 < lowT.fowler_yield(0.5, 0.2)


def test_slab_builders():
    import os, sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'dft'))
    import qe_slab_ip as Q
    s, _ = Q.slab_cell('Si')
    assert s.get_chemical_formula() == 'H2Si16'
    s, _ = Q.slab_cell('Bi2Se3')
    assert s.get_chemical_formula() == 'Bi8Se12'
    s, _ = Q.slab_cell('SrSn2As2')
    assert s.get_chemical_formula() == 'As12Sn12Sr6'
    # nonpolar compound slabs: every atomic plane is stoichiometric, and the plane spacing equals the macro window
    import numpy as np
    for mat, cat in (('InAs', 'In'), ('SnTe', 'Sn')):
        s, w = Q.slab_cell(mat)
        z = np.round(s.positions[:, 2], 2)
        planes = np.unique(z)
        for zz in planes:
            sym = [a.symbol for a, zi in zip(s, z) if zi == zz]
            assert sym.count(cat) == len(sym) / 2, (mat, zz, sym)
        assert abs(np.diff(planes).mean() - w[0]) < 0.01


def test_dimer001_slab_fourfold():
    """Si/Ge(001)-H 2x1 monohydride: every substrate atom four-fold (dimer + 2 back bonds + H), one H per surface atom,
    stoichiometric layers spaced a/4 (the macro-average window)."""
    import os, sys
    import numpy as np
    from ase.neighborlist import neighbor_list
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'dft'))
    import qe_slab_ip as Q
    for el, a in (('Si', 5.431), ('Ge', 5.658)):
        Q.SURF = '001'
        try:
            s, w = Q.slab_cell(el)
        finally:
            Q.SURF = None
        assert abs(w[0] - a / 4) < 1e-9
        i = neighbor_list('i', s, {('H', el): 1.7, (el, el): 2.65})
        cnt = np.bincount(i, minlength=len(s))
        sy = np.array(s.get_chemical_symbols())
        assert set(cnt[sy == el]) == {4} and set(cnt[sy == 'H']) == {1}
        assert (sy == 'H').sum() == 4


def _neighbours(cell, frac, rcut):
    """Neighbour counts and distances under PBC for an orthorhombic cell."""
    L = np.array([cell[i][i] for i in range(3)])
    P = np.array(frac) * L
    out = []
    for i, p in enumerate(P):
        d = P - p
        d -= L * np.round(d / L)
        r = np.linalg.norm(d, axis=1)
        out.append(sorted(r[(r > 1e-6) & (r < rcut)]))
    return out


def test_cell110_zincblende():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dft'))
    import qe_offset as O
    a = 6.058
    cell, sym, frac = O.cell110('InAs', a, a)
    assert sym == ['In', 'As', 'In', 'As']
    # periodic 2x2x2 copy so the cutoff sees all four bonds without self-images
    big = [[2 * cell[i][i] if i == j else 0 for j in range(3)] for i in range(3)]
    bf = [((f[0] + i) / 2, (f[1] + j) / 2, (f[2] + k) / 2) for i in (0, 1) for j in (0, 1) for k in (0, 1) for f in frac]
    for nb in _neighbours(big, bf, 0.5 * a):
        assert len(nb) == 4 and all(x == pytest.approx(a * math.sqrt(3) / 4, rel=1e-9) for x in nb)


def test_sl110_si_inas_bonds():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dft'))
    import qe_offset as O
    aS, aI = 5.431, 6.058
    am = 0.5 * (aS + aI)
    cell, sym, frac, z, mat_of = O.sl110('Si', 'InAs', 2, 2, am, aS, aI)
    assert len(sym) == 16 and sym.count('In') == 4 and sym.count('As') == 4
    # double the in-plane cell so each atom sees four distinct neighbours; every atom stays fourfold
    big = [[2 * cell[0][0], 0, 0], [0, 2 * cell[1][1], 0], [0, 0, cell[2][2]]]
    bf = [((f[0] + i) / 2, (f[1] + j) / 2, f[2]) for i in (0, 1) for j in (0, 1) for f in frac]
    bs = sym * 4
    nbs = _neighbours(big, bf, 3.0)
    assert all(len(nb) == 4 for nb in nbs)
    # the interfaces hold equal numbers of Si-In and Si-As bonds (no net bond charge)
    L = np.array([big[i][i] for i in range(3)]); P = np.array(bf) * L
    nIn = nAs = 0
    for i, si in enumerate(bs):
        if si != 'Si':
            continue
        d = P - P[i]; d -= L * np.round(d / L); r = np.linalg.norm(d, axis=1)
        for j in np.where((r > 1e-6) & (r < 3.0))[0]:
            nIn += bs[j] == 'In'; nAs += bs[j] == 'As'
    assert nIn == nAs > 0


def test_site_potential_fourier():
    """Sphere average of a plane wave cos(Gz): exact value 3 j1(Gr)/(Gr) cos(G z0), independent of grid alignment."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dft'))
    import qe_offset as O
    from ase import Atoms
    L, n, r = 6.0, 48, 0.7
    z = np.arange(n) * L / n
    G = 2 * np.pi * 2 / L
    pot = np.broadcast_to(np.cos(G * z)[None, None, :], (n, n, n)).copy()
    at = Atoms('H2', positions=[[0.1, 0.2, 0.37], [1.0, 2.0, 3.3]], cell=[L, L, L], pbc=True)
    x = G * r
    ff = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
    v = O.site_potentials(pot, at, r)
    assert v == pytest.approx(ff * np.cos(G * at.positions[:, 2]), abs=1e-10)


def test_band_overlap_flags_broken_gap():
    """Strained edges in the superlattice frame: a type-III stack (InAs CB under the Si VB) is flagged, a type-I one is not."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dft'))
    import qe_offset as O
    ref = {'A': {'strained': {'Ev_minus_Vbar': 3.7, 'gap': 0.19}}, 'B': {'strained': {'Ev_minus_Vbar': 4.4, 'gap': 0.04}}}
    # natural PBE -0.3 eV -> strained -0.5 eV: Ev_B = Ev_A - 0.5, Ec_B = Ev_A - 0.46 < Ev_A
    e, ov = O.band_overlap(ref, 0.0, 3.7 - 4.4 - 0.5)
    assert ov == pytest.approx(0.46) and ov > 0
    ref['B']['strained']['gap'] = 1.2                     # wide-gap partner straddling A's gap
    e, ov = O.band_overlap(ref, 0.0, 3.7 - 4.4 - 0.5)
    assert ov == pytest.approx(-0.19) and e['B'][1] > e['A'][1]


def test_snapshot_positions_follow_density():
    """sl_snapshot: the density on disk belongs to the last completed SCF, i.e. the ATOMIC_POSITIONS block printed before it
    (block k is printed after SCF k), or the input positions while only SCF 1 has finished."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dft'))
    import sl_snapshot as S
    inp = 'ATOMIC_POSITIONS crystal\n  Si 0.0 0.0 0.0\n  Si 0.5 0.5 0.5\nK_POINTS\n'
    blk = lambda x: f'ATOMIC_POSITIONS (crystal)\nSi 0.0 0.0 {x}\nSi 0.5 0.5 0.5\nEnd\n'
    out1 = '!    total energy = -1\n' + blk(0.01)
    f, n = S.density_positions(out1, inp, 2)
    assert n == 1 and f[0, 2] == 0.0
    out3 = out1 + '!    total energy = -2\n' + blk(0.02) + '!    total energy = -3\n' + blk(0.03)
    f, n = S.density_positions(out3, inp, 2)
    assert n == 3 and f[0, 2] == pytest.approx(0.02)


def test_relax_capped_resumes_and_finishes_with_scf(tmp_path, monkeypatch):
    """qe_offset.relax_capped: a stopped relax resumes from its last printed positions, the step cap counts earlier runs, and an
    unconverged relax ends with an SCF at the last positions (the potential is then taken from 'sl_final')."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dft'))
    import qe_offset as O
    wd = str(tmp_path)
    blk = lambda x: f'ATOMIC_POSITIONS (crystal)\nSi 0.0 0.0 {x}\nSi 0.5 0.5 0.5\n'
    open(os.path.join(wd, 'sl.out'), 'w').write('start\n!  E = -1\n' + blk(0.011) + '!  E = -2\n' + blk(0.012))  # killed run
    calls = []

    def fake_run(tag, text, np_, wd_, **kw):
        calls.append((tag, text))
        body = 'start\n!  E = -3\n' + blk(0.013) + '!  E = -4\n' + blk(0.014) + 'The maximum number of steps has been reached.\n'
        if tag == 'sl_final':
            body = 'start\n!  E = -5\n     Total force =     0.004000     Total SCF correction = 0.0\n'
        open(os.path.join(wd_, f'{tag}.out'), 'w').write(body)
        open(os.path.join(wd_, f'{tag}.done'), 'w').close()
    monkeypatch.setattr(O, 'run_pw', fake_run)
    cell = [[3.8, 0, 0], [0, 5.4, 0], [0, 0, 10.0]]
    tag, info = O.relax_capped(cell, ['Si', 'Si'], [(0, 0, 0), (0.5, 0.5, 0.5)], 25.0, 1, wd, 4, lambda *s: None)
    assert os.path.exists(os.path.join(wd, 'sl.out.prev0'))
    assert 'nstep=2' in calls[0][1] and '0.0120000000' in calls[0][1]          # 2 of 4 steps done, resumed positions
    assert len(calls) == 1 and tag == 'sl' and info == dict(converged=False, steps=4, total_force_final=None)  # cap: no extra SCF
    # any other unconverged ending (e.g. BFGS failure) gets a final SCF at the last printed positions
    for f in os.listdir(wd):
        os.remove(os.path.join(wd, f))
    calls.clear()
    fake_failed = lambda tag, text, np_, wd_, **kw: (calls.append((tag, text)), open(os.path.join(wd_, f'{tag}.out'), 'w').write(
        'start\n!  E = -3\n' + blk(0.013) + 'bfgs failed\n' if tag == 'sl' else
        'start\n!  E = -5\n     Total force =     0.004000     Total SCF correction = 0.0\n'),
        open(os.path.join(wd_, f'{tag}.done'), 'w').close())
    monkeypatch.setattr(O, 'run_pw', fake_failed)
    tag, info = O.relax_capped(cell, ['Si', 'Si'], [(0, 0, 0), (0.5, 0.5, 0.5)], 25.0, 1, wd, 4, lambda *s: None)
    assert calls[1][0] == 'sl_final' and "calculation='scf'" in calls[1][1] and '0.0130000000' in calls[1][1]
    assert tag == 'sl_final' and info == dict(converged=False, steps=1, total_force_final=0.004)
