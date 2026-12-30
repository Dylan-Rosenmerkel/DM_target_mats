"""Short calculations with the real programs, checked against numbers that no setting can change. Skipped where a program is missing."""

import os
import re
import subprocess
import sys

import numpy as np
import pytest
from ase.build import bulk, graphene, molecule
from test_results import check_dos

from studio import config, library, run_list, run_pages, runner, superconductivity, workflow
from studio import structures as S
from studio.engines.wannier import around_origin


def run(at, goal, engine, cores=1, **params):
    """Everything the page of a finished run gets."""
    if not config.engines().get(engine, {}).get('ok'):
        pytest.skip(f'{engine} is not installed')
    p = {
        'functional': 'PBE',
        'engine': engine,
        'ecut': 250,
        'kpts': [3, 3, 3],
        'smearing': 0.01,
        'conv': 1e-5,
    }
    p.update(params)
    job = {
        'name': 'test',
        'goal': goal,
        'structure': S.to_dict(at),
        'params': p,
        'cores': cores,
        'expert': True,
    }
    jid = runner.create(*workflow.ready(job), start=False)
    subprocess.run(
        [sys.executable, '-m', 'studio.runner', runner.folder(jid)],
        cwd=os.path.dirname(config.EXAMPLES),
        timeout=300,
    )
    r = run_pages.results(jid)
    assert r['state']['status'] == 'done', r['state']
    return r


def test_an_atom_at_the_border_between_two_processes():
    """GPAW shares the space of the cell between its processes. On the finer grid of the density some atoms of SiS2 belong to another one."""
    r = run(S.from_dict(library.get('aflow-A2B_oI12_72_j_a')), 'scf', 'gpaw', cores=4, kpts=[2, 2, 2])
    assert not r['state'].get('error')
    assert r['has_charges']


def calculate(*args, **params):
    return run(*args, **params)['results']


def test_dos_of_a_crystal(work, gaas):
    """GPAW treats ten 3d electrons of gallium with its three outer ones, and five of arsenic."""
    check_dos(calculate(gaas, 'dos', 'gpaw'), 18)


def test_narrow_levels_are_counted(work, gaas):
    """The 3d electrons of gallium and arsenic lie in bands hundredths of an eV wide."""
    r = calculate(gaas, 'dos', 'qe', ecut=900)
    e, x = np.array(r['dos']['e']), r['dos']
    deep = e < -10.5
    for name in ('Ga d', 'As d'):
        assert np.trapezoid(np.array(x['parts'][name])[deep], e[deep]) == pytest.approx(10, abs=0.05)
    assert np.trapezoid(x['total'][0], e) > r['nelectrons']  # the empty states follow


def test_dos_with_two_spins(work):
    at = molecule('O2')
    at.center(vacuum=3)
    at.pbc = True
    check_dos(calculate(at, 'dos', 'gpaw', kpts=[1, 1, 1], spin=True), 12)


def test_gpaw_finds_every_symmetry_of_the_written_cell(work, quartz):
    """Hexagonal axes and screw axes both need numbers with enough decimals."""
    import re

    at = S.primitive(quartz)
    calculate(at, 'scf', 'gpaw', kpts=[2, 2, 2])
    d = runner.folder(run_list.listing()[0]['id'])
    with open(os.path.join(d, 'gpaw.txt')) as f:
        assert re.search(r'Number of symmetries: 6\n', f.read())


def test_layers_keep_their_distance_at_a_low_cutoff(work):
    """Hexagonal BN: at 450 eV the stress misses 34 GPa, and 2 GPa more across the layers than along them. The layers must still end up
    where a cutoff of 1000 eV puts them (c = 6.607 A; measured 6.66). Without the correction c shrinks, with an average one it is 6.89."""
    from studio import library

    at = S.primitive(S.from_dict(library.get('cur-BN-hbn')))
    r = calculate(
        at, 'relax', 'gpaw', functional='PBE+D3', ecut=450, kpts=[5, 5, 2], relax_cell=True, fmax=0.01
    )
    along, _, across = r['basis_stress_GPa'][:3]
    assert -36 < across < along - 1 < -30
    cell = r['relax']['frames'][-1]['cell']
    assert cell[2][2] == pytest.approx(6.607, abs=0.04) and cell[0][0] == pytest.approx(2.507, abs=0.002)


def test_pbe_from_its_parts_in_libxc_is_pbe(work, si):
    """The totals differ by a constant 0.5 meV of the frozen cores; the energy of a stretch and the gap must not."""
    stretched = si.copy()
    stretched.set_cell(1.03 * si.cell, scale_atoms=True)
    parts = {'functional': 'libxc', 'xc': ['GGA_X_PBE', 'GGA_C_PBE']}
    R = [[calculate(at, 'scf', 'gpaw', **p) for at in (si, stretched)] for p in ({}, parts)]
    a, b = (x[1]['energy_eV'] - x[0]['energy_eV'] for x in R)
    assert abs(a - b) < 2e-5
    assert abs(R[0][0]['gap']['gap'] - R[1][0]['gap']['gap']) < 1e-3


@pytest.mark.parametrize('functional', ['PBE', 'TB09', 'GLLB-SC'])
def test_spin_orbit_coupling_lifts_the_top_of_gallium_arsenide(work, gaas, functional):
    """By a third of the splitting, which is 0.341 eV when measured. The empty states at the centre of the zone stay where they are."""
    r = calculate(gaas, 'scf', 'gpaw', functional=functional, soc=True, ecut=300, options={'density': False})
    less = r['gap_scalar']['gap'] - r['gap']['gap']
    assert less == pytest.approx(0.341 / 3, abs=0.02)
    assert less == pytest.approx(r['gap']['vbm'] - r['gap_scalar']['vbm'], abs=2e-4)
    if functional == 'GLLB-SC':  # the jump of the potential belongs to both gaps
        assert r['gap']['gap'] - r['gap']['cbm'] + r['gap']['vbm'] == pytest.approx(r['discontinuity_eV'])


@pytest.mark.parametrize(('engine', 'kpts'), [('gpaw', 4), ('builtin', 5)])
def test_grey_tin_is_topological(work, engine, kpts):
    """The one crystal with the diamond structure whose bands are inverted; silicon and germanium are ordinary. The signs of the parities and the way of the
    Wannier centres must agree, also on a grid of the built-in engine that does not hold the momenta where the parities are read."""
    options = {'route': 'both', 'spacing': 0.3}
    r = calculate(
        bulk('Sn', 'diamond', a=6.489), 'topology', engine, soc=True, kpts=[kpts] * 3, options=options
    )
    t = r['topology']
    assert t['nu'] == t['nu_flow'] == [1, 0, 0, 0] and t['z4'] % 2 == 1
    assert [p['odd'] for p in t['planes']] == [1, 0, 0, 0] and r['gap']['metal']


@pytest.mark.parametrize('goal', ['optics', 'tddft'])
def test_the_response_starts_from_the_potential_of_tb09(work, si, goal):
    """GPAW cannot read a TB09 ground state of its older code, and with GPAW's own mixing this one never settles."""
    more = (
        {'options': {'kernels': ['RPA'], 'nbands': 16, 'ecut_resp': 30, 'omegamax': 30}}
        if goal == 'tddft'
        else {}
    )
    r = run(si, goal, 'gpaw', functional='TB09', ecut=300, kpts=[4, 4, 4], **more)
    assert r['results']['gap']['gap'] == pytest.approx(1.40, abs=0.03)
    if goal == 'optics':  # three ways of handing the ground state over gave 14.284
        assert r['results']['optics']['directions']['x']['eps1'][0] == pytest.approx(14.3, abs=0.5)


def test_gw_opens_the_gap(work, si):
    options = {'points': 'edges', 'ecut_gw': 40, 'extrapolate': False, 'npoints': 20}
    r = calculate(si, 'gw', 'gpaw', kpts=[2, 2, 2], options=options)
    g = r['gw']['points'][0]
    m = r['gw']['nocc'] - r['gw']['bands'][0]
    # Gamma, measured shift 0.8 eV
    assert 0.4 < g['gw'][m] - g['gw'][m - 1] - (g['dft'][m] - g['dft'][m - 1]) < 1.2
    assert all(0.6 < z < 0.95 for z in g['Z'])


def test_coupling_of_a_metal(work):
    """Coupling summed over the modes and integrated over the Eliashberg function: two programs, one number."""
    sr = bulk('Sr', 'fcc', a=6.08)
    options = {'qgrid': [2, 2, 2], 'fermi_factor': 2}
    r = calculate(sr, 'tc', 'qe', ecut=420, kpts=[4, 4, 4], smearing=0.27, conv=1e-7, options=options)
    c = r['coupling']
    assert [m['weight'] for m in c['modes']] == [1, 4, 3]
    s = superconductivity.summary(c)
    assert 0 < s['lam'] < 2 and s['lam'] == pytest.approx(s['direct'], rel=0.4)
    assert r['phonons_ready'] and c['pressure_GPa'] is not None  # not small: the cutoff is low


def test_a_fermi_surface_does_not_depend_on_the_program(work):
    """Body-centred cubic strontium: two electrons, as many holes in the first band as electrons in the second."""
    at = bulk('Sr', 'bcc', a=4.84)
    found = []
    for engine, ecut in (('gpaw', 300), ('qe', 420)):
        x = run(at, 'scf', engine, kpts=[10, 10, 10], ecut=ecut, smearing=0.1)['extra']['fermi']
        a, b = x['sheets'][:2]
        assert (b['band'] - a['band'], a['kind']) == (1, 'holes')
        assert 1 - a['filled'] == pytest.approx(sum(s['filled'] for s in x['sheets'][1:]), abs=1e-3)
        found.append(x)
    a, b = found
    assert a['plasma_eV'] == pytest.approx(b['plasma_eV'], rel=0.05)
    assert a['speed'] == pytest.approx(b['speed'], rel=0.05) and a['dos'] == pytest.approx(b['dos'], rel=0.1)


@pytest.mark.parametrize('engine', ['gpaw', 'qe'])
@pytest.mark.parametrize(
    ('goal', 'options'), [('eos', {'npoints': 5}), ('elastic', {}), ('phonons', {'supercell': [2, 2, 2]})]
)
def test_every_goal_asks_more_k_points_of_a_metal(work, si, goal, options, engine):
    """These goals show no gap, and their k-points were once judged as if every crystal were an insulator."""
    settings = {'engine': engine, 'ecut': {'gpaw': 200, 'qe': 420}[engine], 'options': options}
    limit = {}
    for name, at in (('Sr', bulk('Sr', 'bcc', a=4.84)), ('Si', si)):
        r = run(at, goal, kpts=[4, 4, 4], smearing=0.1, fmax=0.05, **settings)
        assert r['results']['metal'] is (name == 'Sr')
        text = next(t['text'] for t in r['trust'] if t['title'] == 'k-point spacing')
        limit[name] = float(re.search(r'; ([\d.]+) or less', text)[1])
    assert limit['Sr'] < 0.75 * limit['Si']


def test_iron_is_a_ferromagnet(work):
    p = {'kpts': [8, 8, 8], 'smearing': 0.1, 'spin': True, 'options': {'most': 2}}
    d = run(bulk('Fe', a=2.866), 'magnetic', 'gpaw', **p)
    x = d['extra']['magnetic']
    assert x['kind'] == 'ferromagnet' and x['moment']['Fe'] == pytest.approx(2.2, abs=0.25)
    assert x['T']['spherical'] > 300
    assert {'gpaw.txt', 'gpaw_2.txt'} <= {f['name'] for f in d['files']}


def test_salt_is_stable(work):
    """Rock salt against sodium and chlorine gas. PBE gives -1.85 eV per atom; measured: -2.13."""
    at = bulk('NaCl', 'rocksalt', a=5.64)
    d = run(at, 'stability', 'gpaw', kpts=[4, 4, 4], ecut=350, options={'most': 1})
    x = d['extra']['stability']
    assert [p['name'] for p in x['phases'][:3]] == ['This material', 'Na', 'Cl2 molecule']
    assert x['phases'][0]['formation'] == pytest.approx(-1.855, abs=0.03)
    assert x['reaction'] == 'NaCl → Na + 1/2 Cl2' and x['phases'][2]['fmax'] < 0.06
    page = next(s for s in d['sections'] if s['id'] == 'stability')
    assert page['items'][0]['value'] == 'Stable'


def test_a_struck_nucleus_shakes_electrons_loose(work):
    """Silicon on a tiny grid. The whole field gives a quarter of the published formula, as in exploration/physics (section 6)."""
    d = run(bulk('Si', a=5.431), 'migdal', 'gpaw', kpts=[2, 2, 2], options={'gap_target': 1.17, 'w_max': 15})
    x = d['extra']['migdal']
    assert x['gap'] == pytest.approx(1.17, abs=1e-6)
    assert x['factor']['Si'] == pytest.approx(4.2, abs=0.8)


def test_the_electrons_of_sodium_swing(work):
    """One nearly free electron per atom: 6.0 eV from the density alone, 5.7 eV measured. The surface swings slower by the root of two."""
    options = {'lines': 1, 'omegamax': 20, 'eta': 0.2, 'ecut_resp': 30, 'empty_energy': 30}
    d = run(bulk('Na', 'bcc', a=4.23), 'plasmon', 'gpaw', kpts=[8, 8, 8], smearing=0.2, options=options)
    x = d['extra']['plasmon']
    assert x['plasmon'] and x['E'] == pytest.approx(5.85, abs=0.25)
    line = x['lines'][0]
    assert line['name'] == '110' and len(line['rows']) > 4
    alive = [v['E'] for v in line['rows'] if v['plasmon'] and v['q'] > 0]
    assert alive == sorted(alive) and line['end'][1] < 1.6
    peaks = {c['shape']: c['peak'] for c in x['shapes']['curves']}
    # the shapes follow from the response at exactly zero momentum, which lies higher on this coarse grid
    assert peaks['surface'] == pytest.approx(x['at_rest'] / 2**0.5, rel=0.03)
    assert not x['halo']['possible'] and not x['halo']['estimate']


def test_the_edge_of_graphene(work):
    """The orbitals of a layer stay on their atoms although waves of the vacuum lie between its empty bands, and its zigzag edge has a state of its own."""
    at = graphene(vacuum=5)
    at.pbc = True
    r = run(at, 'edges', 'gpaw', kpts=[6, 6, 1], smearing=0.1, options={'wkpts': [6, 6, 1]})['results']
    w = r['wannier']
    assert w['num_wann'] == 8 and w['window']['left_out'] > 0.1
    assert max(f['spread'] for f in w['functions']) < 6
    assert [x['name'] for x in r['edges']] == ['zigzag', 'armchair']


@pytest.mark.parametrize('engine', ['gpaw', 'qe'])
def test_orbitals_for_filled_and_empty_bands(work, si, engine):
    options = {'bands': 'all', 'wkpts': [4, 4, 4], 'npoints': 30, 'keep': True}
    w = run(si, 'wannier', engine, kpts=[4, 4, 4], options=options)['results']['wannier']
    assert w['num_wann'] == 8 and w['orbitals'] == 8
    # four on either atom, within a third of a bond and inside the box the atoms were moved to
    atoms = around_origin(si).positions
    d = np.linalg.norm(np.array(w['centres'])[:, None] - atoms, axis=2)
    assert np.sort(d.argmin(axis=1)).tolist() == [0] * 4 + [1] * 4 and d.min(axis=1).max() < 0.85
    assert max(w['spreads']) < 4
    assert w['grid_error_meV'] < 1 and w['path_error_meV']['rms'] < 130


@pytest.mark.parametrize('engine', ['gpaw', 'builtin'])
def test_how_charge_moves_in_silicon(work, engine):
    """Two programs that find the bands between the k-points in different ways."""
    r = run(bulk('Si', a=5.431), 'transport', engine, cores=2, ecut=400, kpts=[4, 4, 4])
    x = r['results']['transport']
    assert x['conduction']['valleys'] == 6 and x['gap'] == pytest.approx(0.57, abs=0.04)
    light, _, heavy = x['conduction']['masses']
    assert light == pytest.approx(0.193, abs=0.004) and heavy == pytest.approx(0.95, abs=0.03)
    assert next(t for t in r['trust'] if t['title'] == 'Number of electrons')['level'] == 'ok'
    # in a cubic crystal charge moves equally well in all directions
    for part in x['parts']:
        v = np.sum(part['v2'], axis=1)
        assert v[:3] == pytest.approx(v[0], rel=1e-6) and np.abs(v[3:]).max() < 1e-6 * v[0]
