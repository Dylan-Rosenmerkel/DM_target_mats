"""Short calculations with the real programs, checked against numbers that no setting can change. Skipped where a program is missing."""

import os
import subprocess
import sys

import pytest
from ase.build import bulk, molecule
from test_results import check_dos

from studio import config, runner, superconductivity, workflow
from studio import structures as S


def calculate(at, goal, engine, **params):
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
    job = {'name': 'test', 'goal': goal, 'structure': S.to_dict(at), 'params': p, 'cores': 1, 'expert': True}
    jid = runner.create(*workflow.prepare(job), start=False)
    subprocess.run(
        [sys.executable, '-m', 'studio.runner', runner.folder(jid)],
        cwd=os.path.dirname(config.EXAMPLES),
        timeout=300,
    )
    r = workflow.results(jid)
    assert r['state']['status'] == 'done', r['state']
    return r['results']


def test_dos_of_a_crystal(work, gaas):
    check_dos(calculate(gaas, 'dos', 'gpaw'), 8)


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
    d = runner.folder(workflow.listing()[0]['id'])
    with open(os.path.join(d, 'gpaw.txt')) as f:
        assert re.search(r'Number of symmetries: 6\n', f.read())


def test_pbe_from_its_parts_in_libxc_is_pbe(work, si):
    """The totals differ by a constant 0.5 meV of the frozen cores; the energy of a stretch and the gap must not."""
    stretched = si.copy()
    stretched.set_cell(1.03 * si.cell, scale_atoms=True)
    parts = {'functional': 'libxc', 'xc': ['GGA_X_PBE', 'GGA_C_PBE']}
    R = [[calculate(at, 'scf', 'gpaw', **p) for at in (si, stretched)] for p in ({}, parts)]
    a, b = (x[1]['energy_eV'] - x[0]['energy_eV'] for x in R)
    assert abs(a - b) < 2e-5
    assert abs(R[0][0]['gap']['gap'] - R[1][0]['gap']['gap']) < 1e-3


def test_grey_tin_is_topological(work):
    """The one crystal with the diamond structure whose bands are inverted; silicon and germanium are ordinary."""
    r = calculate(bulk('Sn', 'diamond', a=6.489), 'topology', 'gpaw', kpts=[4, 4, 4])
    assert r['topology']['nu'] == [1, 0, 0, 0]


def test_gw_opens_the_gap(work, si):
    options = {'points': 'edges', 'ecut_gw': 40, 'extrapolate': False, 'npoints': 20}
    r = calculate(si, 'gw', 'gpaw', kpts=[2, 2, 2], options=options)
    g = r['gw']['points'][0]
    m = r['gw']['nocc'] - r['gw']['bands'][0]
    assert (
        0.4 < g['gw'][m] - g['gw'][m - 1] - (g['dft'][m] - g['dft'][m - 1]) < 1.2
    )  # Gamma, measured shift 0.8 eV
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
