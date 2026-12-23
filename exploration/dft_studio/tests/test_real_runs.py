"""Short calculations with the real programs, checked against numbers that no setting can change. Skipped where a program is missing."""

import os
import subprocess
import sys

import pytest
from ase.build import molecule
from test_results import check_dos

from studio import config, runner, workflow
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
