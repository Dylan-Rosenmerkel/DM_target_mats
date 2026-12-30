"""The import lines that Studio writes into job scripts."""

import ast
import importlib

import pytest

from studio.engines import gpaw, import_lines


def test_lines_follow_from_the_names():
    text = 'def f(x):\n    return np.sqrt(x) + brentq(g, 0, 1) + Model(x)\n\n\ndef g(x):\n    json = x\n    return json - time.time()'
    assert import_lines.lines(text) == (
        'import time\n\nimport numpy as np\nfrom scipy.optimize import brentq\nfrom learned_forces import Model'
    )
    assert import_lines.lines('x = json.dumps(1)') == 'import json'


def test_what_the_script_has_is_not_imported_again():
    assert import_lines.missing('import numpy as np\nbrentq = 1\nprint(np.pi, brentq, expit)') == {'expit'}
    # a name that only one function knows is unknown to the others
    assert import_lines.missing('def f():\n    brentq = 1\n    return brentq\n\n\nprint(brentq)') == {
        'brentq'
    }
    assert not import_lines.missing(
        'class A:\n    x = [i for i in range(3)]\n\n    def f(self, a=len(x)):\n        return a'
    )


def test_a_name_from_nowhere_is_refused():
    with pytest.raises(ValueError, match='"spin_orbit"'):
        import_lines.lines('def f(calc):\n    return spin_orbit(calc)')


def test_places_of_an_older_gpaw():
    text = import_lines.lines('gaunt, Y, np, world')
    assert text.endswith(
        '\ntry:\n    from gpaw.sphere.gaunt import gaunt\n    from gpaw.sphere.spherical_harmonics import Y\n'
        'except ImportError:  # GPAW 25\n    from gpaw.gaunt import gaunt\n    from gpaw.spherical_harmonics import Y'
    )
    assert 'from gpaw.mpi import world' in text


def test_places_of_another_program():
    elsewhere = {'world': 'ase.parallel', 'found': 'planewave.atoms'}
    text = import_lines.lines('world, found, Atoms', elsewhere, ['import phono3py  # after phonopy'])
    assert text == (
        'import phono3py  # after phonopy\nfrom ase import Atoms\nfrom ase.parallel import world\nfrom planewave.atoms import found'
    )


OWN = [module for module in import_lines.PARTS if module in import_lines.COPIED]


@pytest.mark.parametrize('module', [m for m in import_lines.PARTS if m not in OWN])
def test_every_name_exists(module):
    """In the programs that are installed here."""
    pytest.importorskip(module.split('.')[0])
    found = importlib.import_module(module)
    for part in import_lines.PARTS[module].split(', '):
        assert hasattr(found, part.split(' as ')[0]), part


@pytest.mark.parametrize('module', OWN)
def test_every_name_of_a_copied_module_exists(module):
    text = gpaw.modules(f'from {module} import x')[f'{module}.py']
    tree = ast.parse(text).body
    names = {x.name for x in tree if isinstance(x, (ast.FunctionDef, ast.ClassDef))}
    names |= {y.id for x in tree if isinstance(x, ast.Assign) for y in x.targets if isinstance(y, ast.Name)}
    assert set(import_lines.PARTS[module].split(', ')) <= names
