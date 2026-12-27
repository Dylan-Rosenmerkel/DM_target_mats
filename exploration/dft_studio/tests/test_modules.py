"""The JavaScript of the interface: which module takes what from which other one."""

import glob
import os
import re

from studio import server

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = r'(?:const|let|class|(?:async )?function\*?) +([\w$]+)'


def text(path):
    with open(path, encoding='utf-8') as f:
        return f.read()


MODULES = {os.path.basename(p): text(p) for p in glob.glob(os.path.join(server.STATIC, 'js', '*.js'))}
TAKEN = {
    file: {
        other: [n.strip() for n in names.split(',') if n.strip()]
        for names, other in re.findall(r"^import (?:\{([^}]*)\} from )?'\./([\w.]+)';$", js, re.M)
    }
    for file, js in MODULES.items()
}
GIVEN = {file: re.findall(rf'^export {NAME}', js, re.M) for file, js in MODULES.items()}


def test_a_module_takes_only_what_another_one_gives():
    """A browser refuses the whole page when one name is missing."""
    lacking = [
        (file, other, n)
        for file, uses in TAKEN.items()
        for other, names in uses.items()
        for n in names
        if n not in GIVEN.get(other, ())
    ]
    assert lacking == []
    assert sum(map(len, GIVEN.values())) > 200
    for file, js in MODULES.items():
        lines = re.findall(r"^(?:import .*'\./|import \{$|export )", js, re.M)
        assert len(lines) == len(TAKEN[file]) + len(GIVEN[file]), file + ' imports or exports in another way'


def test_no_module_needs_itself():
    """Without circles every module finds the others ready when it starts, and one can read them from the bottom up."""
    done, order = set(), []

    def visit(file, way):
        assert file not in way, 'in a circle: ' + ' '.join([*way, file])
        if file not in done:
            for other in TAKEN[file]:
                visit(other, [*way, file])
            done.add(file)
            order.append(file)

    visit('start.js', [])
    assert sorted(order) == sorted(MODULES), 'a module that nothing brings in'


def test_a_name_is_given_once_and_for_a_reason():
    """The demo in one file puts all modules into one script, where the names they export stand side by side (preview.cjs)."""
    given = [n for names in GIVEN.values() for n in names]
    assert sorted(set(given)) == sorted(given)
    taken = {n for uses in TAKEN.values() for names in uses.values() for n in names}
    tests = '\n'.join(
        text(p) for p in [*glob.glob(os.path.join(HERE, '*.cjs')), os.path.join(HERE, '..', 'preview.cjs')]
    )
    assert [n for n in given if n not in taken and not re.search(rf'\b{re.escape(n)}\b', tests)] == []
