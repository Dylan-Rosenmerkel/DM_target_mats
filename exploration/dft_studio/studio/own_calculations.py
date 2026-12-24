'''Calculations that a person adds: one Python file each, in the folder own/calculations.

    """Work function

    The energy that takes an electron out of a surface. For a slab with empty space above it.
    """

    OPTIONS = {'points': {'name': 'Number of points', 'value': 5}}

    def run(atoms, attach, options, progress):
        calc = attach(atoms)                      # GPAW with the functional, cutoff and k-points chosen on the page
        energy = atoms.get_potential_energy()
        return {'numbers': [['Energy', energy, 'eV']]}

Studio reads the name, the explanation and the options from the text of the file and never runs it itself. It runs where every calculation
runs: in the folder of a job, with GPAW, started by the user. What run() returns becomes the page of the run, see SHAPE.'''

import ast
import os
import re

from . import own

GROUP = 'own'
ARGUMENTS = ('atoms', 'attach', 'options', 'progress')
SHAPE = {
    'numbers': 'list of [name, value, unit]',
    'curves': 'list of {title, x, y, xlabel, ylabel}; y is a list, or {name: list} for several lines',
    'tables': 'list of {title, columns, rows}',
    'notes': 'list of sentences',
}

TEMPLATE = '''"""{name}

{what}
"""

import numpy as np

# Fields on the page. With 'choices': [...] a field becomes a menu; True or False makes a box to tick.
OPTIONS = {{
    'points': {{'name': 'Number of points', 'value': 5, 'help': 'More points give a smoother curve.'}},
    'largest': {{'name': 'Largest strain (%)', 'value': 2.0}},
}}

RUNS = 5  # about how many ground states are computed; only for the estimate of the time


def run(atoms, attach, options, progress):
    """atoms: the crystal, an Atoms object of ASE.
    attach(atoms): gives a crystal a GPAW calculator with the functional, cutoff and k-points of the page, and returns it.
        attach(atoms, kpts=(8, 8, 8)) changes a setting for this one.
    options: the fields above.
    progress(share, text): moves the bar on the page; share between 0 and 1."""
    strains = np.linspace(-options['largest'], options['largest'], options['points'])
    energies, gaps = [], []
    for i, strain in enumerate(strains):
        progress(i / len(strains), f'Strain {{strain:+.2f}} %')
        stretched = atoms.copy()
        stretched.set_cell(atoms.cell * (1 + strain / 100), scale_atoms=True)
        calc = attach(stretched)
        energies.append(stretched.get_potential_energy())
        homo, lumo = calc.get_homo_lumo()
        gaps.append(lumo - homo)

    slope = np.polyfit(strains / 100, gaps, 1)[0]
    return {{
        'numbers': [
            ['Gap without strain', np.interp(0, strains, gaps), 'eV'],
            ['Change of the gap with strain', slope / 100, 'eV per %'],
        ],
        'curves': [
            {{'title': 'Gap', 'x': strains, 'y': gaps, 'xlabel': 'Change of every length (%)', 'ylabel': 'Gap (eV)'}},
        ],
        'tables': [
            {{'title': 'Every point', 'columns': ['Strain (%)', 'Energy (eV)', 'Gap (eV)'], 'rows': list(zip(strains, energies, gaps))}},
        ],
        'notes': ['The whole crystal is stretched by the same amount in every direction.'],
    }}
'''

# the end of the job script
MAIN = '''

def plain(x):
    """Numbers, lists and texts as JSON knows them."""
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [plain(v) for v in x]
    if isinstance(x, (np.generic,)):
        x = x.item()
    if isinstance(x, complex):
        raise TypeError('run() returned a complex number; return its real part or its size.')
    if isinstance(x, float) and not np.isfinite(x):
        return None
    if x is None or isinstance(x, (bool, int, float, str)):
        return x
    raise TypeError(f'run() returned {type(x).__name__}, which has no place on a page: use numbers, texts, lists and arrays')


def checked(out):
    """What run() returned, made plain and with its parts complete."""
    if not isinstance(out, dict) or not set(out) & {'numbers', 'curves', 'tables', 'notes'}:
        raise TypeError("the function must return a dictionary with some of 'numbers', 'curves', 'tables', 'notes'")
    out = plain(out)
    for row in out.get('numbers', []):
        if len(row) not in (2, 3):
            raise TypeError(f'each entry of numbers is [name, value, unit]; this one is {row}')
    for c in out.get('curves', []):
        lines = c['y'] if isinstance(c['y'], dict) else {'': c['y']}
        for name, y in lines.items():
            if len(y) != len(c['x']):
                raise ValueError(f'curve {c.get("title", "")} {name}: {len(c["x"])} values of x but {len(y)} of y')
    return out


# ---- the calculation itself is in calculation.py
import calculation

OPTIONS = {options!r}
found = calculation.run(atoms, attach, OPTIONS, lambda share, text: progress(round(100 * min(max(share, 0), 1)), 100, text))
save(own=checked(found))
'''


def goal_id(name):
    return own.slug(name).replace('-', '_')


def read(text):
    """What a file says about itself, without running it: {name, what, options, runs}. Raises ValueError with the line that is wrong."""
    try:
        tree = ast.parse(text)
    except SyntaxError as e:
        raise ValueError(f'Line {e.lineno}: {e.msg}.') from None
    doc = (ast.get_docstring(tree) or '').strip()
    if not doc:
        raise ValueError(
            'The file starts with a text in triple quotes: the name on the first line, then what it computes.'
        )
    name, _, what = doc.partition('\n')
    options, found, runs = {}, None, 1
    for node in tree.body:
        if isinstance(node, ast.Assign) and [getattr(t, 'id', '') for t in node.targets] == ['OPTIONS']:
            try:
                options = _options(ast.literal_eval(node.value))
            except (ValueError, TypeError, SyntaxError) as e:
                raise ValueError(f'Line {node.lineno}: OPTIONS: {e}.') from None
        if isinstance(node, ast.Assign) and [getattr(t, 'id', '') for t in node.targets] == ['RUNS']:
            runs = getattr(node.value, 'value', None)
            if not isinstance(runs, (int, float)) or runs <= 0:
                raise ValueError(
                    f'Line {node.lineno}: RUNS is a number: about how many ground states are computed.'
                )
        if isinstance(node, ast.FunctionDef) and node.name == 'run':
            found = node
    if found is None:
        raise ValueError(f'The file needs a function run({", ".join(ARGUMENTS)}).')
    if len(found.args.args) != len(ARGUMENTS):
        raise ValueError(f'Line {found.lineno}: run takes four arguments: {", ".join(ARGUMENTS)}.')
    if not any(isinstance(x, ast.Return) and x.value for x in ast.walk(found)):
        raise ValueError(f'Line {found.lineno}: run must return a dictionary with the results.')
    return {'name': name.strip()[:80], 'what': ' '.join(what.split()), 'options': options, 'runs': runs}


def _options(x):
    """OPTIONS in full: {key: {name, value, help, choices}}. A bare value stands for {'value': value}."""
    if not isinstance(x, dict):
        raise ValueError('it must be a dictionary')
    out = {}
    for k, v in x.items():
        v = v if isinstance(v, dict) else {'value': v}
        if 'value' not in v or not isinstance(v['value'], (int, float, str, bool)):
            raise ValueError(f'{k} needs a value to start with: a number, a text, True or False')
        choices = v.get('choices')
        if choices is not None and v['value'] not in choices:
            raise ValueError(f'the value of {k} is not among its choices')
        out[str(k)] = {
            'name': str(v.get('name') or str(k).replace('_', ' ').capitalize()),
            'value': v['value'],
            'help': str(v.get('help') or ''),
            **({'choices': list(choices)} if choices is not None else {}),
        }
    return out


def chosen(options, given):
    """The values for run(): those of the page, of the same kind as the ones in the file."""
    out = {}
    for k, o in options.items():
        v, start = (given or {}).get(k), o['value']
        if v is None or v == '':
            v = start
        try:
            v = (
                bool(v)
                if isinstance(start, bool)
                else type(start)(v)
                if not isinstance(start, float)
                else float(v)
            )
        except (TypeError, ValueError):
            raise ValueError(
                f'{o["name"]} needs {"a number" if isinstance(start, (int, float)) else "a text"}.'
            ) from None
        if o.get('choices') and v not in o['choices']:
            raise ValueError(f'{o["name"]} must be one of {", ".join(map(str, o["choices"]))}.')
        out[k] = v
    return out


def path(i):
    return own.path('calculation', i, '.py')


def text(i):
    with open(path(i), encoding='utf-8') as f:
        return f.read()


def current(i):
    """The saved file, or None when it was deleted."""
    return text(i) if os.path.exists(path(i)) else None


def store(source, replaces=None):
    """Check and save a file; its place in the folder follows from its name. Returns the entry of the menu."""
    about = read(source)
    i = goal_id(about['name'])
    if i != replaces and os.path.exists(path(i)):
        raise ValueError(
            'You already have a calculation with this name. Change the first line, or edit the old one.'
        )
    os.makedirs(own.folder('calculation'), exist_ok=True)
    with open(path(i), 'w', encoding='utf-8') as f:
        f.write(source if source.endswith('\n') else source + '\n')
    if replaces and replaces != i:
        own.remove('calculation', replaces, '.py')
    return goal(i)


def goal(i):
    """The entry of a file in the menu of questions."""
    about = read(text(i))
    first = re.split(r'(?<=[.?!]) ', about['what'])[0]
    return {
        'id': i,
        'group': GROUP,
        'name': about['name'],
        'icon': 'own',
        'q': about['name'],
        'what': about['what'] or 'Your own calculation.',
        'short': first,
        'options': about['options'],
        'runs': about['runs'],
        'own': True,
    }


def goals():
    """Every file that can be used, by name, and {file name: reason} for the others."""
    d = own.folder('calculation')
    good, bad = [], {}
    for name in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if name.startswith('own_') and name.endswith('.py'):
            try:
                good.append(goal(name[:-3]))
            except (ValueError, OSError) as e:
                bad[name] = str(e)
    return good, bad


# ---------------------------------------------------------------- the page of a run
def sections(job, r, extra):
    """The numbers on the page. Curves, tables and notes are drawn from extra['own']."""
    x = r.get('own')
    if not x:
        return []
    from .analysis import item

    extra['own'] = {k: x.get(k) or [] for k in ('curves', 'tables', 'notes')}
    numbers = [item(n[0], n[1], n[2] if len(n) > 2 else '') for n in x.get('numbers') or []]
    return [{'id': 'own', 'title': job.get('title') or 'Results', 'items': numbers}]


def headline(r):
    """The first number, for lists."""
    n = next((n for n in (r.get('own') or {}).get('numbers') or [] if isinstance(n[1], (int, float))), None)
    return f'{n[0]} {n[1]:.4g} {n[2] if len(n) > 2 else ""}'.strip() if n else None


def tables(r, row, T):
    x = r.get('own') or {}

    def cell(v):
        return '"' + v.replace('"', '""') + '"' if isinstance(v, str) and re.search(r'[",\n]', v) else v

    for k, c in enumerate(x.get('curves') or [], 1):
        y = c['y'] if isinstance(c['y'], dict) else {c.get('ylabel') or 'y': c['y']}
        T[f'curve{k}'] = '\n'.join(
            [row(*map(cell, [c.get('xlabel') or 'x', *y]))] + [row(*v) for v in zip(c['x'], *y.values())]
        )
    for k, t in enumerate(x.get('tables') or [], 1):
        T[f'table{k}'] = '\n'.join(row(*map(cell, v)) for v in [t.get('columns') or [], *t['rows']])
