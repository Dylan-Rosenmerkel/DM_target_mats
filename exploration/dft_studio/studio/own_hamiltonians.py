'''Hamiltonians that a person writes: one Python file each, in the folder own/hamiltonians.

    """Zeeman field

    A field on the spins of a finished run.
    """

    OPTIONS = {'field': {'name': 'Field (eV)', 'value': 0.05, 'range': [0, 0.5]}}

    def change(h, options):                 # h: the model of a finished run, see hamiltonian.py
        h.zeeman((0, 0, options['field']))

A file has one of two functions: build(options) makes a model from nothing and returns it, change(h, options) starts from the Wannier functions of a run.
results(h, options) is allowed besides: what it returns is drawn on the page of the run, see SHAPE in own_calculations.py.

Studio reads the name and the options from the text of the file. The file itself runs in a process of its own, never inside the server: for a moment
while somebody looks at the bands and moves the sliders (look), and in the folder of a job for everything else.'''

import ast
import functools
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import threading

import numpy as np
from scipy import linalg

from . import ROOT, config, models, own, own_calculations, runner
from . import structures as S
from .files import fingerprint, read_json, read_text
from .hamiltonian import LAYOUT, Hamiltonian

GOAL = 'hamiltonian'
KIND = 'hamiltonian'
FILE = 'model.npz'
LIMIT = 60  # seconds that a file may take while somebody waits for the picture
LARGEST = 700  # orbitals of a chain with two ends
GALLERY = os.path.join(ROOT, 'studio', 'hamiltonians')

MAIN = '''"""{title}: builds the Hamiltonian of own_model.py and saves it as model.npz. Written by DFT Studio.

Run it again:   python3 model.py   (needs numpy)"""
import itertools
import json
import os
import sys
import time
import traceback

import numpy as np

from hamiltonian import Hamiltonian

OPTIONS = {options!r}
VARY = {vary!r}                 # options to go through, one or two: [{{'key', 'from', 'to', 'points'}}]
START = time.time()


def make(options):
    if os.path.exists('base.npz'):
        h = Hamiltonian.load('base.npz')
        new = own_model.change(h, options)
        h = h if new is None else new
    else:
        h = own_model.build(options)
    if not isinstance(h, Hamiltonian):
        raise TypeError(f'the function must return the Hamiltonian; it returned {{type(h).__name__}}')
    return h


def progress(done, total, label):
    with open('progress.tmp', 'w') as f:
        json.dump({{'done': done, 'total': total, 'label': label, 'time': time.time()}}, f)
    os.replace('progress.tmp', 'progress.json')


def number(f):
    """A number, or None where the question has no answer: a gap that closes, bands that are filled in part."""
    try:
        x = f()
    except (ValueError, np.linalg.LinAlgError):
        return None
    return None if x is None or not np.isfinite(x) else float(x)


def invariant(h):
    """The number that sorts the insulators of this kind, and its name. Which one it is can change on the way: a magnet has a Chern number."""
    if len(h.axes) == 2 and h.reversal() is not True:
        return number(h.chern), 'chern'
    if len(h.axes) == 2 and h.turn is not None:
        return number(h.z2), 'z2'
    if len(h.axes) == 1:
        return number(h.centre), 'ends' if h.paired else 'centre'
    if len(h.axes) == 3 and h.turn is not None and h.reversal():
        return number(lambda: (h.z2(0) + h.z2(0.5)) % 2), 'strong'
    return None, None


def vary():
    """The gap, and the number that sorts insulators, for every value."""
    axes = [np.linspace(v['from'], v['to'], v['points']) for v in VARY]
    size, rows = int(np.prod([len(a) for a in axes])), []
    for i, values in enumerate(itertools.product(*axes)):
        progress(i, size, 'Going through the values')
        h = make({{**OPTIONS, **{{v['key']: type(OPTIONS[v['key']])(x) for v, x in zip(VARY, values)}}}})
        gap = number(h.gap)
        rows.append([gap, *(invariant(h) if gap is not None and gap > h.closed() else (None, None))])
    return {{'axes': [a.tolist() for a in axes], **{{k: [r[i] for r in rows] for i, k in enumerate(('gap', 'number', 'kind'))}}}}


{plain}

if __name__ == '__main__':
    try:
        import own_model                     # the file of the person

        h = make(OPTIONS)
        h.save('model.npz', short='--look' not in sys.argv and h.n > 40)
        out = {{}}
        if '--look' not in sys.argv:
            if hasattr(own_model, 'results'):
                progress(0, 1, 'Your own results')
                out['own'] = checked(own_model.results(h, OPTIONS))
            if VARY:
                out['vary'] = vary()
        with open('model.json', 'w') as f:
            json.dump(out, f)
    except Exception as e:
        lines = [x.lineno for x in traceback.extract_tb(e.__traceback__) if os.path.basename(x.filename) == 'own_model.py']
        if isinstance(e, SyntaxError):
            lines = [e.lineno]
        with open('problem.json', 'w') as f:
            json.dump({{'line': lines[-1] if lines else None, 'kind': type(e).__name__, 'text': str(e)}}, f)
        raise
'''


# ---------------------------------------------------------------- the file
def read(text):
    """What a file says about itself, without running it: {name, what, options, base: whether it changes the model of a run}. Raises ValueError with
    the line that is wrong."""
    try:
        tree = ast.parse(text)
    except SyntaxError as e:
        raise ValueError(f'Line {e.lineno}: {e.msg}.') from None
    name, _, what = (ast.get_docstring(tree) or '').strip().partition('\n')
    if not name:
        raise ValueError(
            'The file starts with a text in triple quotes: the name on the first line, then what it describes.'
        )
    options, functions = {}, {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and [getattr(t, 'id', '') for t in node.targets] == ['OPTIONS']:
            try:
                options = _options(ast.literal_eval(node.value))
            except (ValueError, TypeError, SyntaxError) as e:
                raise ValueError(f'Line {node.lineno}: OPTIONS: {e}.') from None
        if isinstance(node, ast.FunctionDef):
            functions[node.name] = node
    if ('build' in functions) == ('change' in functions):
        raise ValueError(
            'The file needs one of two functions: build(options) for a model from nothing, or change(h, options) for one that starts from a run.'
        )
    for f, arguments in (('build', ['options']), ('change', ['h', 'options']), ('results', ['h', 'options'])):
        if f in functions and len(functions[f].args.args) != len(arguments):
            raise ValueError(f'Line {functions[f].lineno}: write it as {f}({", ".join(arguments)}).')
    if 'build' in functions and not any(
        isinstance(x, ast.Return) and x.value for x in ast.walk(functions['build'])
    ):
        raise ValueError(f'Line {functions["build"].lineno}: build must return the Hamiltonian.')
    return {
        'name': name.strip()[:80],
        'what': ' '.join(what.split()),
        'options': options,
        'base': 'change' in functions,
    }


def _options(x):
    """Like those of a calculation, with 'range': [least, most] for a slider. 'whole' marks those that take whole numbers only."""
    out = own_calculations._options(x)
    for k, v in x.items():
        start = out[k]['value']
        if isinstance(start, int) and not isinstance(start, bool):
            out[k]['whole'] = True
        limits = v.get('range') if isinstance(v, dict) else None
        if limits is None:
            continue
        if not (
            isinstance(limits, (list, tuple))
            and len(limits) == 2
            and all(isinstance(a, (int, float)) for a in limits)
        ):
            raise ValueError(f'the range of {k} is written as [least, most]')
        if isinstance(start, (bool, str)):
            raise ValueError(f'{k} has a range but its value is not a number')
        if not limits[0] <= start <= limits[1] or limits[0] == limits[1]:
            raise ValueError(f'the value of {k} lies outside its range')
        out[k]['range'] = [float(a) for a in limits]
    return out


# what an empty page starts from: [builds a model, changes a run]
TEMPLATE = [
    '''"""My lattice

What it describes, in a sentence or two.
"""

from hamiltonian import Hamiltonian

# one line per slider: the name on the page, the value it starts with and, if it should be a slider, its range
OPTIONS = {
    'hop': {'name': 'Between neighbours (eV)', 'value': -1.0, 'range': [-3, 0]},
    'step': {'name': 'Energy of A above B (eV)', 'value': 0.5, 'range': [-3, 3]},
}


def build(options):
    # two vectors: a layer. Lengths in angstrom, places as fractions of the vectors, energies in eV
    h = Hamiltonian([[4.0, 0], [0, 4.0]], [('A', (0, 0)), ('B', (0.5, 0.5))])
    h.onsite(options['step'] / 2, 'A').onsite(-options['step'] / 2, 'B')

    # every pair of orbitals up to `reach` apart; d is the vector from a to b
    h.pairs(lambda d, a, b: options['hop'], reach=3.0)
    return h
''',
    '''"""My change

What is added to the bands of a finished run, in a sentence or two.
"""

import numpy as np

# one line per slider: the name on the page, the value it starts with and, if it should be a slider, its range
OPTIONS = {
    'strength': {'name': 'Strength (eV)', 'value': 0.1, 'range': [-1, 1]},
}


def change(h, options):
    # h is the model of the run: h.names lists its orbitals, h.at where they are, h.H the energies between them
    def step(place):
        """An energy for every orbital from its place (x, y, z in angstrom)."""
        return options['strength'] * np.tanh(place[2])

    h.potential(step)
''',
]


def path(i):
    return own.path(KIND, i, '.py')


def text(i):
    """The file of an entry, or of a model that comes with Studio."""
    p = path(i) if i.startswith('own_') else _gallery(i)
    if not os.path.exists(p):
        raise ValueError('This Hamiltonian does not exist any more.')
    with open(p, encoding='utf-8') as f:
        return f.read()


def store(source, replaces=None):
    """Check and save a file; its place in the folder follows from its name. Returns the entry of the menu."""
    i = own_calculations.goal_id(read(source)['name'])
    if i != replaces and os.path.exists(path(i)):
        raise ValueError(
            'You already have a Hamiltonian with this name. Change the first line, or edit the old one.'
        )
    os.makedirs(own.folder(KIND), exist_ok=True)
    with open(path(i), 'w', encoding='utf-8') as f:
        f.write(source if source.endswith('\n') else source + '\n')
    if replaces and replaces != i:
        own.remove(KIND, replaces, '.py')
    return {'id': i, **read(source), 'own': True}


def entries():
    """Every file that can be used, by name, and {file name: reason} for the others."""
    d = own.folder(KIND)
    good, bad = [], {}
    for name in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if name.startswith('own_') and name.endswith('.py'):
            try:
                good.append({'id': name[:-3], **read(text(name[:-3])), 'own': True})
            except (ValueError, OSError) as e:
                bad[name] = str(e)
    return good, bad


# ---------------------------------------------------------------- those that come with Studio
def _gallery(i):
    if not re.fullmatch(r'[a-z0-9_]{1,40}', i):
        raise ValueError('This is not one of the models of Studio.')
    return os.path.join(GALLERY, i + '.py')


@functools.lru_cache(maxsize=1)
def gallery():
    """The models that come with Studio, in the order of gallery.json: {id, name, what, options, base, tags, picture}. picture: the bands, small."""
    return [
        {'id': x['id'], **read(text(x['id'])), **x} for x in read_json(os.path.join(GALLERY, 'gallery.json'))
    ]


# ---------------------------------------------------------------- the model of a finished run
def bases():
    """The runs whose model can be changed, newest first: [{id, name, formula, orbitals, spin}]."""
    out = []
    for folder in (config.JOBS, config.EXAMPLES):
        for i in os.listdir(folder) if os.path.isdir(folder) else ():
            d = os.path.join(folder, i)
            j = read_json(os.path.join(d, 'job.json')) or {}
            if j.get('goal') not in ('wannier', 'edges', 'berry', GOAL) or not _has_model(d):
                continue
            if (read_json(os.path.join(d, 'state.json')) or {}).get('status') != 'done':
                continue
            plan = (j.get('meta') or {}).get('plan') or {}
            if j['goal'] != GOAL and not plan.get('num_wann', 0) > plan.get('nocc', 0) - plan.get('first', 0):
                continue  # the filled bands alone
            out.append(
                {
                    'id': i,
                    'name': j.get('name'),
                    'formula': j.get('formula'),
                    'created': j.get('created', 0),
                    'spin': bool((j.get('params') or {}).get('soc')),
                }
            )
    return sorted(out, key=lambda x: -x['created'])


def _has_model(d):
    return any(os.path.exists(os.path.join(d, f)) for f in (FILE, 'wannier_hr.dat'))


def model_of(folder):
    """The Hamiltonian of a finished run, with the top of the filled bands, or the Fermi level of a metal, at zero."""
    p = os.path.join(folder, FILE)
    job = read_json(os.path.join(folder, 'job.json')) or {}
    if os.path.exists(p):
        return _to_zero(Hamiltonian.load(p))
    if not os.path.exists(os.path.join(folder, 'wannier_hr.dat')):
        raise ValueError(
            'This run kept no model of its bands. A run of "Wannier functions", "Edges and surfaces" or "Curvature, spin and Hall effects" has one.'
        )
    return _wannier(folder, job)


def _wannier(folder, job):
    from . import curvature

    s, plan = job['structure'], job['meta']['plan']
    m, _ = curvature.from_run(folder, s)
    n = m.n
    h = Hamiltonian.__new__(Hamiltonian)
    R = [tuple(int(v) for v in x) for x in m.T]
    empty = S.empty_axes(S.from_dict(s))
    h.cell, h.n, h.axes = m.cell.copy(), n, tuple(i for i in range(3) if i not in empty)
    h.H = dict(zip(R, m.H.reshape(-1, n, n).copy()))
    h.r = dict(zip(R, m.r.reshape(-1, 3, n, n).astype(complex)))
    h.S = None if m.S is None else dict(zip(R, m.S.reshape(-1, 3, n, n).astype(complex)))
    h.at = np.diagonal(h.r[0, 0, 0], axis1=1, axis2=2).real.T @ np.linalg.inv(h.cell)
    h.names = names_of(folder, s, h.at @ h.cell)
    h.atoms = [(a[0], [float(v) for v in a[1:4]]) for a in s['atoms']]
    h.double, h.pairs_of_spin, h.paired, h.notes = not job['params'].get('soc'), False, False, []
    h.turn, h.rough = _turn_of(h, h.names) if h.S else (None, 1e-3)
    h.filled = plan['nocc'] - plan['first']
    if not 0 < h.filled < n:
        raise ValueError(
            'The model of this run holds the filled bands only. Repeat it with "valence and lowest empty bands".'
        )
    h.least = models.CLOSED
    return _to_zero(h)


def _to_zero(h):
    """The same model with its energies counted from the top of the filled bands, or from the Fermi level of a metal. Energies of electrons and holes
    are counted from the Fermi level already."""
    if not h.paired:
        h.H[0, 0, 0] = h.H[0, 0, 0] - level_of(h)[1] * np.eye(h.n)
    h.moved = 0.0
    return h


def _turn_of(h, names):
    """(U, eV): time reversal of a model with spin-orbit coupling is U after a complex conjugation, and the model keeps to it as well as that.

    U joins orbitals of one atom only, leaves the energies as they are, U H(R)* = H(R) U, and turns every spin around, U S* = -S U. The U that comes
    closest, in the sum of squares of all these equations, belongs to the smallest eigenvalue of a Hermitian matrix. (None, 0.001) if several do."""
    atom = np.unique([x.split()[0] for x in names], return_inverse=True)[1]
    a, b = np.nonzero(atom[:, None] == atom)  # the elements U[a, b] that are not zero
    if len(a) > 2500:
        return None, 1e-3
    strongest = sorted(h.H, key=lambda R: -np.abs(h.H[R]).max())[:12]
    A = np.zeros((len(a), len(a)), complex)
    for X, sign in [(h.H[R], 1) for R in strongest] + [(s, -1) for s in h.S[0, 0, 0]]:
        back = X.conj().T
        both = sign * back[a[:, None], a] * back[b[:, None], b]
        A += (a[:, None] == a) * (X @ back)[b[:, None], b] + (b[:, None] == b) * (back @ X)[a[:, None], a]
        A -= both + both.conj().T
    e, v = linalg.eigh(A, subset_by_index=[0, 1])
    if e[1] < 10 * max(e[0], 1e-6):
        return None, 1e-3
    U = np.zeros((h.n, h.n), complex)
    U[a, b] = v[:, 0]
    left, size, right = np.linalg.svd(U)
    U = left @ right
    if (
        size[-1] < 0.5 * size[0] or np.abs(U @ U.conj() + np.eye(h.n)).max() > 0.05
    ):  # done twice it must give -1
        return None, 1e-3
    U = (U - U.T) / 2
    off = max(float(np.abs(U @ x.conj() @ U.conj().T - x).max()) for x in h.H.values())
    return U, 2 * off + 1e-4


SHAPES = {  # the order of the functions of a shell in Quantum ESPRESSO
    0: ['s'],
    1: ['pz', 'px', 'py'],
    2: ['dz2', 'dxz', 'dyz', 'dx2-y2', 'dxy'],
    3: ['fz3', 'fxz2', 'fyz2', 'fz(x2-y2)', 'fxyz', 'fx(x2-3y2)', 'fy(3x2-y2)'],
}


def names_of(folder, structure, places):
    """'Mo1 dz2' for the orbitals that stayed on their atoms; else the nearest atom and a number, 'Mo1 3'."""
    symbols = [a[0] for a in structure['atoms']]
    kept = read_json(os.path.join(folder, 'orbitals.json'))
    if kept and len(kept) == len(places):
        return kept
    log, out = read_text(os.path.join(folder, 'overlaps.out')), []
    for m in re.finditer(r'state #\s*\d+: atom\s+(\d+) \(\s*(\w+)\s*\), wfc\s+\d+ \(l=(\d)(.*?)\)', log):
        shell, rest = 'spdf'[int(m[3])], m[4]
        j, mj, number = (re.search(p, rest) for p in (r'j=\s*([\d.]+)', r'm_j=\s*([-\d.]+)', r' m=\s*(\d+)'))
        if j:  # with spin-orbit coupling: total angular momentum, in halves
            kind = f'{shell}{round(2 * float(j[1]))}/2 {round(2 * float(mj[1])):+d}/2'
        else:
            kind = SHAPES[int(m[3])][int(number[1]) - 1]
        out.append(f'{m[2]}{m[1]} {kind}')
    if len(out) == len(places):
        return out
    cell, inner = np.array(structure['cell'], float), np.array([a[1:4] for a in structure['atoms']], float)
    d = (np.asarray(places) @ np.linalg.inv(cell))[:, None] - inner
    nearest = np.linalg.norm((d - np.round(d)) @ cell, axis=2).argmin(1)
    count, out = {}, []
    for a in nearest:
        count[a] = count.get(a, 0) + 1
        out.append(f'{symbols[a]}{a + 1} {count[a]}')
    return out


# ---------------------------------------------------------------- running a file while somebody waits
class Broken(ValueError):
    """The file of a person stopped with an error: line and text."""


_turn = threading.Lock()  # one at a time: moving a slider asks again and again
_kept = {}


def files(source, options, vary=None, title='Your Hamiltonian'):
    """The files of a run besides the model it starts from."""
    with open(os.path.join(ROOT, 'studio', 'hamiltonian.py'), encoding='utf-8') as f:
        program = f.read()
    plain = own_calculations.MAIN.split('# ---- the calculation itself')[0].strip()
    return {
        'model.py': MAIN.format(title=title.replace('"', "'"), options=options, vary=vary or [], plain=plain),
        'own_model.py': source,
        'hamiltonian.py': program,
    }


def _base_file(i):
    """The model of run i as a file, made once and kept in a folder of its own: finished runs stay as they are."""
    d = runner.folder(i)
    have = next(p for f in (FILE, 'wannier_hr.dat') if os.path.exists(p := os.path.join(d, f)))
    stamp = hashlib.sha1(json.dumps([i, fingerprint(have), LAYOUT, 2]).encode()).hexdigest()[:16]
    p = os.path.join(config.WORK, 'cache', f'base-{stamp}.npz')
    if not os.path.exists(p):
        os.makedirs(os.path.dirname(p), exist_ok=True)
        h = model_of(d)
        with tempfile.NamedTemporaryFile(dir=os.path.dirname(p), suffix='.npz', delete=False) as f:
            h.save(f)
        os.replace(f.name, p)
    return p


def run(source, options, base=None):
    """The Hamiltonian that a file makes, from a process of its own. -> (Hamiltonian, what the file printed). Raises Broken."""
    about = read(source)
    options = own_calculations.chosen(about['options'], options)
    if about['base'] and not base:
        raise ValueError('Choose the run whose model this file changes.')
    start = _base_file(base) if about['base'] else None
    key = hashlib.sha1(json.dumps([source, options, start], sort_keys=True).encode()).hexdigest()
    with _turn:
        if key in _kept:
            return _kept[key]
        with tempfile.TemporaryDirectory(prefix='studio-') as d:
            for name, t in files(source, options).items():
                with open(os.path.join(d, name), 'w', encoding='utf-8') as f:
                    f.write(t)
            if start:
                os.link(start, os.path.join(d, 'base.npz')) if _same_disk(start, d) else _copy(
                    start, os.path.join(d, 'base.npz')
                )
            try:
                p = subprocess.run(
                    [sys.executable, 'model.py', '--look'],
                    cwd=d,
                    capture_output=True,
                    text=True,
                    timeout=LIMIT,
                    env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1'},
                )
            except subprocess.TimeoutExpired:
                raise Broken(
                    f'The file did not finish within {LIMIT} s. While you look at the bands it should take a second or two.'
                ) from None
            made = os.path.join(d, FILE)
            if p.returncode or not os.path.exists(made):
                raise Broken(
                    problem(d) or (p.stderr.strip().splitlines() or ['It stopped without a word.'])[-1]
                )
            out = Hamiltonian.load(made), p.stdout[-4000:].strip()
        while len(_kept) > 7:
            _kept.pop(next(iter(_kept)))
        _kept[key] = out
    return out


def _same_disk(a, b):
    return os.name != 'nt' and os.stat(a).st_dev == os.stat(b).st_dev


def _copy(a, b):
    with open(a, 'rb') as f, open(b, 'wb') as g:
        g.write(f.read())


def problem(folder):
    """'Line 12: ...' for the error that stopped a file, or None."""
    x = read_json(os.path.join(folder, 'problem.json'))
    if not x:
        return None
    where = f'Line {x["line"]}: ' if x.get('line') else ''
    kind = '' if x['kind'] in ('ValueError', 'TypeError') else x['kind'] + ': '
    said = x['text'] or 'no further words'
    return f'{where}{kind}{said}' + ('' if said.endswith(('.', '!', '?')) else '.')


# ---------------------------------------------------------------- looking at a model
def structure(h):
    """What to draw and where the lattice repeats: {cell, atoms, axes, labels}. A place without an element is an X, its label the name of its orbitals."""
    if h.atoms and all(a in S.chemical_symbols[1:] for a, _ in h.atoms):
        atoms, labels = [[a, *x] for a, x in h.atoms], [a for a, _ in h.atoms]
    else:
        atoms, labels, seen = [], [], []
        for name, x in zip(h.names, h.at):
            if any(np.linalg.norm(x - y) < 1e-4 for y in seen):
                continue
            seen.append(x)
            atoms.append(['X', *np.round(x, 10).tolist()])
            labels.append(name.split()[0])
    return {
        'cell': np.round(h.cell, 12).tolist(),
        'atoms': atoms,
        'axes': list(h.axes),
        'labels': labels,
    }


def way(h, points=160, path=None):
    """Momenta along the usual path: (k, distance, ticks). For a model without a direction to repeat in: None."""
    if not h.axes:
        return None
    from ase.cell import Cell

    if len(h.axes) == 1:
        i, k = h.axes[0], np.zeros((points | 1, 3))
        k[:, i] = np.linspace(-0.5, 0.5, points | 1)
        long = 2 * math.pi / np.linalg.norm(h.cell[i])
        return k, (k[:, i] + 0.5) * long, [[0.0, '-X'], [long / 2, 'G'], [long, 'X']]
    try:
        p = Cell(h.cell).bandpath(path, npoints=points, pbc=[i in h.axes for i in range(3)], eps=1e-3)
    except Exception:  # noqa: BLE001  (a cell that ASE has no path for)
        if path:
            raise ValueError(f'This lattice has no path {path}.') from None
        i, j = h.axes[:2]
        special = {
            'G': [0, 0, 0],
            'A': np.eye(3)[i] / 2,
            'B': (np.eye(3)[i] + np.eye(3)[j]) / 2,
            'C': np.eye(3)[j] / 2,
        }
        p = Cell(h.cell).bandpath('GABCG', npoints=points, special_points=special)
    x, at, names = p.get_linear_kpoint_axis()
    return np.array(p.kpts), x, [[float(a), str(n)] for a, n in zip(at, names)]


def level_of(h):
    """(gap record in the common format, energy that counts as zero: the top of the filled bands, or the Fermi level of a metal or a superconductor)."""
    n = int(round(h.filled))
    whole = abs(n - h.filled) < 1e-6 and 0 < n < h.n
    x = h.edges() if whole else None
    if x and x['gap'] > h.closed():
        return {
            'gap': x['gap'],
            'direct_gap': x['direct'],
            'vbm': x['top'],
            'cbm': x['bottom'],
            'k_vbm': x['k_top'],
            'k_cbm': x['k_bottom'],
            'direct': x['direct'] - x['gap'] < 1e-3,
            'metal': False,
            'fermi': (x['top'] + x['bottom']) / 2,
            'whole_zone': True,
        }, 0.0 if h.paired else x['top']
    if 0 < h.filled < h.n:
        e = np.sort(h.bands(h.zone(3 * h.usual() if len(h.axes) == 2 else h.usual())), axis=None)
        i = min(len(e) - 1, max(1, round(h.filled * len(e) / h.n)))
        level = float((e[i - 1] + e[i]) / 2)
    else:
        level = float(h.bands([[0, 0, 0]]).min() if h.filled <= 0 else h.bands([[0, 0, 0]]).max())
    return {'gap': 0.0, 'metal': True, 'fermi': level, 'whole_zone': True}, level


def invariants(h, gap):
    """The whole numbers that sort insulators, each with what it means: [{name, value, note}]. Empty for a metal."""
    if gap['metal'] or not h.axes:
        return []
    out = []

    def add(name, f, note):
        try:
            v = f()
        except (ValueError, np.linalg.LinAlgError):
            return None
        if v is not None:
            out.append({'name': name, 'value': v, 'note': note(v) if callable(note) else note})
        return v

    if len(h.axes) == 2:
        if h.reversal() is not True:
            add(
                'Chern number',
                h.chern,
                lambda v: (
                    'No channel has to run around the rim'
                    if not v
                    else f'{abs(v)} {"channel runs" if abs(v) == 1 else "channels run"} around the rim in one direction only and '
                    'cannot be stopped' + ('; here it carries heat, not charge' if h.paired else '')
                ),
            )
        elif h.turn is not None:
            add(
                'Z2 number',
                h.z2,
                lambda v: (
                    'A topological insulator: protected channels on every edge'
                    if v
                    else 'An ordinary insulator'
                ),
            )
        else:
            out.append(
                {
                    'name': 'Chern number',
                    'value': 0,
                    'note': 'Zero, as the model is the same with time reversed',
                }
            )
    if len(h.axes) == 3 and h.reversal() and h.turn is not None:
        planes = []

        def strong():
            planes.extend([h.z2(0.0), h.z2(0.5)])
            return int(planes[0] != planes[1])

        add(
            'Strong Z2 number',
            strong,
            lambda v: (
                'A topological insulator: protected states on every surface'
                if v
                else 'Not a strong topological insulator'
                + (
                    ', but a weak one: its planes across the third vector are topological'
                    if planes[1]
                    else ''
                )
            ),
        )
    if len(h.axes) == 1:
        c = h.centre()
        if h.paired:
            odd = abs(c - 0.5) < 0.01
            out.append(
                {
                    'name': 'Majorana states at the ends',
                    'value': 'yes' if odd else 'no',
                    'note': 'One state without energy, half at each end'
                    if odd
                    else 'The number of such states at each end is even',
                }
            )
        else:
            out.append(
                {
                    'name': 'Centre of the electrons',
                    'value': round(c, 4),
                    'note': 'Along the cell, from 0 to 1, of all filled bands together. A change of it moves charge to the ends',
                }
            )
    return out


def couplings(h, most=24):
    """The strongest energies between orbitals, one line for each pair and distance: [[from, to, distance, eV]]."""
    rows = {}
    for R, m in h.H.items():
        for a, b in zip(*np.nonzero(np.abs(m) > 1e-4)):
            if R == (0, 0, 0) and a == b:
                continue
            d = float(np.linalg.norm((h.at[b] + np.array(R) - h.at[a]) @ h.cell))
            pair = tuple(sorted((h.names[a], h.names[b])))
            key = (*pair, round(d, 2), round(float(abs(m[a, b])), 4))
            rows[key] = rows.get(key, 0) + 1
    L = sorted(rows, key=lambda x: -x[3])[:most]
    return [[a, b, d, v] for a, b, d, v in L]


def look(q):
    """What the page of a Hamiltonian shows while somebody writes it or moves a slider. entry: the file; options; base: a run; deep: also the numbers
    that take a second or two."""
    source, base = q['entry'], q.get('base') or None
    about = read(source)
    try:
        h, said = run(source, q.get('options'), base)
    except Broken as e:
        return {'about': about, 'broken': str(e)}
    if h.n > 2000:
        return {
            'about': about,
            'broken': f'{h.n} orbitals are too many to draw the bands at once. Press "Calculate everything".',
        }
    gap, zero = level_of(h)
    middle = 0.0 if gap['metal'] else (gap['vbm'] + gap['cbm']) / 2 - zero
    points = 160 if h.n < 60 else 80 if h.n < 300 else 30
    w = way(h, points)
    k, x, ticks = w if w else (np.zeros((2, 3)), np.array([0.0, 1.0]), [])
    e = h.bands(k) - zero
    near = lambda x: x[:, np.sort(np.argsort(np.abs(x - middle).min(0))[:120])]  # noqa: E731
    out = {
        'about': about,
        'said': said,
        'notes': h.notes,
        'orbitals': h.names[:400],
        'number': h.n,
        'axes': list(h.axes),
        'filled': h.filled,
        'double': h.double,
        'paired': h.paired,
        'gap': gap,
        'bands': {
            'x': np.round(x, 5).tolist(),
            'ticks': ticks,
            'e': np.round(near(e), 4).tolist(),
        },
        'zero': zero,
        'window': _window(e, gap['gap'], middle),
        'structure': structure(h),
    }
    if base and about['base']:
        b = Hamiltonian.load(_base_file(base))
        if b.axes == h.axes and round(abs(np.linalg.det(h.cell) / np.linalg.det(b.cell)), 1) == 1:
            out['before'] = np.round(near(b.bands(k) - h.moved - zero), 4).tolist()
    if not h.axes:
        out['levels'] = ends(h, zero, h)
    if q.get('deep'):
        out['invariants'] = invariants(h, gap)
        out['couplings'] = couplings(h)
    return out


def _window(e, gap, middle):
    """The energies to show: enough of the bands on both sides of the gap to know them by."""
    room = max(1.7 * gap, min(gap / 2 + 0.45 * float(np.ptp(e)), gap / 2 + 4))
    edge = 0.08 * room
    return [float(max(e.min(), middle - room) - edge), float(min(e.max(), middle + room) + edge)]


# ---------------------------------------------------------------- a run
def prepare(q):
    """The job and its files for {source, options, base, vary, name, cores, cluster}: like workflow.prepare() for every other question."""
    x = q.get('extra') or {}
    source, base = x.get('source') or '', x.get('base') or None
    about = read(source)
    options = own_calculations.chosen(about['options'], (q.get('params') or {}).get('options'))
    vary = _vary(about['options'], x.get('vary'))
    start = x.get('start')  # the model of the run as this job got it, when the job is made again
    if about['base'] and base and _exists(base):
        start = _base_file(base)
    h, _ = run(source, options, base) if not about['base'] or _exists(base or '') else (None, None)
    if h is None:
        raise ValueError('The run whose model this file changes does not exist any more.')
    parent = (read_json(os.path.join(runner.folder(base), 'job.json')) or {}) if about['base'] else {}
    s = structure(h)
    p = {
        **{
            k: v
            for k, v in (parent.get('params') or {}).items()
            if k in ('functional', 'xc', 'own', 'ecut', 'kpts', 'U')
        },
        'engine': GOAL,
        'options': options,
        'soc': not h.double,
        'spin': False,
    }
    p.setdefault('functional', 'unknown')
    p.setdefault('kpts', [1, 1, 1])
    formula = parent.get('formula') or about['name']
    job = {
        'name': (q.get('name') or (f'{formula}: {about["name"]}' if parent else about['name']))[:100],
        'title': about['name'],
        'goal': GOAL,
        'engine': GOAL,
        'params': p,
        'structure': s,
        'extra': {
            'source': source,
            'options': options,
            'labels': {k: o['name'] for k, o in about['options'].items()},
            'base': base if about['base'] else None,
            'vary': vary,
        },
        'formula': formula,
        'cores': 1,
        'nk_ibz': 1,
        'molecule': False,
    }
    for k in ('group', 'group_name', 'after', 'material_id', 'step_label'):
        if (q.get(k) or parent.get(k)) is not None and k != 'after':
            job[k] = q.get(k) or parent.get(k)
    return job, build(job, start)


def estimate(job):
    """Seconds and memory: the file itself, then the pages."""
    n = math.prod([v['points'] for v in job['extra'].get('vary') or []] or [0])
    t = 5 + 0.1 * n
    return {'seconds': t, 'low': t / 3, 'high': 12 * t, 'memory_GB': 0.5, 'plane_waves': 0, 'bands': 0}


def _exists(i):
    try:
        return _has_model(runner.folder(i))
    except (ValueError, OSError):
        return False


def _vary(options, L):
    """The options to go through, checked: [{key, name, from, to, points}]."""
    out = []
    for v in L or []:
        o = options.get(v.get('key'))
        if not o or isinstance(o['value'], (bool, str)):
            raise ValueError('Only an option that is a number can be varied.')
        a, b = float(v['from']), float(v['to'])
        if a == b:
            raise ValueError(f'{o["name"]}: the two ends of the range are the same.')
        whole = isinstance(o['value'], int)
        n = int(np.clip(int(v.get('points') or 41), 2, 401))
        if whole:
            a, b = round(a), round(b)
            n = abs(b - a) + 1
        out.append({'key': v['key'], 'name': o['name'], 'from': a, 'to': b, 'points': n})
    if len(out) > 2 or len({v['key'] for v in out}) < len(out):
        raise ValueError('One or two different options can be varied at a time.')
    if math.prod(v['points'] for v in out) > 10000:
        raise ValueError('That makes more than 10,000 models. Take fewer points.')
    return out


def build(job, start=None):
    x = job['extra']
    made = files(x['source'], x['options'], x.get('vary'), job['name'])
    return {
        'files': made,
        'steps': [
            {
                'name': 'model',
                'label': 'Your Hamiltonian',
                'cmd': ['@studio', 'model.py'],
                'out': 'model.out',
                'kind': 'script',
                'mpi': False,
            }
        ],
        'meta': {'copies': {'base.npz': start} if start else {}},
    }


def collect(folder, job):
    """The results of a run in the common format, from the model that its file made."""
    p = os.path.join(folder, FILE)
    if not os.path.exists(p):
        return {'warnings': [problem(folder) or 'The file made no model.']}
    from . import berry, edges

    h = Hamiltonian.load(p)
    said = read_json(os.path.join(folder, 'model.json')) or {}
    gap, zero = level_of(h)
    out = {
        'gap': gap,
        'nelectrons': h.filled * (2 if h.double else 1),
        'hamiltonian': {
            'number': h.n,
            'names': h.names[:2000],
            'axes': list(h.axes),
            'filled': h.filled,
            'double': h.double,
            'paired': h.paired,
            'reversal': h.reversal(),
            'notes': h.notes,
            'invariants': invariants(h, gap),
            'couplings': couplings(h, 200),
            'zero': zero,
        },
        **{k: said[k] for k in ('own', 'vary') if said.get(k)},
    }
    w = way(h, 240 if h.n < 100 else 120 if h.n < 400 else 60)
    if w:
        k, x, ticks = w
        out['bands'] = {
            'x': x.tolist(),
            'ticks': ticks,
            'e': [h.bands(k).tolist()],
            'kpts': k.tolist(),
            'electrons_per_band': 2 if h.double else 1,
        }
        out['gap_path'] = gap
        middle = 0.0 if gap['metal'] else (gap['vbm'] + gap['cbm']) / 2 - zero
        out['hamiltonian']['window'] = _window(np.array(out['bands']['e'][0]) - zero, gap['gap'], middle)
        base = os.path.join(folder, 'base.npz')
        if os.path.exists(base):
            b = Hamiltonian.load(base)
            if b.axes == h.axes and round(abs(np.linalg.det(h.cell) / np.linalg.det(b.cell)), 1) == 1:
                out['hamiltonian']['before'] = {
                    'x': x.tolist(),
                    'e': (b.bands(k) - h.moved).tolist(),
                }
        out['dos'] = density_of_states(h, zero)
    else:
        out['hamiltonian']['levels'] = ends(h, zero, h)
    if len(h.axes) == 1:
        out['hamiltonian']['levels'] = ends(h, zero)
    if len(h.axes) > 1:
        r = {**out, 'wannier': None}
        if not h.paired and h.n > 1:
            out['berry'] = berry.first(job, r, folder)
        if not gap['metal']:
            out['edges'] = edges.first(job, r, folder)
    return out


def density_of_states(h, zero, bins=600):
    """States per eV and cell, both spins, and the shares of the kinds of orbitals, in the common format. The bands are straight between the momenta of a
    finer and finer grid."""
    from scipy.ndimage import map_coordinates

    d, n = len(h.axes), h.n
    per = 2 if h.double else 1
    few = {1: 400, 2: 60, 3: 18}[d]
    N = int(
        few * np.clip((40 / n) ** (3 / d), 0.4, 1)
    )  # as much work for a large model as for one of 40 orbitals
    fine = {1: 40, 2: 12 if n <= 12 else 7, 3: 5}[d]
    k = h.zone(N)
    groups = {}
    for i, name in enumerate(h.names):
        w = name.split()
        key = w[0].rstrip('0123456789')
        if len(w) > 1 and h.atoms and (shell := re.match(r'([spdf])([xyz\d]|$)', w[1])):
            key += ' ' + shell[1]
        groups.setdefault(key, []).append(i)
    if not 1 < len(groups) <= 8:
        groups = {}
    e, shares = [], []
    for part in np.array_split(k, max(1, len(k) * n * n // 4_000_000)):
        x, v = np.linalg.eigh(h.matrix(part))
        e.append(x)
        if groups:
            shares.append(np.stack([(np.abs(v[:, i]) ** 2).sum(1) for i in groups.values()], -1))
    e = np.concatenate(e) - zero
    shares = np.concatenate(shares) if groups else np.zeros((*e.shape, 0))
    lo, hi = float(e.min()), float(e.max())
    edges_ = np.linspace(lo - 0.02 * (hi - lo) - 0.05, hi + 0.02 * (hi - lo) + 0.05, bins + 1)
    at = np.stack(np.meshgrid(*[(np.arange(N * fine) + 0.5) / fine] * d, indexing='ij')).reshape(d, -1)
    total, parts = np.zeros(bins), np.zeros((len(groups), bins))
    for b in range(n):
        smooth = lambda x: map_coordinates(x.reshape([N] * d), at, order=1, mode='grid-wrap')  # noqa: E731
        y = smooth(e[:, b])
        total += np.histogram(y, edges_)[0]
        for g in range(len(groups)):
            parts[g] += np.histogram(y, edges_, weights=smooth(shares[:, b, g]))[0]
    scale = per / at.shape[1] / (edges_[1] - edges_[0])
    return {
        'e': np.round((edges_[1:] + edges_[:-1]) / 2, 5).tolist(),
        'total': [np.round(total * scale, 5).tolist()],
        'parts': {g: np.round(parts[i] * scale, 5).tolist() for i, g in enumerate(groups)},
        'how': 'orbitals',
        'ref': zero,
    }


def ends(h, zero, piece=None):
    """The levels of a piece of a chain with two ends, and how much of every state sits in the outer tenth on either side: {cells, e, low, high}. piece:
    a model that has ends already."""
    from copy import deepcopy

    cells = None
    if piece is None:
        cells = int(np.clip(LARGEST // h.n, 8, 80))
        axis = h.axes[0]
        piece = deepcopy(h).cut(axis, cells)
    else:
        x = piece.at @ piece.cell
        axis = int(np.argmax(np.ptp(x, axis=0)))
    e, v = np.linalg.eigh(piece.matrix(np.zeros(3)))
    x = piece.at[:, axis] if cells else (piece.at @ piece.cell)[:, axis]
    x = (x - x.min()) / max(np.ptp(x), 1e-9)
    near = np.sort(np.argsort(np.abs(e - zero))[:200])
    w = np.abs(v) ** 2
    return {
        'cells': cells,
        'filled': int(round(piece.filled)),
        'first': int(near[0]),
        'e': np.round(e[near] - zero, 6).tolist(),
        'low': np.round(w[x < 0.1].sum(0)[near], 3).tolist(),
        'high': np.round(w[x > 0.9].sum(0)[near], 3).tolist(),
    }


# ---------------------------------------------------------------- the page of a run
def page(job, r, folder):
    """The sections of a run: what was asked, bands and gap, the numbers the file worked out itself, then edges and curvature as for any other run."""
    from . import berry, edges

    x, extra = r.get('hamiltonian'), {}
    if not x:
        return {'sections': [], 'extra': extra}
    out = [_summary(job, r, x), _gap(r, x)]
    if x.get('levels'):
        out.append(_levels(r, x))
    parts = [
        (own_calculations.sections, (job, r, extra)),
        (edges.sections, (job, r, folder, extra)),
        (berry.sections, (job, r, folder, extra)),
    ]
    for f, arguments in parts:
        try:
            out += f(*arguments)
        except Exception as e:  # noqa: BLE001  (one part that fails must not hide the others)
            extra.setdefault('problems', []).append(f'{type(e).__name__}: {e}')
    if x['notes']:
        extra['notes'] = x['notes']
    if r.get('vary'):
        extra['vary'] = {**r['vary'], 'names': [v['name'] for v in job['extra']['vary']]}
        out.insert(1, {'id': 'vary', 'title': 'When the options change', 'items': []})
    return {'sections': out, 'extra': extra}


def _summary(job, r, x):
    from .analysis import item

    g = r['gap']
    I = [item('Gap', 'none', '', 'Filled and empty bands touch or overlap')]
    if not g['metal']:
        I = [item('Gap', *_size(g['gap']), _kind(g, x))]
    I += [item(v['name'], v['value'], '', v['note']) for v in x['invariants']]
    shape = {0: 'a single piece', 1: 'a chain', 2: 'a layer', 3: 'a crystal'}[len(x['axes'])]
    holds = (
        'Electrons and holes: the lower half is filled'
        if x['paired']
        else 'Every band holds two electrons, one of each spin'
        if x['double']
        else 'Every band holds one electron'
    )
    I.append(
        item(
            'Orbitals in the cell',
            x['number'],
            '',
            f'It is {shape}; {x["filled"]:g} {"band is" if x["filled"] == 1 else "bands are"} filled. {holds}',
        )
    )
    for k, v in (job['extra'].get('options') or {}).items():
        v = ('yes' if v else 'no') if isinstance(v, bool) else f'"{v}"' if isinstance(v, str) else v
        I.append(item((job['extra'].get('labels') or {}).get(k, k), v, '', 'Chosen for this run'))
    out = {'id': GOAL, 'title': job.get('title') or 'Your Hamiltonian', 'items': I}
    if x['couplings']:
        out.update(
            table={
                'cols': ['Between', 'and', 'Distance (Å)', 'Energy (eV)'],
                'rows': [[a, b, f'{d:.2f}', f'{v:.4g}'] for a, b, d, v in x['couplings'][:40]],
            },
            folded='the strongest energies between orbitals',
        )
    return out


def _size(gap):
    """A gap as (value, unit): small ones in meV."""
    return (1000 * gap, 'meV') if gap < 0.01 else (gap, 'eV')


def _kind(g, x):
    if x['paired']:
        return 'To break a pair takes twice the smallest energy'
    return 'Direct' if g['direct'] else 'Indirect'


def _levels(r, x):
    """States in the gap of a chain that has ends, or the levels of a single piece."""
    from .analysis import item

    s, g = x['levels'], r['gap']
    I = [item('Cells in the piece', s['cells'])] if s['cells'] else []
    if s['cells'] and not g['metal']:
        lo, hi = 0.02 * g['gap'], 0.98 * g['gap']
        if x['paired']:
            lo, hi = lo - g['gap'] / 2, hi - g['gap'] / 2
        inside = [(e, a + b) for e, a, b in zip(s['e'], s['low'], s['high']) if lo < e < hi]
        I.append(
            item(
                'States in the gap',
                len(inside),
                '',
                f'On average {100 * np.mean([w for _, w in inside]):.0f} % of each lies in the outer tenths of the piece'
                if inside
                else 'The ends hold no states of their own',
            )
        )
    return {
        'id': 'levels',
        'title': 'A piece with two ends' if s['cells'] else 'The levels',
        'items': I,
    }


def _gap(r, x):
    from .analysis import _point, item

    g = r['gap']
    if g['metal']:
        I = [item('Gap', 'none', '', 'Filled and empty bands touch or overlap')]
    else:
        I = [item('Gap', *_size(g['gap']), _kind(g, x) + ', the smallest in the whole zone', 'gap')]
        if not g['direct']:
            I.append(item('Smallest direct gap', *_size(g['direct_gap']), 'At one momentum'))
        if x['axes']:
            I += [
                item(
                    'Highest filled state at k', _point(g['k_vbm']), '', 'Fractions of the reciprocal vectors'
                ),
                item('Lowest empty state at k', _point(g['k_cbm'])),
            ]
    return {'id': 'gap', 'title': 'Bands and gap', 'items': I}


def trust(job, r, st, extra):
    """What to keep in mind: [{level, title, text}]."""
    from . import berry, edges

    out = []

    def add(level, title, text, fix=None):
        out.append({'level': level, 'title': title, 'text': text})

    x = r.get('hamiltonian')
    if not x:
        return out
    if st.get('status') == 'done':
        add(
            'ok',
            'Checked',
            'The Hamiltonian is Hermitian: every energy between two orbitals has its counterpart.',
        )
    if job['extra'].get('base'):
        add(
            'info',
            'The electrons did not answer',
            'The change was added to the finished bands. In a real crystal the electrons move in response and shield part of it. For a small change this is a good start; for a '
            'large one compare with a calculation that contains it, where one exists.',
        )
    for t in extra.get('problems') or []:
        add('warn', 'One part could not be worked out', t)
    edges.trust(job, r, extra, add)
    berry.trust(job, r, extra, add)
    return out


def headline(r):
    x = r.get('hamiltonian')
    if not x:
        return None
    g = r['gap']
    first = 'no gap' if g['metal'] else f'gap {g["gap"]:.3g} eV'
    v = next(
        (
            v
            for v in x['invariants']
            if v['value'] not in (0, 'no') and v['name'] != 'Centre of the electrons'
        ),
        None,
    )
    return first + (f', {v["name"]} {v["value"]}' if v else '')


def tables(r, row, T):
    x = r.get('vary')
    if x:
        import itertools

        head = [f'value{i + 1}' for i in range(len(x['axes']))]
        T['vary'] = '\n'.join(
            [row(*head, 'gap_eV', 'invariant', 'kind')]
            + [
                row(*v, *('' if a is None else a for a in pair))
                for v, pair in zip(itertools.product(*x['axes']), zip(x['gap'], x['number'], x['kind']))
            ]
        )
    s = (r.get('hamiltonian') or {}).get('levels')
    if s:
        T['levels'] = '\n'.join(
            [row('state', 'energy_eV', 'at_first_end', 'at_other_end')]
            + [row(s['first'] + i + 1, *v) for i, v in enumerate(zip(s['e'], s['low'], s['high']))]
        )
