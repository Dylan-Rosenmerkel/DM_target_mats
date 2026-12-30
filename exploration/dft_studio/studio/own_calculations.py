'''Calculations that a person adds: one Python file each, in the folder own/calculations. What run() takes says what kind it is:

    run(atoms, attach, options, progress)            with DFT: attach(atoms) gives a crystal GPAW with the functional, cutoff and k-points of the page
    run(earlier, options, progress)                  on a finished run: its bands, vibrations, loss function ..., see Run in own_tools.py
    run(atoms, attach, options, progress, earlier)   both

    """Work function

    The energy that takes an electron out of a surface. For a slab with empty space above it.
    """

    OPTIONS = {'points': {'name': 'Number of points', 'value': 5}}
    NEEDS = 'phonons'          # what the finished run must have, one or more of HOLDS in own_tools.py
    PROGRAMS = ['pw.x']        # other programs that the file starts
    FILES = ['loss_q.npz']     # files of the finished run besides the usual ones

Studio reads the name, the explanation and these lists from the text of the file and never runs it itself. It runs where every calculation
runs: in the folder of a job, started by the user. What run() returns becomes the page of the run, see SHAPE in own_tools.py.'''

import ast
import os
import re
import shutil

import numpy as np

from . import ROOT, charges, config, own, own_tools, runner
from .files import one_line, read_json, read_text, sentence
from .items import item

GROUP = 'own'
ENGINE = 'own'  # of a calculation without DFT
FORMS = {
    4: ('atoms', 'attach', 'options', 'progress'),
    3: ('earlier', 'options', 'progress'),
    5: ('atoms', 'attach', 'options', 'progress', 'earlier'),
}
GALLERY = os.path.join(ROOT, 'studio', 'calculations')
STUDIO = 'own_studio_'  # names of the calculations of that folder
# files of a finished run that go along with a calculation that builds on it
KEPT = (
    'job.json',
    'results.json',
    'grids.json',
    'density.npz',
    'phonopy.yaml',
    'trajectory.npz',
    'loss_q.npz',
    'learned_forces.npz',
)
LONGEST = 200e6  # bytes of one such file

# the end of the job script of GPAW
MAIN = """
# ---- the calculation itself is in calculation.py
from own_tools import checked, earlier
import calculation

OPTIONS = {options!r}
found = calculation.run(atoms, attach, OPTIONS, lambda share, text='': progress(round(100 * min(max(share, 0), 1)), 100, str(text)){more})
save(own=checked(found, '.' if world.rank == 0 else None))
"""
# the script of a calculation without DFT
ALONE = """# {title}. Written by DFT Studio.
# The calculation is in calculation.py, what it can use in own_tools.py. Start it with: python run.py
import own_tools

OPTIONS = {options!r}

if __name__ == '__main__':
    own_tools.main(OPTIONS)
"""


def goal_id(name):
    return own.slug(name).replace('-', '_')


def read(text):
    """What a file says about itself, without running it: {name, what, options, runs, dft, earlier: whether it builds on a finished run, needs,
    programs, files}. Raises ValueError with the line that is wrong."""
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
    options, found, runs, lists = {}, None, 1, {'NEEDS': [], 'PROGRAMS': [], 'FILES': []}
    for node in tree.body:
        if isinstance(node, ast.Assign) and [getattr(t, 'id', '') for t in node.targets] == ['OPTIONS']:
            try:
                options = _options(ast.literal_eval(node.value))
            except (ValueError, TypeError, SyntaxError) as e:
                raise ValueError(f'Line {node.lineno}: OPTIONS: {e}.') from None
        if isinstance(node, ast.Assign) and (key := getattr(node.targets[0], 'id', '')) in lists:
            lists[key] = _names(node, key)
        if isinstance(node, ast.Assign) and [getattr(t, 'id', '') for t in node.targets] == ['RUNS']:
            runs = getattr(node.value, 'value', None)
            if not isinstance(runs, (int, float)) or runs <= 0:
                raise ValueError(
                    f'Line {node.lineno}: RUNS is a number: about how many ground states are computed.'
                )
        if isinstance(node, ast.FunctionDef) and node.name == 'run':
            found = node
    if found is None:
        raise ValueError(
            f'The file needs a function run({", ".join(FORMS[4])}), or run({", ".join(FORMS[3])}) for a calculation on a finished run.'
        )
    n = len(found.args.args)
    if n not in FORMS:
        raise ValueError(
            f'Line {found.lineno}: write it as run({", ".join(FORMS[4])}) for a calculation with DFT, or as run({", ".join(FORMS[3])}) for one on a finished run.'
        )
    if n == 4 and lists['NEEDS']:
        raise ValueError(
            f'Line {found.lineno}: with NEEDS the finished run comes last: run({", ".join(FORMS[5])}).'
        )
    if not any(isinstance(x, ast.Return) and x.value for x in ast.walk(found)):
        raise ValueError(f'Line {found.lineno}: run must return a dictionary with the results.')
    return {
        'name': name.strip()[:80],
        'what': ' '.join(what.split()),
        'options': options,
        'runs': runs,
        'dft': n > 3,
        'earlier': n != 4,
        'needs': lists['NEEDS'] or (['anything'] if n != 4 else []),
        'programs': lists['PROGRAMS'],
        'files': lists['FILES'],
        'gives': [k for k in own_tools.SHAPE if k in _keys(tree)],
    }


def _keys(tree):
    """The names that the file writes as keys of dictionaries: the parts of its result are among them."""
    return {
        k.value
        for x in ast.walk(tree)
        if isinstance(x, ast.Dict)
        for k in x.keys
        if isinstance(k, ast.Constant)
    }


def _names(node, key):
    """NEEDS, PROGRAMS or FILES: one text or a list of them."""
    try:
        x = ast.literal_eval(node.value)
    except (ValueError, TypeError, SyntaxError):
        x = None
    x = [x] if isinstance(x, str) else x
    if not isinstance(x, (list, tuple)) or not all(isinstance(v, str) and v for v in x):
        raise ValueError(f'Line {node.lineno}: {key} is a text or a list of texts.')
    wrong = [v for v in x if key == 'NEEDS' and v not in own_tools.HOLDS]
    if wrong:
        raise ValueError(
            f'Line {node.lineno}: NEEDS has "{wrong[0]}". It can hold: {", ".join(own_tools.HOLDS)}.'
        )
    if key == 'FILES' and any(os.path.basename(v) != v for v in x):
        raise ValueError(f'Line {node.lineno}: FILES holds names of files, without folders.')
    return list(x)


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
    """The file of a calculation: of the user, or one that comes with Studio."""
    if re.fullmatch(STUDIO + '[a-z_]+', i):
        return os.path.join(GALLERY, i[len(STUDIO) :] + '.py')
    return own.path('calculation', i, '.py')


def text(i):
    if not os.path.exists(path(i)):
        raise ValueError('This calculation does not exist any more.')
    return read_text(path(i))


def current(i):
    """The file as it is now, or None when it was deleted."""
    return read_text(path(i)) if os.path.exists(path(i)) else None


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
        **{k: about[k] for k in ('options', 'runs', 'dft', 'earlier', 'needs', 'programs', 'gives')},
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


# ---------------------------------------------------------------- on a finished run
def gallery():
    """The calculations that come with Studio, as goal() describes them, with a picture of a result."""
    pictures = read_json(os.path.join(GALLERY, 'pictures.json')) or {}
    names = [f[:-3] for f in sorted(os.listdir(GALLERY)) if f.endswith('.py')]
    return [{**goal(STUDIO + n), 'picture': pictures.get(n)} for n in names]


def known(i):
    """The entry of a calculation, or None when its file is gone or cannot be used."""
    try:
        return goal(i)
    except (ValueError, OSError):
        return None


_HELD = {}


def held(folder):
    """What a finished run has of own_tools.HOLDS."""
    p = os.path.join(folder, 'results.json')
    if not os.path.exists(p):
        return []
    stamp = (os.path.getmtime(p), os.path.getsize(p))
    if _HELD.get(folder, (None,))[0] != stamp:
        job, r = read_json(os.path.join(folder, 'job.json')) or {}, read_json(p) or {}
        _HELD[folder] = stamp, [k for k in own_tools.HOLDS if own_tools.holds(job, r, folder, k)]
    return _HELD[folder][1]


def fitting(needs):
    """The finished runs that have all of this, newest first: [{id, name, formula, created}]."""
    out = []
    for base in (config.JOBS, config.EXAMPLES):
        for i in os.listdir(base) if os.path.isdir(base) else ():
            d = os.path.join(base, i)
            if (read_json(os.path.join(d, 'state.json')) or {}).get('status') == 'done' and set(needs) <= set(
                held(d)
            ):
                j = read_json(os.path.join(d, 'job.json')) or {}
                out.append(
                    {'id': i, 'created': j.get('created') or 0, **{k: j.get(k) for k in ('name', 'formula')}}
                )
    return sorted(out, key=lambda x: -x['created'])


def basis(extra):
    """The finished run that a request builds on."""
    i = extra.get('base')
    if not i or not os.path.isdir(runner.folder(i)):
        raise ValueError('Choose the finished run that this calculation builds on.')
    return i


def copies(i, about):
    """{name in the folder of a new run: file of the run i}, for runner.create()."""
    from . import own_hamiltonians

    d = runner.folder(i)
    missing = [own_tools.HOLDS[k][0] for k in about['needs'] if k not in held(d)]
    if missing:
        raise ValueError(f'The finished run does not have {" and ".join(missing)}.')
    out = {}
    for f in {*KEPT, *about['files']}:
        p = os.path.join(d, f)
        if os.path.isfile(p):
            if os.path.getsize(p) > LONGEST:
                raise ValueError(f'The file {f} of that run is larger than {LONGEST / 1e6:.0f} MB.')
            out[f'{own_tools.FOLDER}/{f}'] = p
        elif f in about['files']:
            raise ValueError(f'The finished run has no file {f}.')
    if 'hamiltonian' in held(d):
        out[f'{own_tools.FOLDER}/{own_tools.MODEL}'] = own_hamiltonians.base_file(i)
    return out


def helpers(earlier):
    """The programs of Studio that go along: {name: text}."""
    names = ['own_tools'] + (['hamiltonian'] if earlier else [])
    return {f'{n}.py': read_text(os.path.join(ROOT, 'studio', f'{n}.py')) for n in names}


def missing(programs):
    """Which of these programs are not on this computer."""
    where = os.pathsep.join(config.program_folders())
    return [x for x in programs if not (shutil.which(x) or shutil.which(x, path=where))]


def with_dft(q):
    """Whether the calculation of a request runs DFT itself, or only reads a finished run."""
    return read(current(q['goal']) or (q.get('extra') or {}).get('source') or '')['dft']


def prepare(q):
    """The job and its files for a calculation on a finished run: {goal, extra: {source, base}, params: {options}, name, cores, cluster}."""
    from . import builders

    x = q.get('extra') or {}
    source = current(q['goal']) or x.get('source') or ''
    about = read(source)
    base = basis(x)
    old = read_json(os.path.join(runner.folder(base), 'job.json'))
    options = chosen(about['options'], (q.get('params') or {}).get('options'))
    kept = ('functional', 'xc', 'own', 'ecut', 'kpts', 'U', 'soc', 'spin')
    job = {
        'name': (q.get('name') or f'{old.get("formula")}: {sentence(about["name"])}')[:100],
        'title': about['name'],
        'goal': q['goal'],
        'engine': ENGINE,
        'params': {
            **{k: v for k, v in (old.get('params') or {}).items() if k in kept},
            'engine': ENGINE,
            'options': options,
        },
        'structure': builders.last_structure(runner.folder(base)),
        'extra': {
            'source': source,
            'options': options,
            'labels': {k: o['name'] for k, o in about['options'].items()},
            'base': base,
        },
        'formula': old.get('formula') or '',
        'cores': int(q.get('cores') or config.cores()) if about['programs'] else 1,
        'nk_ibz': 1,
        'molecule': bool(old.get('molecule')),
    }
    for k in ('group', 'group_name', 'after', 'step_label'):
        if q.get(k) is not None:
            job[k] = q[k]
    if old.get('material_id'):
        job['material_id'] = old['material_id']
    return job, build(job)


def build(job):
    x = job['extra']
    about = read(x['source'])
    return {
        'files': {
            'run.py': ALONE.format(title=one_line(job['name']), options=x['options']),
            'calculation.py': x['source'],
            **helpers(True),
        },
        'steps': [
            {'name': 'run', 'label': 'Your calculation', 'cmd': ['@studio', 'run.py'], 'out': 'run.out'}
        ],
        'meta': {'copies': copies(x['base'], about), **_pseudopotentials(job, about['programs'])},
    }


def _pseudopotentials(job, programs):
    """The files that Quantum ESPRESSO needs for this crystal, if the calculation starts one of its programs."""
    from .engines import upf

    if not any(x in ('pw.x', 'ph.x', 'cp.x', 'pwscf.x') for x in programs):
        return {}
    elements = dict.fromkeys(a[0] for a in job['structure']['atoms'])
    found, lacking = upf.choose_pseudos(list(elements), bool(job['params'].get('soc')))
    if lacking:
        raise ValueError(
            f'No pseudopotential file for {", ".join(lacking)}. Add a folder with UPF files in Settings.'
        )
    return {'pseudos': {e: x['path'] for e, x in found.items()}}


def collect(folder, job):
    return read_json(os.path.join(folder, 'found.json')) or {}


def estimate(job):
    return {'seconds': 20, 'low': 2, 'high': 1200, 'memory_GB': 0.5, 'plane_waves': 0, 'bands': 0}


# ---------------------------------------------------------------- the large parts of a result
def part(folder, kind, n):
    """What the page draws of a volume or a movie: a grid as in grids.json, or a film as motion() gives it."""
    from . import dynamics

    p = os.path.join(folder, f'own_{kind}{int(n)}.npz')
    if kind not in ('volume', 'movie') or not os.path.exists(p):
        raise ValueError('This run has no such part.')
    with np.load(p) as z:
        x = {k: z[k] for k in z}
    if kind == 'volume':
        return own_tools.packed(x['values'], x.get('cell'), x.get('origin'))
    return dynamics.pictures(
        x['symbols'].tolist(),
        x['cell'],
        x['x'].astype(float),
        read_json(os.path.join(folder, 'job.json')).get('molecule'),
    )


def cube(folder, n):
    """A volume as the text of a Gaussian cube file, for VESTA, VMD and others; the numbers as the calculation returned them."""
    with np.load(os.path.join(folder, f'own_volume{int(n)}.npz')) as z:
        x = {k: z[k] for k in z}
    at = own_tools.atoms_of(read_json(os.path.join(folder, 'job.json'))['structure'])
    if 'cell' in x:
        at.set_cell(x['cell'])
    return charges.cube_text(at, x['values'], x.get('origin'))


# ---------------------------------------------------------------- the page of a run
def sections(job, r, extra):
    """The numbers on the page. Curves, tables and notes are drawn from extra['own']."""
    x = r.get('own')
    if not x:
        return []
    extra['own'] = {k: x.get(k) or [] for k in own_tools.SHAPE if k != 'numbers'}
    if (job.get('extra') or {}).get('base'):
        extra['own']['from'] = parent(job)[0].get('name')
    numbers = [item(n[0], n[1], n[2] if len(n) > 2 else '') for n in x.get('numbers') or []]
    return [{'id': 'own', 'title': job.get('title') or 'Results', 'items': numbers}]


def parent(job):
    """(job, results, folder) of the finished run that a run builds on, as they were when it started. A run that was handed on without
    its copy is looked up among the runs. The job is empty if there is neither."""
    d = os.path.join(runner.folder(job['id']), own_tools.FOLDER)
    if not os.path.exists(os.path.join(d, 'job.json')):
        d = runner.folder(job['extra']['base'])
    return read_json(os.path.join(d, 'job.json')) or {}, read_json(os.path.join(d, 'results.json')) or {}, d


def trust(job):
    """The numbers are as good as the finished run they come from: its warnings are repeated here."""
    from . import result_sections, result_trust

    j, r, d = parent(job)
    if not j:
        text = (
            'The finished run that it reads is no longer here, so Studio cannot say how good its numbers are.'
        )
        return [{'level': 'warn', 'title': 'The earlier run is missing', 'text': text}]
    found = result_trust.trust(j, r, {'status': 'done'}, result_sections.sections(j, r, d)['extra'])
    old = [
        {**x, 'title': f'{x["title"]}, in the earlier run'} for x in found if x['level'] in ('warn', 'bad')
    ]
    for x in old:
        x.pop('fix', None)  # it would change this run
    text = f'It reads the results of "{j.get("name")}" and is no better than they are.'
    if not old:
        text += ' Nothing stood out when that run was checked.'
    return [*old, {'level': 'info', 'title': 'Builds on an earlier run', 'text': text}]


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
    for k, m in enumerate(x.get('maps') or [], 1):
        T[f'map{k}'] = '\n'.join(
            [row(*map(cell, [m.get('xlabel') or 'x', m.get('ylabel') or 'y', m.get('zlabel') or 'z']))]
            + [row(a, b, m['z'][i][j]) for i, b in enumerate(m['y']) for j, a in enumerate(m['x'])]
        )
    for k, t in enumerate(x.get('tables') or [], 1):
        T[f'table{k}'] = '\n'.join(row(*map(cell, v)) for v in [t.get('columns') or [], *t['rows']])
