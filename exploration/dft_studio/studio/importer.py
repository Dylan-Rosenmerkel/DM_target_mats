"""Opens calculations that ran somewhere else, so that they get the same results page as runs started here.

Two kinds of input:

1.  The folder of a Studio run that was computed elsewhere (`Export`, `Whole run`, then run.sh on a cluster), as a folder or as the
    results.tgz that run.sh packs. It goes back into the run it came from.
2.  Outputs of calculations that Studio did not write; `readers` turns them into records.

`group` finds out which files belong together, for example a ground state and its band path, and `assemble` writes one run per calculation in
the format of docs/results_format.md. What a file does not say is shown as unknown: nothing is guessed silently.
"""

import bz2
import gzip
import lzma
import os
import re
import shutil
import tarfile
import tempfile
import time
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from . import methods as M
from . import runner
from . import structures as S
from .engines import ENGINES
from .files import read_json, write_json
from .kinds import character
from .readers import ASE_FORMATS, READERS, kind
from .records import ImportProblem, NoResults, band_edges, electrons, line_axis

GB = 1 << 30
LIMIT = 2 * GB  # unpacked size of one import
KEEP = 60_000_000  # larger source files are not copied into the run
MAXFILES = 200


# ---------------------------------------------------------------- which files belong together
def _same_crystal(a, b):
    return sorted(a['at'].get_chemical_symbols()) == sorted(b['at'].get_chemical_symbols())


def _compatible(a, b):
    """Could b continue a (same crystal and settings)?"""

    def near(x, y, tol):
        return x is None or y is None or abs(x - y) <= tol

    return (
        a['engine'] == b['engine']
        and _same_crystal(a, b)
        and near(a['ecut'], b['ecut'], 1.0)
        and (a['functional'] == b['functional'] or not a['functional'] or not b['functional'])
        and a['soc'] == b['soc']
        and np.allclose(a['at'].cell.cellpar(), b['at'].cell.cellpar(), rtol=2e-3)
    )


def _twins(a, b):
    """Two files of one calculation, such as the text output and the XML file of pw.x."""
    if a['engine'] != b['engine'] or not _same_crystal(a, b) or a['path'] != b['path']:
        return False
    if a['energy'] is not None and b['energy'] is not None:
        return abs(a['energy'] - b['energy']) < 2e-5
    if a['energy'] is None and b['energy'] is None and a['states'] and b['states']:
        x, y = a['states']['e'], b['states']['e']
        return x.shape == y.shape and np.abs(x - y).max() < 2e-3
    return False


def _join(a, b):
    """Fill the gaps of a with b; prefer the band energies with more digits (XML)."""
    if b['states'] and (not a['states'] or b['file'].endswith('.xml')):
        a, b = b, a
    for k, v in b.items():
        if k == 'notes':
            continue
        if a.get(k) in (None, '', []) or (k == 'frames' and len(v) > len(a[k])):
            a[k] = v
    if b['finished'] is False:
        a['finished'] = False
    a['also'] = a.get('also', []) + [b['file']] + b.get('also', [])
    if not a['states']:
        a['notes'] += b['notes']
    return a


def group(records):
    """[{main, grid, path}]: one entry per calculation. `grid`: band energies at further k-points, `path`: along lines."""
    R = []
    full = {os.path.dirname(r['file']) for r in records if r['engine'] == 'vasp' and r['states']}
    for r in records:
        if r['engine'] == 'vasp' and not r['states'] and os.path.dirname(r['file']) in full:
            continue  # OUTCAR next to vasprun.xml, which says more
        for i, q in enumerate(R):
            if _twins(q, r):
                R[i] = _join(q, r)
                break
        else:
            R.append(r)
    main = [r for r in R if r['energy'] is not None]
    out = [{'main': r, 'grid': None, 'path': None} for r in main]
    for r in R:
        if r['energy'] is not None:
            continue
        slot = 'path' if r['path'] else 'grid'
        fit = [g for g in out if _compatible(g['main'], r) and g[slot] is None]
        here = [g for g in fit if os.path.dirname(g['main']['file']) == os.path.dirname(r['file'])]
        near = here or fit
        if near:
            ef = (r['states'] or {}).get('fermi')

            def far(g, ef=ef):
                f = (g['main']['states'] or {}).get('fermi')
                return abs(f - ef) if f is not None and ef is not None else 1e3

            min(near, key=far)[slot] = r
        else:
            out.append({'main': r, 'grid': None, 'path': None})
    return out


def _union(a, b):
    """Band energies of two runs with the same potential as one set of k-points."""
    if a is None or b is None or len(a['e']) != len(b['e']):
        return a if b is None else b
    n = min(np.shape(a['e'])[2], np.shape(b['e'])[2])

    def both(key, axis):
        return np.concatenate(
            [
                np.asarray(a[key])[..., :n] if axis else a[key],
                np.asarray(b[key])[..., :n] if axis else b[key],
            ],
            axis=axis,
        )

    return dict(
        a,
        e=both('e', 1),
        occ=both('occ', 1) if a.get('occ') is not None and b.get('occ') is not None else None,
        kfrac=both('kfrac', 0),
        weights=np.r_[a['weights'], np.zeros(len(b['kfrac']))],
        nel=a.get('nel') or b.get('nel'),
    )


def results_of(g):
    """(goal, results, notes) of one group in the common results format."""
    m, grid, path = g['main'], g['grid'], g['path']
    R, notes = {}, [n for r in (m, grid, path) if r for n in r['notes']]
    own = m['states']
    if m['path']:  # only a band path was given
        path, own = m, None
    line = path['states'] if path else m.get('second')
    if m['energy'] is not None:
        R['energy_eV'] = float(m['energy'])
    if m['forces']:
        R['forces'] = m['forces']
    if m['moment'] is not None:
        R['total_moment'] = float(m['moment'])
    x = _union(own, grid['states'] if grid else None)
    if x is not None:
        e = band_edges(x)
        if e:
            R['gap'] = e
        R['nk_ibz'] = len(x['kfrac'])
        if x.get('nel'):
            R['nelectrons'] = x['nel']
    if line is not None:
        base = own or (grid or {}).get('states')
        x = dict(line)
        if base is not None and x.get('nel') is None:
            x['nel'] = base.get('nel')
        if x.get('nel') is None:
            x['nel'] = electrons(x)
        e = band_edges(x)
        if e:
            R['gap_path'] = e
        d, ticks = line_axis(x['kfrac'], (path or m)['at'].cell)
        R['bands_soc' if m['soc'] else 'bands'] = {
            'x': d,
            'ticks': ticks,
            'e': np.asarray(x['e']).tolist(),
            'kpts': np.asarray(x['kfrac']).tolist(),
            'electrons_per_band': 1 if x['noncolin'] or x['lsda'] else 2,
        }
        if base is not None:  # the same k-point in both runs must have the same energies
            R.update(_agreement(base, x))
    F = [f for f in m['frames'] if f['e'] is not None]
    if len(F) > 1:
        R['relax'] = {
            'symbols': m['at'].get_chemical_symbols(),
            'frames': F,
            'target': m['fmax'],
            'cell': bool(m['cell_relax']),
        }
        if m['converged'] is not None:
            R['converged'] = m['converged']
    dos = next((r['dos'] for r in (grid, m) if r and r['dos']), None)
    if dos:
        q = R.get('gap') or {}
        ref = q.get('vbm') if q.get('vbm') is not None and not q.get('metal') else q.get('fermi')
        ref = float(ref or 0.0)
        R['dos'] = dict(dos, e=[x - ref for x in dos['e']], ref=ref)
    if m['optics']:
        R['optics'] = m['optics']
    goal = (
        'optics'
        if m['optics']
        else 'bands'
        if line is not None
        else 'relax'
        if 'relax' in R
        else 'dos'
        if dos and dos['parts']
        else 'scf'
    )
    if m['scf_ok'] is False:
        notes.insert(
            0,
            {
                'level': 'bad',
                'title': 'The electrons did not converge',
                'text': 'The program reached its limit of self-consistency steps. Do not use these numbers: run again with more steps or gentler mixing.',
            },
        )
    if m['functional'] is None:
        notes.append(
            {
                'level': 'info',
                'title': 'Functional not recognised',
                'text': f'The file says "{m["functional_text"]}". Studio cannot say how reliable its gaps are.'
                if m['functional_text']
                else 'The file does not name the functional.',
            }
        )
    if grid and grid['states']:
        k = grid['kgrid']
        k = ' x '.join(map(str, k)) + ' grid' if k else f'{len(grid["states"]["kfrac"])} chosen points'
        notes.append(
            {
                'level': 'info',
                'title': 'Band edges from two sets of k-points',
                'text': f'The grid of the main run and those of {os.path.basename(grid["file"])} ({k}).',
            }
        )
    return goal, R, notes


def _agreement(base, line):
    """Largest difference of the filled bands at a k-point that both runs contain."""
    a, b = np.asarray(base['kfrac']), np.asarray(line['kfrac'])
    d = np.abs((a[:, None] - b[None] + 0.5) % 1 - 0.5).max(axis=2)
    i, j = np.unravel_index(np.argmin(d), d.shape)
    per = 1 if line['noncolin'] or line['lsda'] else 2
    if d[i, j] > 1e-4 or not line.get('nel') or len(base['e']) != len(line['e']):
        return {}
    n = max(1, int(line['nel'] // per) if not line['lsda'] else int(line['nel'] // 2))
    x, y = np.sort(base['e'][:, i, :n]), np.sort(line['e'][:, j, :n])
    return {'path_vs_scf_eV': float(np.abs(x - y).max())} if x.shape == y.shape else {}


# ---------------------------------------------------------------- writing the run
def assemble(records, name=''):
    """Write one run per calculation; returns the ids."""
    G = group(records)
    key = 'import-' + time.strftime('%m%d%H%M%S')
    ids = []
    for g in G:
        m = g['main']
        goal, R, notes = results_of(g)
        at = m['at']
        files = _sources(g)
        title = _title(m['file'])
        f = S.formula(at)
        params = {
            'functional': m['functional'] or 'unknown',
            'engine': m['engine'],
            'ecut': None if m['ecut'] is None else round(float(m['ecut']), 2),
            'kpts': m['kgrid'],
            'smearing': m['smearing'],
            'soc': bool(m['soc']),
            'spin': bool(m['spin']),
            'U': m['U'],
            'options': {},
        }
        if 'relax' in R:
            params.update(fmax=m['fmax'], relax_cell=bool(m['cell_relax']))
        job = {
            'name': (f'{name}: {title}' if name and len(G) > 1 else name or f'{f}: {title}')[:100],
            'goal': goal,
            'engine': m['engine'],
            'params': params,
            'structure': S.to_dict(at),
            'extra': {},
            'formula': f,
            'cores': None,
            'nk_ibz': R.get('nk_ibz') or 1,
            'molecule': character(at)[0] == 'molecule',
            'imported': {
                'program': m['program'],
                'version': m['version'],
                'functional': m['functional_text'],
                'files': [os.path.basename(p) for p in files],
                'notes': notes,
                'finished': m['finished'],
            },
        }
        if len(G) > 1:
            job.update(group=key, group_name=name or 'Imported results', step_label=title)
        ids.append(_store(job, R, files, m))
    return ids


def _sources(g):
    """The files one calculation was read from."""
    return [p for r in (g['main'], g['grid'], g['path']) if r for p in [r['file'], *r.get('also', [])]]


def _title(path):
    """A name for the run: that of the file, or of its folder if every run has a file of this name."""
    name = os.path.splitext(os.path.basename(path))[0]
    folder = os.path.dirname(path)
    while name in ('vasprun', 'data-file-schema', 'scf', 'OUTCAR', 'gs', 'out', 'output') and folder:
        above = os.path.basename(folder)
        if not above or above.startswith(('studio-import-', 'tmp')):
            break
        if not above.endswith('.save') and above not in ('tmp', 'out', 'xml'):
            return above if name != 'scf' else f'{above}, scf'
        folder = os.path.dirname(folder)
    return name


def _store(job, R, files, m):
    jid = runner.create(job, {'files': {}, 'steps': []}, start=False)
    _write(runner.folder(jid), R, files, m)
    return jid


def _write(d, R, files, m):
    """Put results, their source files and the state into a run folder."""
    for p in dict.fromkeys(files):
        if os.path.getsize(p) < KEEP:
            q, n = os.path.join(d, os.path.basename(p)), 1
            while os.path.exists(q):  # a ground state and its bands may both be called vasprun.xml
                n += 1
                q = os.path.join(d, f'{n}-{os.path.basename(p)}')
            shutil.copy(p, q)
    write_json(os.path.join(d, 'results.json'), dict(R, finished=m['finished'] is not False))
    now = time.time()
    old = read_json(os.path.join(d, 'state.json'), {}) or {}
    s = {'status': 'done', 'created': old.get('created') or now, 'finished': now, 'nsteps': 0, 'step': 0}
    if m['seconds']:
        s['started'] = now - m['seconds']
    if m['finished'] is False:
        s.update(
            status='failed',
            error={
                'title': 'This calculation did not finish',
                'text': 'The output ends before the program was done. What it had written so far is shown below.',
                'fix': 'Look at the last lines of the output where it ran: often the time limit or the memory.',
            },
        )
    write_json(os.path.join(d, 'state.json'), s)


# ---------------------------------------------------------------- a Studio run that comes back
OWN = re.compile(
    r'(job\.json|state\.json|run\.sh|structure\.cif|calc\.py|INCAR|KPOINTS\w*|POSCAR|README\.txt|.*\.in|pseudo/.*)'
)
# Working files with a size that does not pay: wave functions, densities, restart files.
HEAVY = re.compile(r'(wfc|UNK|.*\.wfc|.*\.gpw$|charge-density|.*\.mix|.*\.hub|.*\.recover|results\.tgz$)')


def returned(folder, into=None):
    """Take back a run folder that was computed elsewhere. Input files of an existing run are never replaced."""
    job = read_json(os.path.join(folder, 'job.json'))
    if (
        not isinstance(job, dict)
        or job.get('goal') not in {g['id'] for g in M.GOALS}
        and not str(job.get('goal')).startswith('own_')
    ):
        raise ImportProblem('This job.json was not written by DFT Studio.')
    if job.get('engine') not in ENGINES or not isinstance(job.get('params'), dict):
        raise ImportProblem('This job.json was not written by DFT Studio.')
    if any(os.path.basename(s['out']) != s['out'] for s in job.get('steps') or []):
        raise ImportProblem('This job.json names files outside its folder; it was not opened.')
    jid = into or job.get('id') or ''
    try:
        d = runner.folder(jid)
        own = read_json(os.path.join(d, 'job.json')) if not runner.is_example(jid) else None
    except ValueError:
        own = None
    if own and (own['goal'], own['formula']) != (job['goal'], job.get('formula')):
        if into:
            raise ImportProblem(
                f'These results belong to another run: {job.get("name")}. Open them from the Runs page instead.'
            )
        own = None
    if own and runner.state(d)['status'] in runner.LIVE:
        raise ImportProblem('This run is active here. Stop it before results from elsewhere replace it.')
    if job['engine'] == 'vasp':  # Studio wrote the inputs, VASP the results
        records, _ = read_all([p for p in listing(folder) if os.path.basename(p) != 'job.json'])
        if not records:
            raise ImportProblem('There is no vasprun.xml with results in this folder.')
        return [_fill(jid, records)] if own else assemble(records, str(job.get('name') or ''))
    if own:
        job = own
    else:
        S.from_dict(job['structure'])  # must be a valid crystal
        jid, d = runner._new_folder(
            re.sub(r'[^A-Za-z0-9_.-]+', '-', str(job.get('id') or 'returned'))[:70].lstrip('.-') or 'returned'
        )
        job = dict(job, id=jid, created=time.time(), imported={'program': '', 'returned': True, 'notes': []})
        write_json(os.path.join(d, 'job.json'), job)
    for base, _, names in os.walk(folder):
        for n in names:
            p = os.path.join(base, n)
            rel = os.path.relpath(p, folder)
            if rel == 'job.json' or os.path.islink(p) or HEAVY.match(n) or (own and OWN.fullmatch(rel)):
                continue
            if rel in ('state.json', 'wrapper.log'):
                continue
            q = os.path.join(d, rel)
            os.makedirs(os.path.dirname(q), exist_ok=True)
            shutil.copy(p, q)
    try:
        return [gather(d, job)]
    except ImportProblem:
        if not own:
            shutil.rmtree(d)  # nothing in it is worth a run
        raise


def gather(d, job):
    """Collect the results of a run whose files are in place, and set its state."""
    ok = complete(d, job)
    s = read_json(os.path.join(d, 'state.json'), {}) or {}
    now = time.time()
    s = {'status': 'done' if ok else 'failed', 'created': s.get('created') or now, 'finished': now}
    s.update(nsteps=len(job.get('steps') or []), step=len(job.get('steps') or []))
    old = read_json(os.path.join(d, 'results.json'), {}) or {}
    if old.get('wall_s'):
        s['started'] = now - float(old['wall_s'])
    if not runner.writes_all(job):
        R = runner.collected(d, job)
        if not R:
            raise ImportProblem('No results were found in these files.')
        write_json(os.path.join(d, 'results.json'), dict(R, finished=ok))
    elif not old:
        raise ImportProblem('There is no results.json yet: the calculation did not get far enough.')
    if not ok:
        s['error'] = {
            'title': 'This run did not finish',
            'text': 'Not every step ended normally where it ran. What there is, is shown below.',
            'fix': 'Look at the last lines of its output files.',
        }
    write_json(os.path.join(d, 'state.json'), s)
    if ok:
        runner.tidy(d)
    return job['id']


def complete(d, job):
    """Did every step end normally? Judged by the files, as the exit codes stayed behind."""
    if job['engine'] == 'gpaw' and job['goal'] == 'conduct':
        done = (read_json(os.path.join(d, 'results.json'), {}) or {}).get('conduct') or {}
        x = read_json(os.path.join(d, 'conduct.json'), {}) or done
        return bool(x.get('modes') or x.get('lost'))
    if job['engine'] == 'gpaw' and job['goal'] not in M.FOLLOWED:
        return bool((read_json(os.path.join(d, 'results.json'), {}) or {}).get('finished'))
    for s in job.get('steps') or []:
        t = runner._tail(os.path.join(d, s['out']), 6000)
        if s.get('kind') in ('pw', 'tool') and 'JOB DONE' not in t:
            return False
        if s.get('kind') == 'pw' and 'convergence NOT achieved' in runner._tail(
            os.path.join(d, s['out']), 60000
        ):
            return False
        if not t.strip():
            return False
    return True


# ---------------------------------------------------------------- unpacking
OPENERS = {'.gz': gzip.open, '.bz2': bz2.open, '.xz': lzma.open}


def _copy(src, dst, budget):
    """Copy a stream; stops when it unpacks to more than the budget."""
    n = 0
    with open(dst, 'wb') as out:
        while chunk := src.read(1 << 20):
            n += len(chunk)
            if n > budget:
                raise ImportProblem('This archive unpacks to more than 2 GB. Pack only the output files.')
            out.write(chunk)
    return n


def _safe(base, name):
    p = os.path.realpath(os.path.join(base, name))
    if not p.startswith(os.path.realpath(base) + os.sep):
        raise ImportProblem('This archive tries to write outside its folder; it was not opened.')
    return p


def _members(path):
    """(name, open stream) of every file in a zip or tar archive; links and devices are left out."""
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            for i in z.infolist():
                if not i.is_dir():
                    with z.open(i) as f:
                        yield i.filename, f
    else:
        with tarfile.open(path) as z:
            for i in z:
                if i.isfile():
                    with z.extractfile(i) as f:
                        yield i.name, f


def unpack(path, tmp):
    """The files inside: a list with the file itself, or the contents of an archive."""
    n = os.path.basename(path)
    if zipfile.is_zipfile(path) or tarfile.is_tarfile(path):
        d = tempfile.mkdtemp(dir=tmp)
        left, out = LIMIT, []
        for name, f in _members(path):
            if len(out) == 5000:
                raise ImportProblem('This archive holds too many files. Pack only the output files.')
            p = _safe(d, name)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            left -= _copy(f, p, left)
            out.append(p)
        return out
    ext = os.path.splitext(n)[1]
    if ext in OPENERS:
        d = tempfile.mkdtemp(dir=tmp)
        p = os.path.join(d, n[: -len(ext)] or 'file')
        with OPENERS[ext](path, 'rb') as src:
            _copy(src, p, LIMIT)
        return [p]
    return [path]


def listing(folder):
    """Files worth reading in a folder on this computer: its own files, and the XML files of Quantum ESPRESSO and VASP below it."""
    out = [os.path.join(folder, n) for n in sorted(os.listdir(folder))]
    out = [p for p in out if os.path.isfile(p)]
    for base, ds, names in os.walk(folder):
        if os.path.relpath(base, folder).count(os.sep) > 2:
            ds[:] = []
        out += [
            os.path.join(base, n)
            for n in names
            if n in ('data-file-schema.xml', 'vasprun.xml') and base != folder
        ]
    return out


def add(paths, into=None, name=''):
    """Import files or folders. Returns {'ids': [...], 'skipped': [text, ...]}."""
    with tempfile.TemporaryDirectory(prefix='studio-import-') as tmp:
        files = []
        for p in paths:
            p = os.path.abspath(os.path.expanduser(p))
            if os.path.isdir(p):
                run = os.path.join(p, 'job.json')
                files += [run] if os.path.exists(run) else listing(p)
            elif os.path.isfile(p):
                files += unpack(p, tmp)
            else:
                raise ImportProblem(f'There is no file or folder {p} on the computer that runs Studio.')
        jobs = [p for p in files if os.path.basename(p) == 'job.json']
        if jobs:
            ids = [i for p in jobs for i in returned(os.path.dirname(p), into if len(jobs) == 1 else None)]
            theirs = tuple(os.path.dirname(p) + os.sep for p in jobs)
            others = [os.path.basename(p) for p in files if not p.startswith(theirs)]
            skipped = [f'{x}: does not belong to a run of Studio, open it by itself' for x in others[:8]]
            return {'ids': ids, 'skipped': skipped + [f'and {len(others) - 8} more'] * (len(others) > 8)}
        if len(files) > MAXFILES:
            raise ImportProblem(f'{len(files)} files are too many at once. Choose the output files.')
        records, skipped = read_all(files, strict=len(files) == 1)
        if not records:
            raise ImportProblem(
                'None of these files holds results that Studio can read. '
                'It reads the output or XML file of Quantum ESPRESSO, vasprun.xml of VASP, .gpw files of GPAW, and the outputs of '
                + ', '.join(
                    sorted(
                        {v for k, v in ASE_FORMATS.items() if k not in ('extxyz', 'traj')} - {'VASP', 'GPAW'}
                    )
                )
                + '.'
            )
        if into:
            return {'ids': [_fill(into, records)], 'skipped': skipped}
        return {'ids': assemble(records, name), 'skipped': skipped}


def read_all(files, strict=False):
    """Read what can be read. Files that should have worked but did not are listed with the reason."""
    out, skipped = [], []
    for p in files:
        try:
            k = kind(p) if os.path.getsize(p) else None
            if k:
                out.append(READERS[k](p))
        except ImportProblem as e:
            if strict:
                raise
            if not isinstance(e, NoResults):
                skipped.append(str(e))
        except (ValueError, KeyError, IndexError, AttributeError, TypeError, ET.ParseError) as e:
            text = f'{os.path.basename(p)} could not be read ({type(e).__name__}: {e}).'
            if strict:
                raise ImportProblem(text) from e
            skipped.append(text)
    return out, skipped


def _fill(jid, records):
    """Results for a run whose inputs Studio wrote but which another program ran (VASP)."""
    if runner.is_example(jid):
        raise ImportProblem('This run came with Studio and cannot be changed.')
    d = runner.folder(jid)
    job = read_json(os.path.join(d, 'job.json'))
    if not job:
        raise ImportProblem('There is no such run.')
    if runner.state(d)['status'] in runner.LIVE:
        raise ImportProblem('This run is active here. Stop it before results from elsewhere replace it.')
    want = S.formula(S.from_dict(job['structure']))
    got = {S.formula(r['at']) for r in records}
    if got != {want}:
        raise ImportProblem(f'These files are about {", ".join(sorted(got))}, but this run is {want}.')
    G = group(records)
    if len(G) > 1:
        raise ImportProblem(
            f'These files hold {len(G)} separate calculations. Choose the ones that belong to this run, or open them from the Runs page.'
        )
    m = G[0]['main']
    goal, R, notes = results_of(G[0])
    job['imported'] = {
        'program': m['program'],
        'version': m['version'],
        'functional': m['functional_text'],
        'files': [os.path.basename(p) for p in _sources(G[0])],
        'notes': notes + _differences(job, m),
        'finished': m['finished'],
    }
    if goal != job['goal'] and job['goal'] not in ('scf',):
        job['imported']['notes'].append(
            {
                'level': 'info',
                'title': 'Not everything this run was meant for is here',
                'text': f'The files hold: {next(g["name"] for g in M.GOALS if g["id"] == goal).lower()}.',
            }
        )
    job['structure'] = S.to_dict(m['at'])  # the order of the atoms in the files
    write_json(os.path.join(d, 'job.json'), job)
    _write(d, R, _sources(G[0]), m)
    return jid


def _differences(job, m):
    """Settings in the output that are not what Studio had written into the input files."""
    p, out = job['params'], []
    if m['ecut'] and p.get('ecut') and abs(m['ecut'] - p['ecut']) > 1:
        out.append(f'cutoff {m["ecut"]:g} instead of {p["ecut"]:g} eV')
    if m['kgrid'] and p.get('kpts') and list(m['kgrid']) != list(p['kpts']):
        out.append(f'k-points {"x".join(map(str, m["kgrid"]))} instead of {"x".join(map(str, p["kpts"]))}')
    if m['functional'] and m['functional'] != p['functional']:
        out.append(f'functional {m["functional"]} instead of {p["functional"]}')
    if bool(m['soc']) != bool(p.get('soc')):
        out.append('spin-orbit coupling ' + ('on' if m['soc'] else 'off'))
    if not out:
        return []
    p.update(
        {k: v for k, v in (('ecut', m['ecut']), ('kpts', m['kgrid']), ('functional', m['functional'])) if v},
        soc=bool(m['soc']),
    )
    return [
        {
            'level': 'warn',
            'title': 'Settings were changed before it ran',
            'text': 'The results were computed with ' + ', '.join(out) + '. The page shows what was used.',
        }
    ]
