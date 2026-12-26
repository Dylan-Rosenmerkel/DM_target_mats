"""What a calculation of your own works with. A copy of this file lies next to it in the folder of every run.

    from own_tools import program

    def run(earlier, options, progress):
        w, loss = earlier.loss()                   # eV, Im(-1/eps)
        program(['my_program', 'input.txt'])       # stops with a clear message if it fails
        return {'curves': [{'title': 'Loss function', 'x': w, 'y': loss, 'xlabel': 'Energy (eV)', 'ylabel': 'Im(-1/eps)'}]}

`earlier` is a finished run, see Run. What run() can return is listed in SHAPE. Units: eV, A, 1/A, meV for vibrations, unless a line says otherwise."""

import base64
import json
import os
import re
import shlex
import shutil
import subprocess
import time

import numpy as np

FOLDER = 'earlier'  # in the folder of a run: the files of the run it builds on
MODEL = 'model.npz'
VOLUME = 96**3  # most points of a volume that the page draws
PICTURE = 400_000  # most points of a map
# From the last choice to the first, as RANK in response.py: the Bethe-Salpeter equation holds a few bands only, so its dielectric constant is too small.
KERNELS = ('BSE', 'RPA', 'ALDA', 'Bootstrap', 'LR')
SHAPE = {
    'numbers': 'list of [name, value, unit]',
    'curves': 'list of {title, x, y, xlabel, ylabel}; y is a list, or {name: list} for several lines; dots=True draws dots, log=True and logx=True a logarithmic scale',
    'maps': 'list of {title, x, y, z, xlabel, ylabel, zlabel}; z[i][j] belongs to y[i] and x[j]',
    'volumes': 'list of {title, values}: an array [nx, ny, nz] over the cell of the crystal, drawn as surfaces of equal value; cell and origin for another box',
    'structures': 'list of {title, atoms}: Atoms objects of ASE, to look at, to download and to go on with',
    'movies': 'list of {title, frames}: Atoms objects with the same atoms; labels: a text for each',
    'tables': 'list of {title, columns, rows}',
    'notes': 'list of sentences',
}
# What a run can hold: name in the file of a person, what the page calls it, the questions that give it.
HOLDS = {
    'anything': ('any finished run', None),
    'gap': ('a gap', None),
    'bands': ('bands along a path', ('bands', 'gw', 'wannier', 'edges', 'berry', 'hamiltonian', 'topology')),
    'dos': ('a density of states', ('dos', 'hamiltonian')),
    'loss': ('a loss function', ('optics', 'tddft', 'plasmon')),
    'density': ('the electron density', None),
    'phonons': ('vibrations', ('phonons', 'heat', 'conduct', 'dfpt', 'dynamics')),
    'hamiltonian': ('a Hamiltonian in atomic orbitals', ('wannier', 'edges', 'berry', 'hamiltonian')),
    'motion': ('atoms in motion', ('dynamics',)),
    'magnetic': ('an order of moments', ('magnetic',)),
}
FILES = {
    'density': 'density.npz',
    'phonons': 'phonopy.yaml',
    'motion': 'trajectory.npz',
    'hamiltonian': MODEL,
}


class Run:
    """A finished run of Studio. Everything it knows is in `results`, described in docs/results_format.md; the functions below give the usual things
    in one step, and say so when this run does not have them."""

    def __init__(self, folder=FOLDER):
        self.folder = os.path.abspath(folder)
        self.job = self._json('job.json')
        self.results = self._json('results.json')
        self.name, self.goal, self.formula = (self.job.get(k, '') for k in ('name', 'goal', 'formula'))
        self.params = self.job.get('params') or {}

    def _json(self, name):
        with open(os.path.join(self.folder, name), encoding='utf-8') as f:
            return json.load(f)

    def _part(self, name, what):
        if self.results.get(name) is None:
            raise ValueError(f'"{self.name}" has no {what}. It has: {", ".join(self.holds())}.')
        return self.results[name]

    def holds(self):
        """The names of HOLDS that this run has."""
        return [k for k in HOLDS if k != 'anything' and holds(self.job, self.results, self.folder, k)]

    def file(self, name):
        """The path of one of its files."""
        p = os.path.join(self.folder, name)
        if not os.path.exists(p):
            raise ValueError(
                f'"{self.name}" has no file {name}. It has: {", ".join(sorted(os.listdir(self.folder)))}.'
            )
        return p

    @property
    def atoms(self):
        """The crystal, an Atoms object of ASE; after a relaxation the relaxed one."""
        return atoms_of(self.job.get('final') or self.job['structure'])

    @property
    def gap(self):
        """eV; None for a metal."""
        g = self.results.get('gap_path') or self._part('gap', 'gap')
        return None if g.get('metal') else g['gap']

    @property
    def zero(self):
        """The top of the filled bands, or the Fermi level of a metal, on the scale of the energies in `results` (eV)."""
        g = self.results.get('gap_path') or self._part('gap', 'gap')
        x = g.get('fermi') if g.get('metal') else g.get('vbm')
        return float(x if x is not None else g.get('fermi') or 0.0)

    def bands(self):
        """(x, energies [spin, k, band], ticks): the band structure along its path, from the top of the filled bands or the Fermi level (eV).
        With spin-orbit coupling where the run has it."""
        b = self.results.get('bands_soc') or self._part('bands', 'bands along a path')
        return np.array(b['x']), np.array(b['e'], float) - self.zero, b['ticks']

    def dos(self):
        """(energies, states per eV and cell, {orbitals: the same}): both spins together. The energies count from the top of the filled bands or the
        Fermi level (eV), as in bands()."""
        d = self._part('dos', 'density of states')
        parts = {k: np.sum(np.atleast_2d(v), 0) for k, v in (d.get('parts') or {}).items()}
        return np.array(d['e']), np.sum(np.atleast_2d(d['total']), 0), parts

    def epsilon(self, direction=None):
        """(energies, complex dielectric function) for light. direction: 'x', 'y' or 'z'; without it the average of those that were computed."""
        x = self.results.get('optics')
        if x is None:
            t = self._part('tddft', 'loss function')
            best = max(t['kernels'], key=lambda k: KERNELS.index(k) if k in KERNELS else 0)
            x = {'w': t['kernels'][best].get('w', t['w']), 'directions': t['kernels'][best]}
        D = {k: v for k, v in x['directions'].items() if 'eps1' in v}
        if not D:
            raise ValueError(
                f'"{self.name}" is a molecule: it has a polarisability, not a dielectric function.'
            )
        if direction and direction not in D:
            raise ValueError(
                f'"{self.name}" has the directions {", ".join(D)}. The others are the same by symmetry, or were not computed.'
            )
        use = [D[direction]] if direction else list(D.values())
        return np.array(x['w']), np.mean([np.array(v['eps1']) + 1j * np.array(v['eps2']) for v in use], 0)

    def loss(self, direction=None):
        """(energies, Im(-1/eps)): what a fast particle loses to the electrons when it hands over little momentum."""
        w, eps = self.epsilon(direction)
        return w, np.imag(-1 / np.where(eps == 0, 1e-12, eps))

    def density(self):
        """(electrons per A^3 [nx, ny, nz], cell): the outer electrons, on an even grid over the cell."""
        if not os.path.exists(os.path.join(self.folder, FILES['density'])):
            raise ValueError(f'"{self.name}" kept no density. A run of "Ground state and gap" does.')
        with np.load(self.file(FILES['density'])) as z:
            return z['n'].astype(float), self.atoms.cell[:]

    def phonons(self):
        """The vibrations as an object of phonopy: phonons().run_mesh(...), .masses, .force_constants, ..."""
        try:
            import phonopy
        except ImportError:
            raise ValueError(
                'This needs phonopy: pip install phonopy, in the Python that runs Studio.'
            ) from None
        if not os.path.exists(os.path.join(self.folder, FILES['phonons'])):
            raise ValueError(f'"{self.name}" has no vibrations. It has: {", ".join(self.holds())}.')
        return phonopy.load(
            self.file(FILES['phonons']), log_level=0, primitive_matrix='P', symmetrize_fc=False
        )

    def hamiltonian(self):
        """Its bands as a Hamiltonian in atomic orbitals, with everything the page Own Hamiltonians offers: h.bands(k), h.states(k), h.zeeman(...)"""
        from hamiltonian import Hamiltonian

        if not os.path.exists(os.path.join(self.folder, MODEL)):
            raise ValueError(
                f'"{self.name}" has no Hamiltonian in atomic orbitals. It has: {", ".join(self.holds())}.'
            )
        return Hamiltonian.load(self.file(MODEL))

    def motion(self):
        """(times in ps, positions [picture, atom, 3], velocities in A/ps) of the atoms in motion."""
        if not os.path.exists(os.path.join(self.folder, FILES['motion'])):
            raise ValueError(f'"{self.name}" has no atoms in motion. It has: {", ".join(self.holds())}.')
        with np.load(self.file(FILES['motion'])) as z:
            x = z['x'].astype(float)
            return np.arange(len(x)) * float(z['dt']) / 1000, x, z['v'].astype(float)


def earlier():
    """The finished run that this job builds on, or None. Its atoms are those of the job: the relaxed ones."""
    if not os.path.isdir(FOLDER):
        return None
    run = Run()
    with open('job.json', encoding='utf-8') as f:
        run.job['final'] = json.load(f)['structure']
    return run


def main(options):
    """A calculation on a finished run, from its start to found.json."""
    import calculation

    found = checked(calculation.run(earlier(), options, progress))
    with open('found.json', 'w', encoding='utf-8') as f:
        json.dump({'own': found}, f)


def holds(job, results, folder, what):
    """Whether a run has what a file asks for under NEEDS."""
    goals = HOLDS[what][1]
    if goals and job.get('goal') not in goals:
        return False
    if what == 'bands' and results.get('bands_soc'):
        return True
    if what in FILES:
        return any(
            os.path.exists(os.path.join(folder, f))
            for f in (FILES[what], *(['wannier_hr.dat'] if what == 'hamiltonian' else []))
        )
    if what == 'loss':
        t = results.get('tddft') or {}
        return bool(results.get('optics')) or bool(t.get('kernels')) and not t.get('molecule')
    return what == 'anything' or bool(results.get(what))


def atoms_of(d):
    from ase import Atoms

    return Atoms(
        [a[0] for a in d['atoms']], scaled_positions=[a[1:4] for a in d['atoms']], cell=d['cell'], pbc=True
    )


# ---------------------------------------------------------------- other programs
def program(command, text=None, parallel=False, output=None):
    """Start another program in the folder of the run and return what it wrote to the screen.

    command: ['pw.x', '-in', 'scf.in']. text: what it reads from the keyboard. parallel: on all cores of the run, with MPI. output: also
    keep what it writes in this file, which the page of the run then shows. Programs that Studio knows, such as pw.x and wannier90.x, are found by
    their name. Stops with the last lines of the output if the program is missing or fails."""
    command = [str(x) for x in ([command] if isinstance(command, str) else command)]
    if not shutil.which(command[0]):
        raise RuntimeError(
            f'The program {command[0]} was not found. Give its full path, or add its folder to the PATH before you start Studio.'
        )
    cores = int(os.environ.get('STUDIO_CORES') or 1)
    if parallel and cores > 1 and os.environ.get('STUDIO_MPIRUN'):
        command = [*shlex.split(os.environ['STUDIO_MPIRUN']), '-n', str(cores), *command]
    p = subprocess.run(
        command, input=text, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace'
    )
    if output:
        with open(output, 'w', encoding='utf-8') as f:
            f.write(p.stdout)
    if p.returncode:
        raise RuntimeError(
            f'{os.path.basename(command[0])} stopped with the code {p.returncode}. Its last lines:\n'
            + '\n'.join(p.stdout.strip().splitlines()[-12:])
        )
    return p.stdout


def pseudopotentials():
    """{element: file in the folder pseudo} for the crystal of this run. For a file with PROGRAMS = ['pw.x'], or another program of Quantum ESPRESSO."""
    with open('job.json', encoding='utf-8') as f:
        found = json.load(f)['meta'].get('pseudos') or {}
    return {e: os.path.basename(p) for e, p in found.items()}


def number(text, before, last=True):
    """The number that follows the words `before` in a text, the last one by default: number(out, 'total energy =')."""
    found = re.findall(re.escape(before) + r'[\s=:]*([-+]?\d*\.?\d+(?:[eEdD][-+]?\d+)?)', text)
    if not found:
        raise ValueError(f'"{before}" with a number after it is not in the output.')
    return float(found[-1 if last else 0].lower().replace('d', 'e'))


def progress(share, text=''):
    """Move the bar on the page; share from 0 to 1."""
    with open('progress.tmp', 'w', encoding='utf-8') as f:
        json.dump(
            {
                'done': round(100 * min(max(float(share), 0), 1)),
                'total': 100,
                'label': str(text),
                'time': time.time(),
            },
            f,
        )
    os.replace('progress.tmp', 'progress.json')


# ---------------------------------------------------------------- what run() returns
def packed(a, cell=None, origin=None, most=VOLUME):
    """A volume for the page: 32-bit numbers as text, with fewer points if there are very many. Without a cell it is that of the crystal, and repeats."""
    a = np.asarray(a, 'f4')
    if a.size > most and cell is None:
        a = _fewer(a, [max(2, int(n * (most / a.size) ** (1 / 3))) for n in a.shape])
    elif a.size > most:
        step = int(np.ceil((a.size / most) ** (1 / 3)))
        sides, a = np.array(a.shape), a[::step, ::step, ::step]
        cell = np.asarray(cell, float) * (np.array(a.shape) * step / sides)[:, None]
    return {
        'shape': list(a.shape),
        'min': float(a.min()),
        'max': float(a.max()),
        'data': base64.b64encode(a.astype('<f4').tobytes()).decode(),
        **({} if cell is None else {'cell': np.asarray(cell, float).tolist(), 'periodic': False}),
        **({} if origin is None else {'origin': np.asarray(origin, float).tolist()}),
    }


def _fewer(a, shape):
    """A periodic array on fewer points, through its Fourier series."""
    f = np.fft.fftn(a)
    for axis, n in enumerate(shape):
        k = np.fft.fftfreq(a.shape[axis], 1 / a.shape[axis]).round().astype(int)
        f = np.take(
            f, [int(np.flatnonzero(k == x)[0]) for x in np.fft.fftfreq(n, 1 / n).round().astype(int)], axis
        )
    return np.fft.ifftn(f).real * np.prod(shape) / a.size


def plain(x):
    """Numbers, lists and texts as JSON knows them."""
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        if x.dtype.kind == 'c':
            raise TypeError('the results contain a complex number; return its real part or its size')
        x = x.tolist()
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    if isinstance(x, np.generic):
        x = x.item()
    if isinstance(x, complex):
        raise TypeError('the results contain a complex number; return its real part or its size')
    if isinstance(x, float) and not np.isfinite(x):
        return None
    if x is None or isinstance(x, (bool, int, float, str)):
        return x
    raise TypeError(
        f'the results contain {type(x).__name__}, which has no place on a page: use numbers, texts, lists and arrays'
    )


def _need(part, x, names):
    for n in names:
        if not isinstance(x, dict) or n not in x:
            raise TypeError(f'each entry of {part} is {SHAPE[part][8:]}; {n} is missing')


def _record(at):
    """An Atoms object as Studio stores crystals."""
    if not all(hasattr(at, k) for k in ('get_scaled_positions', 'get_chemical_symbols', 'cell')):
        raise TypeError(f'atoms must be an Atoms object of ASE, not {type(at).__name__}')
    if abs(at.cell.volume) < 1e-3:  # a molecule without a box
        at = at.copy()
        at.center(vacuum=5)
    return {
        'cell': np.round(at.cell[:], 10).tolist(),
        'atoms': [
            [s, *np.round(p, 10).tolist()]
            for s, p in zip(at.get_chemical_symbols(), at.get_scaled_positions(wrap=False))
        ],
    }


def _store(folder, name, **arrays):
    if folder is not None:
        np.savez_compressed(os.path.join(folder, name), **arrays)


def checked(out, folder='.'):
    """What run() returned, made plain and with its parts complete. Large parts go into files of their own in `folder`: own_volume1.npz, own_movie1.npz. folder=None: only checked, as on every process but the first."""
    if not isinstance(out, dict) or not set(out) & set(SHAPE):
        raise TypeError(f'the function must return a dictionary with some of {", ".join(SHAPE)}')
    unknown = [k for k in out if k not in SHAPE]
    if unknown:
        raise TypeError(f'"{unknown[0]}" is not among the parts of a result: {", ".join(SHAPE)}')
    out = {k: list(v) for k, v in out.items() if v is not None}
    for row in out.get('numbers', []):
        if not isinstance(row, (list, tuple)) or len(row) not in (2, 3):
            raise TypeError(f'each entry of numbers is [name, value, unit]; this one is {row}')
    for c in out.get('curves', []):
        _need('curves', c, ('x', 'y'))
        for name, y in (c['y'] if isinstance(c['y'], dict) else {'': c['y']}).items():
            if len(y) != len(c['x']):
                raise ValueError(
                    f'curve {c.get("title", "")} {name}: {len(c["x"])} values of x but {len(y)} of y'
                )
    for m in out.get('maps', []):
        _need('maps', m, ('x', 'y', 'z'))
        z = np.asarray(m['z'], float)
        if z.shape != (len(m['y']), len(m['x'])):
            raise ValueError(
                f'map {m.get("title", "")}: z has the shape {z.shape}, but x has {len(m["x"])} and y {len(m["y"])} values; z[i][j] belongs to y[i] and x[j]'
            )
        if z.size > PICTURE:
            raise ValueError(
                f'map {m.get("title", "")}: {z.size:,} points are too many for a page; {PICTURE:,} fit'
            )
        for k in 'xy':
            if len(m[k]) < 2 or np.any(np.diff(np.asarray(m[k], float)) <= 0):
                raise ValueError(f'map {m.get("title", "")}: the values of {k} must go up')
    for t in out.get('tables', []):
        _need('tables', t, ('rows',))
    volumes, movies = [], []
    for i, v in enumerate(out.pop('volumes', []), 1):
        _need('volumes', v, ('values',))
        a = np.asarray(v['values'], float)
        if a.ndim != 3 or not np.isfinite(a).all():
            raise ValueError(
                f'volume {v.get("title", "")}: values must be real numbers in an array with three directions; it has the shape {a.shape}'
            )
        box = {k: np.asarray(v[k], float) for k in ('cell', 'origin') if v.get(k) is not None}
        _store(folder, f'own_volume{i}.npz', values=a.astype('f4'), **box)
        volumes.append(
            {
                **{k: x for k, x in v.items() if k in ('title', 'unit', 'read')},
                'shape': a.shape,
                'min': a.min(),
                'max': a.max(),
            }
        )
    for i, m in enumerate(out.pop('movies', []), 1):
        _need('movies', m, ('frames',))
        frames = list(m['frames'])
        if len(frames) < 2:
            raise ValueError(f'movie {m.get("title", "")}: it needs two frames or more')
        if any(f.get_chemical_symbols() != frames[0].get_chemical_symbols() for f in frames):
            raise ValueError(
                f'movie {m.get("title", "")}: every frame must hold the same atoms in the same order'
            )
        if any(np.abs(f.cell[:] - frames[0].cell[:]).max() > 1e-6 for f in frames):
            raise ValueError(
                f'movie {m.get("title", "")}: the cell must stay the same; show a changing cell as structures'
            )
        _store(
            folder,
            f'own_movie{i}.npz',
            x=np.array([f.get_positions() for f in frames], 'f4'),
            cell=np.array(frames[0].cell[:]),
            symbols=np.array(frames[0].get_chemical_symbols()),
        )
        movies.append(
            {**{k: x for k, x in m.items() if k in ('title', 'labels', 'read')}, 'frames': len(frames)}
        )
    structures = []
    for s in out.pop('structures', []):
        s = s if isinstance(s, dict) else {'atoms': s}
        _need('structures', s, ('atoms',))
        structures.append({'title': str(s.get('title') or 'Structure'), 'structure': _record(s['atoms'])})
    more = {'volumes': volumes, 'movies': movies, 'structures': structures}
    return plain({**out, **{k: v for k, v in more.items() if v}})
