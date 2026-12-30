"""What the readers of foreign outputs share: the record they all fill in, and what can be told from a list of k-points and energies."""

import itertools

import numpy as np

from . import methods as M
from . import tools as T
from .engines import qe_output


class ImportProblem(ValueError):
    """Something the user can act on; the text is shown as it is."""


class NoResults(ImportProblem):
    """A file that is not meant to hold results, such as an input file."""


def record(program, path, **kw):
    """What one file says about one calculation. Energies in eV, lengths in Angstrom, None: not in the file."""
    r = {
        'engine': 'other',
        'program': program,
        'version': '',
        'file': path,
        'at': None,  # final structure (ase.Atoms)
        'frames': [],  # [{cell, pos, e, fmax, pressure_GPa}] of a relaxation
        'energy': None,
        'forces': None,
        'moment': None,
        'functional': None,  # id in methods.FUNCTIONALS
        'functional_text': '',
        'ecut': None,
        'kgrid': None,
        'smearing': None,
        'soc': False,
        'spin': False,
        'U': {},
        'fmax': None,  # force target of a relaxation
        'cell_relax': False,
        'converged': None,  # relaxation reached its target
        'states': None,  # {e[spin][k][band], occ, kfrac, weights, fermi, nel, noncolin, lsda}
        'path': False,  # the k-points run along lines
        'dos': None,
        'optics': None,
        'scf_ok': None,  # electronic convergence
        'finished': True,  # None: the file does not say
        'seconds': None,
        'notes': [],  # remarks for the results page: [{level, title, text}]
    }
    r.update(kw)
    return r


# ---------------------------------------------------------------- k-points and band edges
def _distinct(v, tol=2e-3):
    """How many different values there are; outputs carry four digits, so close ones count as equal."""
    return 1 + int((np.diff(np.sort(v)) > tol).sum())


def is_path(k, weights=None):
    """Do these k-points (fractions) run along lines, as for a band structure, rather than fill a grid?"""
    k = np.asarray(k, float)
    if len(k) < 8:
        return False
    axes = [_distinct(k[:, i]) for i in range(3)]
    if sum(n > 1 for n in axes) == 1:
        return True  # one straight line
    if np.prod(axes) <= 1.01 * len(k):
        return False  # a full grid
    if weights is not None and np.ptp(weights) > 1e-6 * max(1e-12, np.max(np.abs(weights))):
        return False  # symmetry-reduced grid
    d = np.diff(k, axis=0)
    d = d[np.linalg.norm(d, axis=1) > 1e-7]
    if len(d) < 6:
        return False
    same = np.linalg.norm(np.diff(d, axis=0), axis=1) < 0.02 * np.linalg.norm(d[1:], axis=1) + 1e-6
    return bool(same.mean() > 0.55)


def grid_of(k, at, weights=None):
    """The regular grid (with Gamma) behind a list of k-points, or None.

    Only returned when the list has exactly the points that symmetry leaves of this grid. A list reduced by symmetry need not show the full
    division on every axis; the weight of Gamma, one part in N, then tells the number of points N."""
    k = np.asarray(k, float)
    zero = np.flatnonzero(np.abs(k - np.round(k)).max(axis=1) < 1e-4)
    if not len(zero):
        return None
    n = [
        next((m for m in range(1, 61) if np.abs(v * m - np.round(v * m)).max() < 1e-3 * m), None) for v in k.T
    ]
    if None in n:
        return None
    total = None
    if weights is not None and weights[zero[0]] > 0:
        total = round(float(np.sum(weights) / weights[zero[0]]))
    options = [tuple(n), (max(n),) * 3] + sorted(itertools.product(sorted(set(n)), repeat=3))
    for grid in dict.fromkeys(options):
        N = int(np.prod(grid))
        if total in (None, N) and (len(k) == N or len(k) == T.ibz(at, grid)):
            return list(grid)
    return None


def line_axis(k, cell):
    """Distance along a band path (2 pi per Angstrom) and the names of its corners, [[x, name], ...].

    Outputs give k-points with four to eight digits, so directions are compared with a tolerance of one unit in the fourth digit.
    A single step that belongs to neither neighbour is a jump to the start of another line and gets no length."""
    from ase.dft.kpoints import get_special_points

    k = np.asarray(k, float)
    rec = np.linalg.inv(np.asarray(cell)).T
    q = k @ rec
    d = np.diff(q, axis=0)
    size = np.linalg.norm(d, axis=1)
    tol = 2.5e-4 * np.linalg.norm(rec, axis=1).max()
    same = np.linalg.norm(np.diff(d, axis=0), axis=1) < tol + 0.02 * size[1:]
    before, after = np.r_[False, same], np.r_[same, False]
    jump = ~before & ~after & (np.arange(len(d)) > 0) & (np.arange(len(d)) < len(d) - 1)
    jump[1:] &= ~jump[:-1]
    x = np.r_[0, np.cumsum(np.where(jump, 0, size))]
    corners = [0] + [i + 1 for i in range(len(same)) if not same[i]] + [len(k) - 1]
    try:
        special = get_special_points(cell)
    except (ValueError, RuntimeError):
        special = {'G': np.zeros(3)}

    def name(p):
        for whole in (False, True):  # the point itself first, then one that differs by a reciprocal vector
            for label, s in special.items():
                e = p - s
                if np.abs(e - np.round(e) if whole else e).max() < 6e-4:
                    return label
        return '(' + ' '.join(f'{v:.3g}' for v in np.round(p, 4) + 0.0) + ')'

    ticks = [[float(x[i]), name(k[i])] for i in dict.fromkeys(corners)]
    ticks = [v for i, v in enumerate(ticks) if v not in ticks[:i]]  # line-mode files list every corner twice
    for i in range(1, len(k) - 1):  # corners that lie on a straight line, such as Gamma between -X and X
        if i not in corners and np.abs(k[i]).max() < 6e-4:
            ticks.append([float(x[i]), 'G'])
    return x.tolist(), sorted(ticks, key=lambda v: v[0])


def electrons(x):
    """Valence electrons per cell from the occupations, or from the number of states below the Fermi level."""
    per = 1 if x['noncolin'] or x['lsda'] else 2
    w = np.asarray(x['weights'], float)
    if x.get('occ') is not None and w.sum() > 0:
        n = per * float((np.asarray(x['occ']).sum(axis=2) * (w / w.sum())).sum())
        if abs(n - round(n)) < 0.02:
            return float(round(n))
    if x['fermi'] is None:
        return None
    n = (np.asarray(x['e']) < x['fermi']).sum(axis=(0, 2))
    return float(per * n[0]) if (n == n[0]).all() else None


def band_edges(x):
    """Gap and band edges. With two spins the filled bands are counted per spin, from the occupations when the file has them.

    Comparing energies with the Fermi level alone can fail: some programs put it exactly on the highest filled state."""
    e = np.asarray(x['e'], float)
    ef = x['fermi']
    if not x['lsda']:
        if x.get('nel'):
            return qe_output.band_edges(dict(x, e=e))
        if ef is None:
            return None
    full = np.asarray(x['occ']) > 0.5 if x.get('occ') is not None else e < ef
    n = full.sum(axis=2)
    if (n != n[:, :1]).any():
        return {'metal': True, 'gap': 0.0, 'fermi': ef}
    top = max((e[s, :, m - 1].max() for s, m in enumerate(n[:, 0]) if m > 0), default=None)
    low = min((e[s, :, m].min() for s, m in enumerate(n[:, 0]) if m < e.shape[2]), default=None)
    if top is None or low is None:
        return {'metal': None, 'gap': None, 'vbm': top, 'fermi': ef}
    if low <= top:
        return {'metal': True, 'gap': float(low - top), 'fermi': ef}
    # a level in the middle of the gap separates filled and empty states safely
    return dict(qe_output.band_edges(dict(x, e=e, nel=0.5, fermi=(low + top) / 2)), fermi=ef)


# ---------------------------------------------------------------- functionals by the names that other programs use
def known(name):
    """The name if Studio knows this functional, else None."""
    return name if any(f['id'] == name for f in M.FUNCTIONALS) else None


def by_parts(parts):
    """The functional that consists of these parts of libxc, names or numbers; None if Studio does not know it."""
    names = {str(r['n']): name for name, r in M.libxc().items()}
    parts = {
        names.get(x, x.upper()) for x in (str(p or '').strip() for p in parts) if x not in ('', '0', '--')
    }
    for f in M.FUNCTIONALS:
        if (
            parts
            and not f.get('disp')
            and not f.get('needs_U')
            and set((f['gpaw'] or '').split('+')) == parts
        ):
            return f['id']
    return None
