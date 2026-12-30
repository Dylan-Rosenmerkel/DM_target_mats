"""The model behind a run: orbitals in a cell and the energies between them, from Wannier functions or from a Hamiltonian that a person wrote.

A run holds it as the files of wannier90 or, shorter, as model.npz (see hamiltonian.py). The pages about edges and about curvature ask here what
kind of model it is, so that both kinds are treated alike. A run of the built-in engine holds no orbitals but the bands around single momenta,
planewave/patches.py: enough for the page about curvature, not for edges."""

import os
from concurrent.futures import ThreadPoolExecutor
from typing import NamedTuple

import numpy as np

from . import structures as S
from .files import fingerprint
from .hamiltonian import Hamiltonian

FILE, HOPS, PATCHES = 'model.npz', 'wannier_hr.dat', 'patches.npz'


CLOSED = 5e-3  # eV: bands from Wannier functions are not more exact


class Facts(NamedTuple):
    filled: int  # bands of the model below the gap
    level: float  # the same for a metal, where it need not be a whole number
    double: bool  # each band stands for both spins
    reversal: bool  # the same with time running backwards: what holds at k holds, reversed, at -k
    own: bool  # written by a person: its symmetry is that of the energies, not that of the atoms drawn
    paired: bool  # a superconductor: excitations instead of electrons
    closed: float  # eV: a gap below this counts as none
    scale: float  # eV: 1 for the electrons of a crystal, less for a model with narrow bands


def threads():
    return max(1, min(8, (os.cpu_count() or 2) - 1))


def together(work, parts):
    """[work(p) for p in parts] on several cores. numpy lets other threads work while it handles matrices; the inverses and eigenvalues of scipy do not.
    Parts whose matrices fit into the cache of the processor, some 100 kB each, take a fraction of the time that large ones do."""
    with ThreadPoolExecutor(threads()) as pool:
        return list(pool.map(work, parts))


def compact(folder):
    """The model of a run as a Hamiltonian, or None if there are only the files of wannier90."""
    p = os.path.join(folder, FILE)
    return Hamiltonian.load(p) if os.path.exists(p) else None


def stamp(folder):
    """Changes when the model does."""
    paths = [os.path.join(folder, f) for f in (FILE, PATCHES, HOPS)]
    return fingerprint(next((p for p in paths if os.path.exists(p)), paths[-1]))


def exists(folder):
    return any(os.path.exists(os.path.join(folder, f)) for f in (FILE, HOPS))


def facts(job, folder):
    own = job['goal'] == 'hamiltonian'
    if job['engine'] == 'builtin' and not own:
        with np.load(os.path.join(folder, PATCHES)) as f:
            level = float(f['level'] - f['firsts'].max())
        n = int(np.ceil(level - 1e-6))
        return Facts(n, level, not job['params'].get('soc'), True, False, False, CLOSED, 1.0)
    if not own:
        plan = job['meta']['plan']
        n = plan['nocc'] - plan['first']
        return Facts(
            n, n, not job['params'].get('soc'), not job['params'].get('spin'), False, False, CLOSED, 1.0
        )
    h = compact(folder)
    n = int(np.clip(np.ceil(h.filled - 1e-6), 1, h.n - 1))
    scale = float(np.clip(np.ptp(h.bands(h.zone(5))) / 5, 1e-6, 1.0))
    return Facts(n, h.filled, h.double, h.reversal() is True, True, h.paired, h.closed(), scale)


def atoms(job):
    """(crystal, name of every atom): 'Mo', or for a lattice without atoms the name of what sits there."""
    at = S.from_dict(job['structure'])
    return at, job['structure'].get('labels') or at.get_chemical_symbols()
