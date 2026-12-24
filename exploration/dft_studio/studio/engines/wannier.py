"""Wannier functions with wannier90, shared by the GPAW and Quantum ESPRESSO routes.

Bloch states spread over the whole crystal. A unitary mixing of them gives orbitals that sit on one atom or bond each (maximally localised Wannier
functions, Marzari and Vanderbilt, Phys. Rev. B 56, 12847 (1997)). Nobody has to guess orbitals by hand: a model of the filled bands starts from the
states themselves (SCDM, Damle and Lin, Multiscale Model. Simul. 16, 1392 (2018)), one that also holds empty bands from the valence orbitals of the
atoms. SCDM fails there when empty states of the vacuum lie between the antibonding ones, as in every single layer; see settle() for what is done
about those states.

Files of a job: wannier.win (input), .mmn/.amn/.eig (overlaps, starting guess, energies), .wout (log), _hr.dat (tight-binding Hamiltonian)."""

import glob
import inspect
import json
import math
import os
import re

import numpy as np
from ase.data import atomic_numbers

from ..files import fingerprint, read_json, read_text, write_json
from ..structures import from_dict, kinds, min_distance
from ..symmetries import spglib

SEED = 'wannier'
BOHR = 0.529177210903
READING = 2  # goes up when collect() reads the files differently

# Used inside the scripts of a job (GPAW: calc.py, Quantum ESPRESSO: prepare.py), so that the choice is visible and can be edited there.
WINDOWS = '''
def windows(E, nocc, num_wann, num_bands, first, froz_max=None):
    """Energy windows from the band energies E[k, band] (eV). Bands below `first` are left out; `nocc` counts filled bands from the bottom.

    Returns a dictionary: the frozen window ends just below the lowest energy of the first band that does not fit, and at most 3 eV above the
    lowest empty state. Inside it the Wannier bands equal the DFT bands."""
    e = E[:, first:]
    n = nocc - first
    vbm, cbm = float(e[:, n - 1].max()), float(e[:, n].min())
    out = {'vbm': vbm, 'cbm': cbm, 'isolated': num_bands == num_wann, 'min_energy': float(e.min())}
    if not out['isolated']:
        out['froz_max'] = float(froz_max) + vbm if froz_max is not None else min(float(e[:, num_wann].min()) - 0.1, max(vbm, cbm) + 3.0)
        out['scdm_mu'], out['scdm_sigma'] = out['froz_max'], 2.0
    return out


def write_win(name, cell, symbols, positions, grid, kpoints, num_wann, num_bands, window, orbitals, spinors=False, projections='', keep=False):
    """The wannier90 input file. keep: the orbitals stay on their atoms and as symmetric as the crystal. Four steps of localisation smooth
    the bands between the k-points as well as many do (GaN: 8 meV off instead of 52); with more, the orbitals of GaAs start to lean to one side. The choice
    of the states can break the symmetry too, as in MoS2. symmetry.py tests both and starts again where needed."""
    t = [f'num_wann  = {num_wann}', f'num_bands = {num_bands}', f'num_iter  = {4 if keep else 1000}', 'conv_window = 5', 'conv_tol  = 1.0e-8', 'num_print_cycles = 50',
         'write_hr  = .true.', 'write_tb  = .true.', 'write_xyz = .true.', 'use_ws_distance = .true.']
    if not window['isolated']:
        t += ['dis_num_iter = 500', f"dis_froz_max = {window['froz_max']:.6f}"]
    if spinors:
        t += ['spinors = .true.']
    if orbitals:
        # an orbital is drawn 4 A to every side of its centre, which can lie anywhere in the middle one of these cells
        box = ' '.join(str(2 * int(np.ceil(4.0 / np.linalg.norm(a))) + 1) for a in cell)
        t += ['wannier_plot = .true.', 'wannier_plot_format = cube', f'wannier_plot_supercell = {box}', 'wannier_plot_radius = 4.0', f'wannier_plot_list = 1-{min(num_wann, 12)}']
    if projections:
        t += ['begin projections', projections, 'end projections']
    t += ['begin unit_cell_cart', 'ang'] + ['  '.join(f'{v:.10f}' for v in a) for a in cell] + ['end unit_cell_cart', 'begin atoms_frac']
    t += [f'{s}  ' + '  '.join(f'{v:.10f}' for v in p) for s, p in zip(symbols, positions)] + ['end atoms_frac', 'mp_grid = {} {} {}'.format(*grid), 'begin kpoints']
    t += ['  '.join(f'{v:.10f}' for v in k) for k in kpoints] + ['end kpoints']
    with open(name, 'w') as f:
        f.write('\\n'.join(t) + '\\n')
'''

# Used inside overlaps.py (GPAW) and window.py (Quantum ESPRESSO), once the overlaps with the orbitals of the atoms are known.
SETTLE = '''
def settle(window, fixed=False, least=0.02, clear=0.5):
    """Looks at how much of every state the orbitals of the atoms hold (wannier.amn, for orthogonal orbitals), and settles which states take part.

    A free wave in the vacuum next to a layer holds next to nothing of them. States above the gap with less than `least` are left out, or the choice of
    the best subspace would trade antibonding orbitals for such waves: they move behind the others, to energies outside the window. The part that is
    reproduced exactly ends below the first state with less than `clear`, unless its end was chosen by hand (fixed). States of one energy stay together, or
    the orbitals would lose the symmetry of the crystal; the highest ones at every k-point are left out, because their partners may be missing.
    The same idea: Qiao, Pizzi and Marzari, npj Comput. Mater. 9, 208 (2023)."""
    if window['isolated']:
        return window
    with open('wannier.amn') as f:
        title = f.readline()
        nb, nk, nw = (int(v) for v in f.readline().split())
        a = np.loadtxt(f)
    A = np.empty((nk, nw, nb, 2))
    A[a[:, 2].astype(int) - 1, a[:, 1].astype(int) - 1, a[:, 0].astype(int) - 1] = a[:, 3:]
    E = np.loadtxt('wannier.eig')[:, 2].reshape(nk, nb)
    share = (A**2).sum(axis=(1, 3))
    highest = np.zeros(E.shape, bool)
    for k in range(nk):
        group = np.r_[0, np.cumsum(np.diff(E[k]) > 2e-3)]
        share[k] = (np.bincount(group, share[k]) / np.bincount(group))[group]
        highest[k] = group == group[-1]
    out = dict(window)
    low = E[(share < clear) & (E > window['vbm'] + 1e-3)]
    if len(low) and not fixed:
        out['froz_max'] = max(min(window['froz_max'], float(low.min()) - 0.05), window['vbm'] + 1e-3)
    drop = ((share < least) | highest) & (E > out['froz_max'])
    for k in range(nk):                                            # as many as there are orbitals must stay
        best = np.argsort(-share[k], kind='stable')[:nw]
        drop[k, best] = False
    out['left_out'] = float(drop.mean())
    # near 0 where one orbital cannot be made of the states that are there: the antibonding ones lie above the highest band
    held = A[..., 0] + 1j * A[..., 1]
    out['weakest'] = min(float(np.linalg.svd(held[k][:, ~drop[k]], compute_uv=False)[-1]) for k in range(nk))
    top = float(E.max()) + 1
    lines = []
    with open('wannier.win') as f:
        for x in f.read().splitlines():
            if x.startswith('dis_froz_max'):
                x = f"dis_froz_max = {out['froz_max']:.6f}\\ndis_win_max = {top:.6f}"
            if not x.startswith('dis_win_max'):
                lines.append(x)
    with open('wannier.win', 'w') as f:
        f.write('\\n'.join(lines) + '\\n')
    if not drop.any():
        return out

    order = np.argsort(drop, axis=1, kind='stable')
    np.save('order.npy', order)                                    # for spin.py
    E[drop] = top + 1000
    with open('wannier.eig', 'w') as f:
        f.writelines(f'{n + 1} {k + 1} {E[k, order[k, n]]:.12f}\\n' for k in range(nk) for n in range(nb))
    with open('wannier.amn', 'w') as f:
        f.write(title + f'{nb} {nk} {nw}\\n')
        for k in range(nk):
            f.writelines(f'{n + 1} {m + 1} {k + 1} {x:.12f} {y:.12f}\\n' for m in range(nw) for n, (x, y) in enumerate(A[k, m, order[k]]))
    with open('wannier.mmn') as old, open('new.mmn', 'w') as f:    # lines run over the first state, then over the second one
        f.write(old.readline() + old.readline())
        for head in old:
            i, j = (int(v) - 1 for v in head.split()[:2])
            block = np.array([old.readline() for _ in range(nb * nb)], dtype=object).reshape(nb, nb)
            f.write(head)
            f.writelines(block[order[j]][:, order[i]].ravel())
    os.replace('new.mmn', 'wannier.mmn')
    for name in glob.glob('UNK*'):                                 # the wave functions for drawing: Fortran records
        with open(name, 'rb') as f:
            data = f.read()
        records, at = [], 0
        while at < len(data):
            size = 8 + int(np.frombuffer(data, np.int32, 1, at)[0])
            records.append(data[at:at + size])
            at += size
        each = (len(records) - 1) // nb                            # two per state with spin-orbit coupling
        k = int(np.frombuffer(records[0], np.int32, 6)[4]) - 1
        with open(name, 'wb') as f:
            f.write(records[0])
            for n in order[k]:
                f.write(b''.join(records[1 + each * n:1 + each * (n + 1)]))
    return out
'''


SPIN = '''"""{title}: the spin of the orbitals and between them, on the grid of k-points. Written by DFT Studio.

pw2wannier90.x wrote the spin between the Bloch states (wannier.spn), wannier90 how the orbitals are made of these states (wannier.chk).
Run after wannier90.x:   python3 spin.py   (needs numpy and scipy)"""
import os

import numpy as np
from scipy.io import FortranFile


def mixing(path):
    """k [k, 3] and V [k, state, orbital] with orbital_n = sum_m V_mn state_m, from the checkpoint of wannier90."""
    with FortranFile(path) as f:
        whole = lambda: f.read_ints(np.int32)
        f.read_record('S1')                                        # date
        bands = int(whole()[0])
        f.read_record('S1'), f.read_record('S1'), f.read_reals(), f.read_reals()     # bands left out, the cell and its reciprocal
        points = int(whole()[0])
        whole()
        k = f.read_reals().reshape(points, 3)
        whole()
        orbitals = int(whole()[0])
        f.read_record('S1')
        square = lambda rows: f.read_record('c16').reshape(points, orbitals, rows).swapaxes(1, 2)     # Fortran runs over the rows first
        if whole()[0]:                                             # a subspace was chosen among more states
            f.read_reals()
            inside = whole().reshape(points, bands) != 0
            many, best = whole(), square(bands)
            U, V = square(orbitals), np.zeros((points, bands, orbitals), complex)
            for i in range(points):
                V[i, inside[i]] = best[i, :many[i]] @ U[i]
            return k, V
        return k, square(orbitals)


def spins(path):
    """<state m | sigma_x, sigma_y, sigma_z | state n>: [k, 3, m, n]."""
    with open(path) as f:
        f.readline()
        bands, points = (int(x) for x in f.readline().split())
        x = np.array(f.read().split(), float).reshape(points, -1, 3, 2)
    x = x[..., 0] + 1j * x[..., 1]
    S = np.zeros((points, 3, bands, bands), complex)
    n, m = np.tril_indices(bands)                                  # the file runs over n, and over m <= n
    S[:, :, n, m] = x.conj().swapaxes(1, 2)
    S[:, :, m, n] = x.swapaxes(1, 2)
    return S


if __name__ == '__main__':
    k, V = mixing('wannier.chk')
    S = spins('wannier.spn')
    if os.path.exists('order.npy'):                                # window.py moved states behind the others
        order = np.load('order.npy')
        S = np.stack([s[:, o][:, :, o] for s, o in zip(S, order)])
    S = V.conj().swapaxes(1, 2)[:, None] @ S @ V[:, None]
    np.savez_compressed('spin.npz', k=k, S=S.astype(np.complex64))
    print('spin of the orbitals along z:', np.diagonal(S[:, 2].mean(0)).real.round(3))
'''


SYMMETRY = '''"""{title}: orbitals as symmetric as the crystal. Written by DFT Studio.

1. Between the momenta of the grid the bands follow from the coupling of orbitals in different cells. Where two cells of the crystal that the grid stands
for are equally far, both count. wannier90 measures from the middle of every orbital, which can lie a little beside its atom (p orbitals of a layer: one to
the left, one to the right); then only one of the two counts, and the symmetry is lost. Here the distances run from atom to atom.
2. wannier90 first chooses the states that the orbitals are made of, then makes the orbitals smaller, both step by step. On the way they can leave the
shapes of the atoms for others that lean to one side. This is tested: the bands at momenta that the symmetry makes alike must be the same. If they are not,
wannier90 is asked again: with the states that the orbitals of the atoms choose, then for these orbitals as they are.
Run after wannier90.x:   python3 symmetry.py wannier90.x   (needs numpy)"""
import json
import os
import re
import subprocess
import sys

import numpy as np

SEED = 'wannier'
CELL = np.array({cell})
ATOMS = np.array({atoms})
GRID = {grid}
ALIKE = {alike}    # the bands at the momenta k and k @ M (fractions, as a row) are the same, and those at -k
LIMIT = 5.0                                                        # meV


{model}

def from_atoms():
    """Writes wannier_wsvec.dat again: for every coupling the equally near copies in the crystal of the grid, now measured between atoms."""
    with open(SEED + '_centres.xyz') as f:
        n = int(f.readline()) - len(ATOMS)
        f.readline()
        middle = np.array([f.readline().split()[1:4] for _ in range(n)], float)
    cells = np.round((middle[:, None] - ATOMS) @ np.linalg.inv(CELL))
    far = np.linalg.norm(middle[:, None] - ATOMS - cells @ CELL, axis=2)
    atom = far.argmin(1)
    place = np.array([ATOMS[a] + cells[i, a] @ CELL for i, a in enumerate(atom)])
    if len(ATOMS) > 1:                                             # an orbital between two atoms belongs to neither
        near = np.sort(far, axis=1)
        if (near[:, 0] > 0.8 * near[:, 1]).any():
            return False
    T = np.stack(np.meshgrid(*[np.arange(-2, 3) * g for g in GRID], indexing='ij'), -1).reshape(-1, 3)
    spots, which = np.unique(np.round(place, 6), axis=0, return_inverse=True)
    which = which.ravel()
    with open(SEED + '_wsvec.dat', 'w') as f:
        f.write('## equally near copies, measured from atom to atom by symmetry.py\\n')
        for r in TightBinding('.').R:
            d = np.linalg.norm(((r + T) @ CELL)[:, None, None] + spots[None] - spots[:, None], axis=3)
            close = d < d.min(0) + 1e-4
            rows = [[f'{{t.sum()}}\\n' + ''.join('%d %d %d\\n' % tuple(x) for x in T[t]) for t in line] for line in close.transpose(1, 2, 0)]
            for m in range(n):
                for k in range(n):
                    f.write(f'{{r[0]}} {{r[1]}} {{r[2]}} {{m + 1}} {{k + 1}}\\n{{rows[which[m]][which[k]]}}')
    return True


def uneven():
    """The largest difference (meV) between bands that must be the same, up to the end of the window that is reproduced exactly."""
    with open('wannier.win') as f:
        top = re.search(r'dis_froz_max *= *(\\S+)', f.read())
    model, k = TightBinding('.'), np.random.default_rng(0).random((4, 3))
    e = model.bands(k)
    inside = e < float(top[1]) if top else np.ones(e.shape, bool)
    others = [s * k @ np.array(M) for M in ALIKE for s in (1, -1)]
    return 1e3 * max(float(np.abs(model.bands(q) - e)[inside].max(initial=0)) for q in others)


def make(steps, search):
    """wannier90 once more, with other numbers of steps for the size of the orbitals and for the choice of the states they are made of."""
    with open('wannier.win') as f:
        text = f.read()
    text = re.sub(r'(?m)^num_iter .*', f'num_iter  = {{steps}}', text)
    text = re.sub(r'(?m)^dis_num_iter .*', f'dis_num_iter = {{search}}', text)
    with open('wannier.win', 'w') as f:
        f.write(text)
    subprocess.run([sys.argv[1], SEED], check=True)
    from_atoms()


if not from_atoms():
    print('Some orbitals lie between atoms; their distances stay as wannier90 measured them.')
settings, off = [(4, 500), (4, 0), (0, 0)], [uneven()]            # from the smoothest bands to the orbitals as the atoms start them
print(f'Bands that must be the same differ by up to {{off[0]:.3g}} meV')
while off[-1] > LIMIT and len(off) < len(settings):
    make(*settings[len(off)])
    off.append(uneven())
    print(f'After {{settings[len(off) - 1]}} steps for size and states: {{off[-1]:.3g}} meV')
best = off.index(min(off))
if best < len(off) - 1:                                            # none is good enough: the best one
    make(*settings[best])
with open('symmetry.json', 'w') as f:
    json.dump({{'tried_meV': off, 'meV': off[best], 'steps': settings[best]}}, f)
'''


def symmetry(job, grid):
    """The step that keeps the orbitals symmetric, and its script. Opposite momenta count as alike: magnets are refused (advisor.check)."""
    at = from_dict(job['structure'])
    found = spglib and spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), kinds(at)), symprec=1e-3)
    turns = np.unique(found['rotations'], axis=0).tolist() if found else [np.eye(3, dtype=int).tolist()]
    text = SYMMETRY.format(
        title=job['name'],
        cell=np.round(at.cell[:], 10).tolist(),
        atoms=np.round(at.positions, 10).tolist(),
        grid=tuple(grid),
        alike=turns,
        model=inspect.getsource(TightBinding),
    )
    return text, {
        'name': 'symmetry',
        'label': 'Symmetry of the orbitals',
        'cmd': ['@studio', 'symmetry.py', '@wannier90'],
        'out': 'symmetry.out',
        'kind': 'script',
    }


def step(name, label, options=()):
    """One wannier90 run as a job step."""
    return {
        'name': name,
        'label': label,
        'cmd': ['@wannier90', *options, SEED],
        'out': name + '.out',
        'kind': 'wannier90',
    }


# ---------------------------------------------------------------- how many functions
def chemical(symbol):
    """(chemical valence electrons, valence orbitals) of a neutral atom: s for groups 1-2, s+d for the d-block, s+p for the rest."""
    z = atomic_numbers[symbol]
    noble = [0, 2, 10, 18, 36, 54, 86, 118]
    period = next(i for i, n in enumerate(noble) if z <= n)
    column = z - noble[period - 1]
    width = noble[period] - noble[period - 1]
    if period == 1:
        return column, 1
    if column <= 2:
        return column, 1
    to_end = width - column  # 0 for a noble gas
    if to_end <= 5:
        return 8 - to_end, 4
    if (
        width == 32 and column <= 16
    ):  # lanthanides and actinides; from lutetium on the f shell is a filled one, like the semicore
        return column, 13
    return (column if width == 18 else column - 14), 6


def orbitals(symbols, electrons):
    """Number of Wannier functions for the valence and the lowest empty bands together: one per valence orbital plus one per semicore pair.
    `electrons` maps an element to the number of electrons its pseudopotential or dataset treats."""
    n = 0
    for s in symbols:
        chem, orb = chemical(s)
        n += orb + max(0, int(round((electrons[s] - chem) / 2)))
    return n


def plan(job, nel, electrons, spinors=False):
    """Which bands go in: {first, num_wann, num_bands, grid, orbitals} from the options of a job."""
    o = job['params'].get('options') or {}
    # filled and empty bands, in orbitals that stay on their atoms: a cut must run between them, and the symmetry of the crystal must survive
    if job['goal'] in ('edges', 'berry'):
        o = {**o, 'bands': 'all', 'keep': True, 'orbitals': False}
    if (
        abs(nel / 2 - round(nel / 2)) > 1e-3
    ):  # with spin-orbit coupling too: at k = 0 the bands still come in pairs
        raise ValueError(
            'An odd number of electrons per cell: this material is a metal or magnetic, for which Wannier functions are not set up in Studio.'
        )
    x = 2 if spinors else 1
    nocc = int(round(nel)) if spinors else int(round(nel / 2))
    first = int(o.get('skip') or 0)
    if not 0 <= first < nocc:
        raise ValueError(f'Bands to leave out must be between 0 and {nocc - 1}.')
    sy = [a[0] for a in job['structure']['atoms']]
    if (o.get('bands') or 'valence') == 'valence':
        nw = nb = nocc - first
    else:
        nw = int(o.get('num_wann') or 0) or x * orbitals(sy, electrons) - first
        nw = max(nw, nocc - first + x)
        nb = nw + max(
            4 * x, math.ceil(0.6 * nw), min(3 * nw, x * free_bands(job['structure'], reach(job['structure'])))
        )
    k = [
        int(v)
        for v in o.get('wkpts') or [max(2, math.ceil(0.6 * v)) if v > 1 else 1 for v in job['params']['kpts']]
    ]
    return {
        'first': first,
        'nocc': nocc,
        'num_wann': nw,
        'num_bands': nb,
        'grid': mesh(job['structure'], k),
        'orbitals': bool(o.get('orbitals', True)),
        'froz_max': o.get('froz_max'),
        'projections': str(o.get('projections_text') or '').strip(),
        'start': 'bands' if nb == nw else o.get('start') or 'atoms',
        'keep': bool(o.get('keep')) and nb > nw,
    }


def around_origin(at):
    """The same crystal with its atoms as close to the origin as they can be; a layer or a molecule in its empty cell sits with its middle there.

    wannier90 finds the place x of an orbital from the phase 2 pi x / (cell length times number of k-points), which has two meanings at pi. With one
    k-point across a layer that is half the height of the cell, just where a layer in the middle of its cell would be."""
    at = at.copy()
    x = at.get_scaled_positions(wrap=True)
    for i in range(3):
        s = np.sort(x[:, i])
        gaps = np.diff(np.r_[s, s[0] + 1])
        k = int(np.argmax(gaps))
        if gaps[k] > 0.4:
            x[:, i] -= s[k] + gaps[k] / 2 - 0.5
        x[:, i] -= np.ceil(x[:, i] - 0.5 - 1e-9)
    at.set_scaled_positions(x)
    return at


def mesh(structure, grid):
    """The k-points for the orbitals, with at least two where atoms lie more than a third of the cell from the origin: see around_origin()."""
    far = np.abs(np.array([a[1:4] for a in structure['atoms']], float)).max(axis=0)
    return [2 if n == 1 and x > 1 / 3 else int(n) for n, x in zip(grid, far)]


def reach(structure):
    """How high (eV) the antibonding bands go: as one over the square of the shortest bond. Graphene, 1.42 A, needs 28 eV: with two bands fewer, one of
    its orbitals cannot be made at some momenta, and the whole model is wrong."""
    closest = min_distance(from_dict(structure))
    return float(np.clip(60 / closest['d'] ** 2, 20, 35)) if closest else 20.0


def free_bands(structure, reach=20.0):
    """Bands of free electrons up to `reach` eV in this cell, which lie between the antibonding ones."""
    volume = abs(np.linalg.det(np.array(structure['cell'], float)))
    return math.ceil(volume * (reach / 3.80998) ** 1.5 / (6 * math.pi**2))


def choose(shells, number):
    """Which atomic shells start a model of `number` functions: all of them, without the deepest if there are too many. shells: [(energy, functions)].
    None if that does not come out even."""
    keep = sorted(range(len(shells)), key=lambda i: shells[i][0])
    while keep and sum(shells[i][1] for i in keep) > number:
        keep.pop(0)
    return sorted(keep) if sum(shells[i][1] for i in keep) == number else None


def grid_points(n):
    """Full k-point grid in the order wannier90 expects."""
    return [[i / n[0], j / n[1], k / n[2]] for i in range(n[0]) for j in range(n[1]) for k in range(n[2])]


# ---------------------------------------------------------------- reading wannier90 output
def read_wout(text):
    """Centres (A), spreads (A^2) and the parts of the total spread from the final state of a .wout file; None while it is still running."""
    i = text.rfind('Final State')
    if i < 0:
        return None
    t = text[i:]
    w = re.findall(
        r'WF centre and spread\s+\d+\s+\(\s*(-?[\d.]+),\s*(-?[\d.]+),\s*(-?[\d.]+)\s*\)\s+(-?[\d.]+)', t
    )

    def omega(k):
        m = re.search(r'Omega ' + k + r'\s+=\s+(-?[\d.]+)', t)
        return float(m[1]) if m else None

    return {
        'centres': [[float(v) for v in r[:3]] for r in w],
        'spreads': [float(r[3]) for r in w],
        'omega': {'I': omega('I'), 'D': omega('D'), 'OD': omega('OD'), 'total': omega('Total')},
        'converged': 'convergence criteria satisfied' in text or 'Wannierisation convergence' in text,
        'cycles': len(re.findall(r'<-- CONV', text)),
    }


class TightBinding:
    """The Hamiltonian between Wannier functions, H_mn(R), and the bands it gives at any k-point."""

    def __init__(self, folder, seed=SEED):
        with open(os.path.join(folder, seed + '_hr.dat'), encoding='utf-8') as f:
            f.readline()
            self.n, nr = int(f.readline()), int(f.readline())
            deg = []
            while len(deg) < nr:
                deg += [int(v) for v in f.readline().split()]
            d = np.loadtxt(f, ndmin=2)
        n = self.n
        d = d.reshape(nr, n, n, 7)  # the first index m runs fastest in the file
        self.R = d[:, 0, 0, :3].astype(int)
        self.H = (d[..., 5] + 1j * d[..., 6]).transpose(0, 2, 1) / np.array(deg)[:, None, None]
        self.shifts = self._shifts(os.path.join(folder, seed + '_wsvec.dat'))

    def _shifts(self, path):
        """Lattice vectors that bring each pair of functions closest together: {(R, m, n): [T, ...]} as flat arrays, or None without the file."""
        if not os.path.exists(path):
            return None
        index = {tuple(r): i for i, r in enumerate(self.R)}
        rows = []
        with open(path, encoding='utf-8') as f:
            f.readline()
            for line in f:
                a = [int(v) for v in line.split()]
                k = int(f.readline())
                for _ in range(k):
                    t = [int(v) for v in f.readline().split()]
                    rows.append((index[tuple(a[:3])], a[3] - 1, a[4] - 1, k, *t))
        return np.array(rows)

    def bands(self, k):
        """Energies (eV), sorted, at the k-points k[:, 3] (fractional)."""
        k = np.atleast_2d(np.asarray(k, float))
        out = np.empty((len(k), self.n))
        if self.shifts is not None:
            s = self.shifts
            t = self.R[s[:, 0]] + s[:, 4:]
            h = self.H[s[:, 0], s[:, 1], s[:, 2]] / s[:, 3]
            flat = s[:, 1] * self.n + s[:, 2]
        for i, q in enumerate(k):
            if self.shifts is not None:
                v = h * np.exp(2j * np.pi * (t @ q))
                m = np.bincount(flat, v.real, self.n**2) + 1j * np.bincount(flat, v.imag, self.n**2)
                m = m.reshape(self.n, self.n)
            else:
                m = np.tensordot(np.exp(2j * np.pi * (self.R @ q)), self.H, 1)
            out[i] = np.linalg.eigvalsh((m + m.conj().T) / 2)
        return out


def where(centre, cell, symbols, positions):
    """Plain words for the place of a Wannier function: on an atom, in a bond, or between atoms."""
    p, C = np.array(positions), np.array(cell)
    shift = np.array([[i, j, k] for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3)])
    q = (p[:, None] + shift[None]) @ C - np.array(centre)
    d = np.linalg.norm(q, axis=2)
    order = np.argsort(d, axis=None)[:2]
    (a, sa), (b, sb) = [np.unravel_index(i, d.shape) for i in order]
    da, db = d[a, sa], d[b, sb]
    na, nb = f'{symbols[a]}{a + 1}', f'{symbols[b]}{b + 1}'
    if da < 0.25:
        return {'kind': 'atom', 'text': f'on {na}', 'atoms': [int(a)]}
    bond = np.linalg.norm(q[a, sa] - q[b, sb])
    if da + db < 1.08 * bond:
        x = da / (da + db)
        if x < 0.42:
            return {'kind': 'bond', 'text': f'{na}-{nb} bond, closer to {na}', 'atoms': [int(a), int(b)]}
        return {'kind': 'bond', 'text': f'middle of the {na}-{nb} bond', 'atoms': [int(a), int(b)]}
    return {'kind': 'near', 'text': f'near {na}, {da:.2f} A from its centre', 'atoms': [int(a)]}


def read_cube(path, points=44):
    """An orbital on a grid of at most `points` per edge: {shape, cell, origin (A), min, max, data (base64 of 32-bit floats)}."""
    import base64

    with open(path, encoding='utf-8') as f:
        f.readline()
        f.readline()
        a = f.readline().split()
        nat, origin = abs(int(a[0])), np.array(a[1:4], float) * BOHR
        g = [f.readline().split() for _ in range(3)]
        for _ in range(nat):
            f.readline()
        d = np.array(f.read().split(), np.float32)
    n = [int(x[0]) for x in g]
    step = np.array([[float(v) for v in x[1:4]] for x in g]) * BOHR
    d = d.reshape(n)
    s = [max(1, math.ceil(m / points)) for m in n]
    d = d[:: s[0], :: s[1], :: s[2]]
    step = step * np.array(s)[:, None]
    return {
        'shape': list(d.shape),
        'cell': (step * np.array(d.shape)[:, None]).tolist(),
        'origin': origin.tolist(),
        'periodic': False,
        'min': float(d.min()),
        'max': float(d.max()),
        'data': base64.b64encode(d.astype('<f4').tobytes()).decode(),
        'info': 'Wannier function (sign shows the two lobes)',
    }


def collect(folder, structure, dft=None, window=None, first=0):
    """Everything about the Wannier functions. `dft` is {x, ticks, e[k][band], kpts}: bands computed directly, to judge the interpolation."""
    w = read_wout(read_text(os.path.join(folder, SEED + '.wout')))
    hr = os.path.join(folder, SEED + '_hr.dat')
    if not w or not os.path.exists(hr):
        return None
    cache, made = os.path.join(folder, 'wannier.json'), [READING, fingerprint(hr), window]
    old = read_json(cache)
    if old and old.get('made') == made and (old.get('bands') or not dft):
        return old
    w['made'] = made
    cell = structure['cell']
    sy, pos = [a[0] for a in structure['atoms']], [a[1:4] for a in structure['atoms']]
    inv = np.linalg.inv(np.array(cell))
    w['functions'] = [
        dict(where(c, cell, sy, pos), spread=s, centre=c, frac=(np.array(c) @ inv).tolist())
        for c, s in zip(w['centres'], w['spreads'])
    ]
    tb = TightBinding(folder)
    w['num_wann'] = tb.n
    w['window'] = window
    w['symmetry_meV'] = read_json(os.path.join(folder, 'symmetry.json'), {}).get('meV')
    e, k = _grid_energies(folder)
    if (
        e is not None and e.shape[1] >= tb.n
    ):  # at the grid points the interpolation must return the DFT energies inside the frozen window
        top = (window or {}).get('froz_max', math.inf)
        i = tb.bands(k)
        m = e[:, : tb.n] < top
        w['grid_error_meV'] = float(np.abs(i - e[:, : tb.n])[m].max() * 1e3)
    if dft:
        top = (window or {}).get('froz_max', math.inf)
        if 'cbm' in (window or {}):  # what counts are the bands around the gap
            top = min(top, max(window['vbm'], window['cbm']) + 1.0)
        i = tb.bands(dft['kpts'])
        d = np.array(dft['e'])[:, first : first + tb.n]
        w['bands'] = {'x': dft['x'], 'ticks': dft['ticks'], 'e': i.tolist()}
        m = (d < top) if d.shape[1] == tb.n else np.zeros(d.shape, bool)
        if m.any():
            q = (i - d)[m] * 1e3
            w['path_error_meV'] = {'rms': float(np.sqrt((q**2).mean())), 'max': float(np.abs(q).max())}
    cubes = sorted(glob.glob(os.path.join(folder, SEED + '_0*.cube')))
    if cubes:
        grids = {}
        for c in cubes:
            n = int(re.search(r'_(\d+)\.cube$', c)[1])
            grids[f'wannier {n}'] = read_cube(c)
        with open(os.path.join(folder, 'grids.json'), 'w', encoding='utf-8') as f:
            json.dump(grids, f)
        w['orbitals'] = len(cubes)
    write_json(cache, w)
    return w


def _grid_energies(folder):
    """Energies E[k, band] of the .eig file and the k-points of the .win file."""
    t, p = read_text(os.path.join(folder, SEED + '.win')), os.path.join(folder, SEED + '.eig')
    m = re.search(r'begin kpoints\n(.*?)end kpoints', t, re.S)
    if not m or not os.path.exists(p):
        return None, None
    k = np.array([[float(v) for v in l.split()] for l in m[1].strip().splitlines()])
    d = np.loadtxt(p)
    return d[:, 2].reshape(len(k), -1), k
