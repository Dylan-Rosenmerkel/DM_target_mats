"""Crystal structures: build from a library entry or typed-in numbers, read files, analyse, cut slabs, stack interfaces.

A "structure" on the wire is {cell: 3x3 (A), atoms: [[El, x, y, z] fractional, ...]}; inside Python it is an ASE Atoms object.
"""

import io
import itertools
import json
import math
import re
import warnings

import numpy as np
from ase import Atoms
from ase.data import atomic_masses, atomic_numbers, chemical_symbols, covalent_radii
from ase.geometry import cellpar_to_cell, minkowski_reduce

from .planewave.bonds import NONMETAL, close
from .symmetries import spglib

# Origin choice 2 exists
ORIGIN2 = {
    48,
    50,
    59,
    68,
    70,
    85,
    86,
    88,
    125,
    126,
    129,
    130,
    133,
    134,
    137,
    138,
    141,
    142,
    201,
    203,
    222,
    224,
    227,
    228,
}


class StructureError(ValueError):
    pass


def to_dict(at):
    # 12 decimals: with 8, the angle of a hexagonal cell is off by enough for GPAW to miss most of its symmetries
    moments = at.get_initial_magnetic_moments()
    return {
        'cell': np.round(at.cell[:], 12).tolist(),
        'atoms': [
            [s, *np.round(p, 12).tolist()]
            for s, p in zip(at.get_chemical_symbols(), at.get_scaled_positions(wrap=False))
        ],
        **({'moments': np.round(moments, 4).tolist()} if moments.any() else {}),
        **{k: list(at.info[k]) for k in ('axes', 'labels') if k in at.info},
    }


# the usual order of strains and stresses: xx yy zz yz xz xy
VOIGT = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def for_phonopy(d):
    """The structure {cell, atoms} as phonopy wants it. With masses: phonopy has none for elements without stable isotopes. With `moments` it uses only
    symmetries that keep them, and larger cells inherit them."""
    from phonopy.structure.atoms import PhonopyAtoms

    symbols = [a[0] for a in d['atoms']]
    masses = [atomic_masses[atomic_numbers[s]] for s in symbols]
    moments = d.get('moments')
    return PhonopyAtoms(
        symbols=symbols,
        cell=d['cell'],
        scaled_positions=[a[1:4] for a in d['atoms']],
        masses=masses,
        magnetic_moments=moments if any(moments or []) else None,
    )


def _symbols(syms):
    for s in syms:
        if s not in chemical_symbols[1:]:
            raise StructureError(f'"{s}" is not a chemical element')
    return syms


def from_dict(d):
    """Atoms from {cell|cellpar, atoms} (every atom listed) or {cellpar, spacegroup, sites} (asymmetric unit, expanded by symmetry).
    `moments`, one for each listed atom, are the magnetic moments a calculation starts from."""
    try:
        # With a full cell every atom is already listed
        if d.get('spacegroup') not in (None, '') and not d.get('cell'):
            from ase.spacegroup import Spacegroup, crystal

            sg = d['spacegroup']
            sg = int(sg) if str(sg).strip().isdigit() else str(sg).strip()
            sites = d.get('sites') or d.get('atoms')
            els = _symbols([s[0] for s in sites])
            xyz = [[float(v) for v in s[1:4]] for s in sites]
            par = [float(v) for v in d['cellpar']]
            _check_cell(cellpar_to_cell(par))
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                # ase uses origin choice 1 by default; the International Tables / most papers list choice 2 for these groups
                if isinstance(sg, int) and not 1 <= sg <= 230:
                    raise StructureError('space-group number must be 1-230')
                setting = int(d.get('setting') or (2 if Spacegroup(sg).no in ORIGIN2 else 1))
                at = crystal(
                    els,
                    basis=xyz,
                    spacegroup=sg,
                    setting=setting,
                    cellpar=par,
                    onduplicates='keep',
                    symprec=1e-3,
                )
            return Atoms(
                at.get_chemical_symbols(),
                scaled_positions=at.get_scaled_positions(),
                cell=at.cell[:],
                pbc=True,
            )
        cell = (
            np.array(d['cell'], float) if d.get('cell') else cellpar_to_cell([float(v) for v in d['cellpar']])
        )
        _check_cell(cell)
        rows = d.get('atoms') or d.get('sites')
        if not rows:
            raise StructureError('no atoms given')
        # X: a place in a lattice, not an atom, in models that people write themselves
        names = [r[0] for r in rows]
        els = names if 'axes' in d and set(names) == {'X'} else _symbols(names)
        xyz = np.array([[float(v) for v in r[1:4]] for r in rows])
        if not np.isfinite(xyz).all():
            raise StructureError('atomic positions must be numbers')
        moments = d.get('moments')
        if moments and len(moments) != len(els):
            raise StructureError('one magnetic moment for every atom is needed')
        return Atoms(
            els,
            scaled_positions=xyz,
            cell=cell,
            pbc=True,
            magmoms=[float(v) for v in moments] if moments else None,
            info={'axes': [int(i) for i in d['axes']], 'labels': [str(x) for x in d.get('labels') or els]}
            if 'axes' in d
            else None,
        )
    except StructureError:
        raise
    except Exception as e:  # noqa: BLE001
        raise StructureError(f'could not build the structure: {e}') from e


def _check_cell(cell):
    cell = np.asarray(cell, float)
    if cell.shape != (3, 3) or not np.isfinite(cell).all() or abs(np.linalg.det(cell)) < 1:
        raise StructureError('the cell must be three independent vectors in Angstrom (volume above 1 A^3)')


def parse(text, fmt='auto'):
    """Atoms from the text of a structure file (CIF, POSCAR/CONTCAR, XYZ with lattice, QE input or output, XSF, Studio JSON)."""
    import json

    from ase.io import read

    t = text.strip()
    if not t:
        raise StructureError('the file is empty')
    if fmt == 'auto':
        low = t.lower()
        fmt = (
            'json'
            if t[0] in '{['
            else 'cif'
            if '_cell_length_a' in low or low.startswith('data_')
            else 'espresso-in'
            if '&system' in low
            else 'espresso-out'
            if 'program pwscf' in low
            else 'xsf'
            if 'primvec' in low
            else 'extxyz'
            if 'lattice=' in low
            else 'vasp'
        )
    if fmt == 'json':
        d = json.loads(t)
        return from_dict(d.get('structure', d) if isinstance(d, dict) else d)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            at = read(io.StringIO(text if text.endswith('\n') else text + '\n'), format=fmt)
    except Exception as e:  # noqa: BLE001
        raise StructureError(f'could not read this as {fmt}: {e}') from e
    occ = at.info.get('occupancy') or {}
    if any(len(v) > 1 or abs(sum(v.values()) - 1) > 1e-3 for v in occ.values()):
        raise StructureError(
            'this file has partially occupied sites. DFT needs whole atoms: choose an ordered approximation first'
        )
    _check_cell(at.cell[:])
    at.pbc = True
    return Atoms(
        at.get_chemical_symbols(), scaled_positions=at.get_scaled_positions(), cell=at.cell[:], pbc=True
    )


def write(at, fmt):
    """A structure as the text of a file: 'cif', 'vasp' (POSCAR), 'xyz' or 'espresso'. In an XYZ file the lattice stands in the comment line, where
    programs that know extended XYZ find it and others ignore it."""
    from ase.io import write as w

    if fmt == 'cif':
        b = io.BytesIO()
        w(b, at, format='cif')
        return b.getvalue().decode()
    if fmt == 'espresso':
        return _pw_input(at)
    s = io.StringIO()
    if fmt == 'xyz' and at.pbc.any():
        plain = Atoms(at.symbols, at.positions, cell=at.cell, pbc=at.pbc)
        w(s, plain, format='extxyz', columns=['symbols', 'positions'])
    elif fmt == 'vasp':
        w(s, at[np.argsort(at.numbers, kind='stable')], format=fmt, direct=True)
    else:
        w(s, at, format=fmt)
    return s.getvalue()


def _pw_input(at):
    """The part of an input of pw.x that describes the crystal. The names of the pseudopotentials are to be filled in."""
    if abs(at.cell.volume) < 1e-6:
        raise StructureError('Quantum ESPRESSO needs a cell around the molecule.')
    elements = list(dict.fromkeys(at.symbols))
    out = ['&SYSTEM', '  ibrav = 0', f'  nat = {len(at)}', f'  ntyp = {len(elements)}', '/', 'ATOMIC_SPECIES']
    out += [f'  {e:3s} {atomic_masses[atomic_numbers[e]]:9.4f}  {e}.upf' for e in elements]
    out += ['CELL_PARAMETERS angstrom', *('  ' + ' '.join(f'{x:15.9f}' for x in v) for v in at.cell[:])]
    out += ['ATOMIC_POSITIONS crystal']
    out += [
        f'  {e:3s} ' + ' '.join(f'{x:13.9f}' for x in p)
        for e, p in zip(at.symbols, at.get_scaled_positions(wrap=False))
    ]
    return '\n'.join(out) + '\n'


def kinds(at):
    """A number for each atom: the same for atoms of one element that also carry the same magnetic moment."""
    return 1000 * at.numbers + np.rint(10 * at.get_initial_magnetic_moments()).astype(int)


def _std(at, primitive, symprec=1e-3):
    # An order of the moments belongs to its cell
    if spglib is None or at.get_initial_magnetic_moments().any():
        return at
    r = spglib.standardize_cell(
        (at.cell[:], at.get_scaled_positions(), at.numbers), to_primitive=primitive, symprec=symprec
    )
    return at if r is None else Atoms(numbers=r[2], scaled_positions=r[1], cell=r[0], pbc=True)


def shifted_symmetry(at):
    """True when the crystal has symmetries made of a rotation and a shift (screw axes, glide planes) and every shift is a simple
    fraction of the cell, so that a small grid of points can carry it. False for a supercell."""
    if spglib is None:
        return False
    d = spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-5)
    if d is None or len({r.tobytes() for r in d['rotations']}) < len(d['rotations']):
        return False
    t = 12 * d['translations']
    return bool(np.abs(t - np.rint(t)).max() < 1e-3 and (np.rint(t) % 12).any())


def primitive(at):
    return _std(at, True)


def conventional(at):
    return _std(at, False)


NEARLY = 0.05  # A; atoms that miss a symmetry by less may do so only because of rounded or measured numbers


def nearly(at):
    """The more symmetric crystal that `at` misses by less than NEARLY: {'atoms', 'symbol', 'moved' (A, of the atom that moves most)}, or None.

    Every atom goes to the average of what the symmetries make of the atoms, which is the closest crystal with this symmetry."""
    if spglib is None or at.get_initial_magnetic_moments().any() or len(at) > 200:
        return None
    x = at.get_scaled_positions()
    now, loose = (spglib.get_symmetry_dataset((at.cell[:], x, at.numbers), symprec=p) for p in (1e-3, NEARLY))
    if now is None or loose is None or loose.number == now.number:
        return None
    # the operations of the space group without rounding, turned from its standard cell into the cell of `at`
    ops = spglib.get_symmetry_from_database(loose.hall_number)
    P, origin = loose.transformation_matrix, loose.origin_shift
    back = np.linalg.inv(P)
    R = back @ ops['rotations'] @ P
    t = (ops['rotations'] @ origin + ops['translations'] - origin) @ back.T
    keep = np.abs(R - np.rint(R)).max((1, 2)) < 1e-3  # a long supercell does not have every rotation
    R, t = np.rint(R[keep]), t[keep]
    reach = [range(int(np.ceil(np.abs(row).sum() - 1e-6)) + 1) for row in P]
    steps = {tuple(np.round((back @ n) % 1, 6) % 1) for n in np.ndindex(*map(len, reach))}
    total = np.zeros_like(x)
    for r, shift in zip(R, t):
        for step in steps:
            y = x @ r.T + shift + step
            d = y[:, None] - x[None]
            d -= np.rint(d)
            far = ((d @ at.cell[:]) ** 2).sum(-1)
            far[at.numbers[:, None] != at.numbers[None]] = np.inf
            to = far.argmin(1)
            total[to] += d[np.arange(len(x)), to]
    move = total / (len(R) * len(steps))
    # the cell with the average of all turned metrics, in the orientation closest to that of `at`
    G = np.mean(R.transpose(0, 2, 1) @ (at.cell[:] @ at.cell[:].T) @ R, 0)
    low = np.linalg.cholesky(G)
    u, _, v = np.linalg.svd(low.T @ at.cell[:])
    better = at.copy()
    better.set_cell(low @ u @ v)
    better.set_scaled_positions(x + move)
    path = (move - move.mean(0)) @ at.cell[:]  # a shift of the whole crystal is no change
    few = len(_std(at, True, NEARLY)) == len(at)
    return {
        'atoms': _std(better, few, NEARLY),
        'symbol': loose.international,
        'moved': float(np.linalg.norm(path, axis=1).max()),
    }


def neighbours(at, scale=1.18):
    """Bonded pairs (i, j, vector): distance below scale x the sum of covalent radii. H and F get a little more, because the
    molecules H2 and F2 are longer than twice the radius these atoms have in other compounds."""
    from ase.neighborlist import neighbor_list

    r = covalent_radii[at.numbers] * scale
    r[at.numbers == 1] = max(0.385, covalent_radii[1] * scale)
    r[at.numbers == 9] = max(0.72, covalent_radii[9] * scale)
    i, j, D = neighbor_list('ijD', at, r)
    if long := long_bonds(at, i):
        a, b, V, d = neighbor_list('ijDd', at, max(long.values()))
        z = np.sort(np.c_[at.numbers[a], at.numbers[b]], axis=1)
        use = d < [long.get(tuple(p), 0) for p in z.tolist()]
        i, j, D = np.r_[i, a[use]], np.r_[j, b[use]], np.vstack([D, V[use]])
        first = np.unique(np.c_[i, j, np.round(D, 6)], axis=0, return_index=True)[1]
        i, j, D = i[first], j[first], D[first]
    return i, j, D


LONG = (
    1.4  # sums of the covalent radii: atoms nearer than this may be bonded when they have no nearer neighbour
)


def long_bonds(at, i=None):
    """Bonds a little longer than the usual rule allows, as in PbS, LiH, TlBr or aluminium, where it leaves whole kinds of atoms without a neighbour:
    {(lighter, heavier element): distance up to which their atoms count as bonded}. i: the atoms with a bond by the usual rule. Atoms that only touch, as in
    a crystal of argon, are farther apart than LONG. Each lone atom is bonded to its nearest neighbours in space: in TlCl that is chlorine, although two atoms
    of thallium are closer when measured by their radii."""
    from ase.neighborlist import neighbor_list

    if i is None:
        i = neighbor_list('i', at, 1.18 * covalent_radii[at.numbers])
    alone = np.setdiff1d(np.arange(len(at)), i)
    if not len(alone):
        return {}
    a, b, d = neighbor_list('ijd', at, LONG * covalent_radii[at.numbers])
    out = {}
    for n in alone:
        mine = np.flatnonzero(a == n)
        if len(mine):
            k = mine[np.argmin(d[mine])]
            pair = tuple(sorted((int(at.numbers[n]), int(at.numbers[b[k]]))))
            out[pair] = max(out.get(pair, 0), 1.08 * float(d[k]))
    return out


def min_distance(at):
    """Smallest distance / (sum of covalent radii) over all pairs, and that pair."""
    from ase.neighborlist import neighbor_list

    i, j, d = neighbor_list('ijd', at, 4.0)
    if len(d) == 0:
        return None
    ratio = d / (covalent_radii[at.numbers[i]] + covalent_radii[at.numbers[j]])
    k = int(np.argmin(ratio))
    return {'ratio': float(ratio[k]), 'd': float(d[k]), 'pair': [at.symbols[i[k]], at.symbols[j[k]]]}


def odd_contacts(at):
    """(symbols, distance) of the closest pair of N, O or F atoms that is neither bonded (up to 1.6 A) nor merely packed (from 2.05 A), or None."""
    from ase.neighborlist import neighbor_list

    i, j, d = neighbor_list('ijd', at, 2.05)
    small = np.isin(at.numbers, (7, 8, 9))
    k = np.flatnonzero(small[i] & small[j] & (d > 1.6))
    if not len(k):
        return None
    k = k[np.argmin(d[k])]
    return sorted((at.symbols[i[k]], at.symbols[j[k]])), float(d[k])


def bonded_units(at):
    """Dimension (0 molecule, 1 chain, 2 layer, 3 network) of every bonded unit of the crystal."""
    from .tools import molecules

    return [m['dim'] for m in molecules(at)]


def key(at):
    """A text that stands for the crystal, for functions that remember their answers. of_key() makes a crystal of it again."""
    return json.dumps(
        [at.cell[:].round(6).tolist(), at.get_scaled_positions().round(6).tolist(), at.numbers.tolist()]
    )


def of_key(text):
    cell, places, numbers = json.loads(text)
    return Atoms(numbers=numbers, cell=cell, scaled_positions=places, pbc=True)


def rotations(at):
    """Rotational parts of all symmetries of the crystal, with their negatives: integer matrices that act on fractional positions."""
    if spglib is None:
        return [np.eye(3), -np.eye(3)]
    d = spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    if d is None:  # atoms on top of each other
        return [np.eye(3), -np.eye(3)]
    found = {tuple(np.rint(s * R).astype(int).ravel()) for R in d['rotations'] for s in (1, -1)}
    return [np.array(R).reshape(3, 3) for R in sorted(found)]


def inversion_centre(at):
    """Fractional position of a centre of inversion of the crystal, or None."""
    if spglib is None:
        return None
    d = spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    for r, t in zip(d['rotations'], d['translations']) if d else ():
        if np.array_equal(r, -np.eye(3)):
            return t / 2
    return None


def empty_axes(at, width=7.0):
    """The cell directions along which there is empty space wider than this (A, measured between atoms): one for a single layer, two for a
    ribbon or a chain, three for a molecule in a box. A lattice that says itself where it repeats is taken at its word."""
    if 'axes' in at.info:
        return [i for i in range(3) if i not in at.info['axes']]
    empty = []
    for i, x in enumerate(at.get_scaled_positions(wrap=True).T):
        x = np.sort(x)
        height = at.get_volume() / np.linalg.norm(np.cross(at.cell[i - 1], at.cell[i - 2]))
        if np.diff(np.r_[x, x[0] + 1]).max() * height > width:
            empty.append(i)
    return empty


def vacuum_axis(at, width=7.0):
    """The cell direction along which a single layer is surrounded by empty space, or None for a crystal, a ribbon and a molecule."""
    empty = empty_axes(at, width)
    return empty[0] if len(empty) == 1 else None


def is_cubic(at):
    """Whether the crystal has cubic symmetry, so that one direction stands for all. Moments that point both ways can lower it."""
    if spglib is None:
        return False
    d = spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), kinds(at)), symprec=1e-3)
    return d is not None and d.number >= 195


def cubic_axes(at):
    """Whether x, y and z of the given cell are the axes of the cube: turning them into each other leaves the crystal as it is."""
    found = spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    C = at.cell[:].T
    turn = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    return found is not None and any(
        np.allclose(np.abs(C @ r @ np.linalg.inv(C)), turn, atol=1e-3) for r in found['rotations']
    )


def strains(at):
    """The strains that elastic constants need, as Voigt numbers: two in a cube along x, y and z, three within the plane of a layer."""
    if is_cubic(at) and cubic_axes(at):
        return [0, 3]
    return [0, 1, 5] if layer_height(at) else [0, 1, 2, 3, 4, 5]


def strained(at, by):
    """The crystal in every strain that its elastic constants need, one direction each."""
    out = []
    for way in strains(at):
        a, b = VOIGT[way]
        e = np.eye(3)
        e[a, b] += by
        x = at.copy()
        x.set_cell(at.cell[:] @ (e + e.T) / 2, scale_atoms=True)
        out.append(x)
    return out


def layer_height(at):
    """Height (A) of the cell of a single layer that lies flat, with the empty space along z; None for everything else. What a program gives for each
    unit of volume times this height is the value for each unit of area."""
    c = at.cell[:]
    flat = np.abs(c[:2, 2]).max() < 1e-4 * abs(c[2, 2]) and np.abs(c[2, :2]).max() < 1e-4 * abs(c[2, 2])
    return float(abs(c[2, 2])) if flat and vacuum_axis(at) == 2 else None


def laid_flat(at):
    """A single layer turned so that it lies in the x-y plane with the empty space along the third vector, upright on it; everything else as it is.
    Many files hold a layer another way, and some programs treat z alone as empty."""
    i = vacuum_axis(at)
    if i is None or layer_height(at) is not None:
        return at
    order = [(i + 1) % 3, (i + 2) % 3, i]
    x, cell = at.get_scaled_positions(wrap=True)[:, order], at.cell[order]
    z = np.sort(x[:, 2])
    first = (np.diff(np.r_[z, z[0] + 1]).argmax() + 1) % len(z)
    x[:, 2] = (x[:, 2] - z[first] + 1e-9) % 1  # in one piece, also where the cell cut through the layer
    a, up = cell[0] / np.linalg.norm(cell[0]), np.cross(cell[0], cell[1])
    up /= np.linalg.norm(up)
    frame = np.array([a, np.cross(up, a), up]).T
    places, height = x @ cell @ frame, abs(cell[2] @ up)
    places[:, 2] += height / 2 - (places[:, 2].min() + places[:, 2].max()) / 2
    out = at.copy()
    out.set_cell([*(cell[:2] @ frame), [0, 0, height]])
    out.set_positions(places)
    return out


def zero_needed(at, repeats, size):
    """Whether the k-points `size` of a crystal of `repeats` cells must include the one at zero momentum. An even mesh that leaves it out needs half the
    work once no symmetry is left, but in a skewed cell it favours some directions: the atoms of silicon at rest then feel a force along one diagonal."""
    if all(q % 2 for q in size):
        return False  # an odd mesh holds zero momentum in any case
    lines = [(2 * np.arange(q) + 1 - q) / (2 * q) for q in size]  # the mesh of Monkhorst and Pack
    mesh = np.stack(np.meshgrid(*lines, indexing='ij'), axis=-1).reshape(-1, 3)
    whole = 2 * int(np.lcm.reduce(size))  # in these units all momenta are whole numbers
    points = {tuple(k) for k in np.rint(mesh * whole).astype(int) % whole}
    found = spglib and spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), kinds(at)), symprec=1e-3)
    if not found:
        return True
    for R in found['rotations']:
        turn = R * np.array(repeats) / np.array(repeats)[:, None]
        if np.abs(turn - np.rint(turn)).max() > 1e-6:
            continue  # the shape of the larger crystal has lost this symmetry already
        if {tuple(k) for k in np.rint(mesh @ turn * whole).astype(int) % whole} != points:
            return True
    return False


def distinct(size, zero):
    """Number of k-points of a mesh when nothing but the reversal of time makes two of them alike."""
    # Those that are their own reverse
    own = np.prod([2 - q % 2 for q in size]) if zero or all(q % 2 for q in size) else 0
    return int(np.prod(size) + own) // 2


def path_options(at, path=None):
    """What ase's Cell.bandpath() needs for the usual path through the Brillouin zone: for a single layer the one within its plane, for a ribbon the
    one along it, as nothing changes across empty space. path: own points such as 'GMKG'; if they lie elsewhere, the zone counts as
    three-dimensional."""
    out = {'path': path} if path else {}
    empty = empty_axes(at)
    if len(empty) not in (1, 2):
        return out
    plane = tuple(i not in empty for i in range(3))
    if path:
        points = at.cell.bandpath(npoints=0, pbc=plane).special_points
        if not set(re.findall(r'[A-Z]\d*', path)) <= set(points):
            return out
    return {**out, 'pbc': plane}


def path_arguments(at, path=None):
    """path_options() as Python text to stand before further arguments."""
    return ''.join(f'{k}={v!r}, ' for k, v in path_options(at, path).items())


def layered(at):
    """Empty distance between layers (A) when every bonded unit of the crystal is a two-dimensional layer, else None."""
    if len(at) > 400 or set(at.get_chemical_symbols()) <= {'Zn', 'Cd', 'Mg'} or set(bonded_units(at)) != {2}:
        return None
    C = conventional(at)
    best = 0.0
    for ax in range(3):
        u, v = C.cell[(ax + 1) % 3], C.cell[(ax + 2) % 3]
        h = abs(np.linalg.det(C.cell[:])) / np.linalg.norm(np.cross(u, v))
        z = np.sort(C.get_scaled_positions()[:, ax] % 1) * h
        best = max(best, float(np.max(np.diff(np.append(z, z[0] + h)))))
    return round(best, 2) if best > 1.5 else None


# Order of the elements in a formula: metals from electropositive to electronegative (Pauling), then the sequence that IUPAC
# recommends for non-metals. Gives SiO2, NH3, GaAs and SrSn2As2, where alphabetical order gives O2Si and Sn2SrAs2.
METALS = (
    'Fr Cs K Rb Ba Ra Na Sr Li Ca La Ac Ce Pr Pm Nd Sm Eu Gd Tb Dy Y Ho Er Tm Yb Lu Th Hf Mg Zr Np Sc Pu Am Cm U Ta Pa Ti Mn '
    'Be Nb Al V Zn Cr Cd In Ga Fe Co Cu Re Tc Ni Ag Tl Pb Sn Hg Po Bi Mo Pd Ru Os Ir Pt Rh W Au'
).split()
OTHERS = 'Rn Xe Kr Ar Ne He B Si Ge C Sb As P N H Te Se S At I Br Cl O F'.split()


def write_formula(symbols, reduce=False):
    """'Ga2O3' from a list of symbols. Organic compounds start with C and H, after any metal. reduce divides by the common factor."""
    n = {e: list(symbols).count(e) for e in dict.fromkeys(symbols)}
    g = math.gcd(*n.values()) if reduce else 1
    order = METALS + (['C', 'H'] if 'C' in n and 'H' in n else []) + OTHERS
    els = sorted(n, key=lambda e: order.index(e) if e in order else -1)
    return ''.join(e + (str(n[e] // g) if n[e] > g else '') for e in els)


def _shells(at, reach=6.0):
    """How many neighbours an atom of each element has at each distance: the same for two descriptions of one crystal."""
    from ase.neighborlist import neighbor_list

    i, d = neighbor_list('id', at, reach)
    out = {}
    for e in set(at.symbols):
        own = np.flatnonzero(at.symbols == e)
        near = d[np.isin(i, own)]
        out[e] = np.histogram(near, np.arange(-0.125, reach + 0.5, 0.25))[0].cumsum() / len(own)
    return out


def same(a, b, volume=0.04, shells=0.05):
    """Whether two crystals of one composition are the same: volume per atom and the neighbours of every element agree, whatever the cells.
    volume, shells: the shares by which they may differ."""
    if (
        set(a.symbols) != set(b.symbols)
        or abs(a.get_volume() / len(a) * len(b) / b.get_volume() - 1) > volume
    ):
        return False
    x, y = _shells(a), _shells(b)
    return all(np.abs(x[e] - y[e]).sum() < shells * max(x[e].sum(), 1e-9) for e in x)


def formula(at):
    """The formula a chemist would write: that of one molecule for molecules and molecular crystals, else the reduced one."""
    from .tools import molecules

    units = molecules(at) if 1 < len(at) <= 600 else []
    names = {m['formula'] for m in units}
    if len(names) == 1 and units[0]['natoms'] > 1 and all(m['finite'] for m in units):
        return names.pop()
    return write_formula(at.get_chemical_symbols(), reduce=True)


def analyse(at):
    """Everything the interface shows about a structure, plus sanity warnings in plain words."""
    prim = primitive(at)
    m = sum(atomic_masses[at.numbers])
    V = at.get_volume()
    out = {
        'formula': formula(at),
        'natoms': len(at),
        'natoms_primitive': len(prim),
        'volume_A3': V,
        'density_g_cm3': m * 1.66053907 / V,
        'cellpar': np.round(at.cell.cellpar(), 5).tolist(),
        'elements': sorted(set(at.get_chemical_symbols())),
        'spacegroup': None,
        'warnings': [],
    }
    if spglib is not None:
        ds = spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
        if ds is not None:
            out.update(
                spacegroup=ds.number,
                sg_symbol=ds.international,
                nsym=len(ds.rotations),
                pointgroup=ds.pointgroup,
            )
            more = nearly(at)
            if more:
                out['nearly'] = {'symbol': more['symbol'], 'moved_A': more['moved']}
    md = min_distance(at)
    if md:
        out['min_distance'] = md
        if md['ratio'] < 0.72:
            out['warnings'].append(
                f'{md["pair"][0]} and {md["pair"][1]} are only {md["d"]:.2f} A apart, far below a chemical bond. The structure is probably wrong '
                '(units, duplicated atoms, or a wrong origin choice for the space group).'
            )
        elif odd := odd_contacts(at):
            (a, b), d = odd
            out['warnings'].append(
                f'{a} and {b} are {d:.2f} A apart: too far for a bond, too close for atoms that only touch. '
                'The published positions are probably inaccurate. Relax the atoms before computing anything else.'
            )
    g = layered(at)
    if g and len(at) > 1:
        out['layer_gap_A'] = g
    # a molecule in a box and an open framework are this light too, but their atoms touch
    if out['density_g_cm3'] < 0.3 and not (md and md['ratio'] < 1.3):
        out['warnings'].append('Very low density: is the cell in Angstrom, and does it contain all atoms?')
    if len(prim) < len(at):
        out['reducible'] = len(at) / len(prim)
    return out


# alkali metals, alkaline earths and rare earths: in a compound they give their electrons away
GIVERS = [3, 4, 11, 12, 19, 20, 21, 37, 38, 39, 55, 56, *range(57, 72), 87, 88]
# Pauling electronegativity of the elements that can take them
TAKERS = {
    1: 2.20,
    5: 2.04,
    6: 2.55,
    7: 3.04,
    8: 3.44,
    9: 3.98,
    13: 1.61,
    14: 1.90,
    15: 2.19,
    16: 2.58,
    17: 3.16,
    31: 1.81,
    32: 2.01,
}
TAKERS |= {
    33: 2.18,
    34: 2.55,
    35: 2.96,
    49: 1.78,
    50: 1.96,
    51: 2.05,
    52: 2.10,
    53: 2.66,
    81: 1.62,
    82: 1.87,
    83: 2.02,
}


def _joined(d, a, b, present):
    """Which atoms to connect in a drawing: closer than 1.18 times the sum of the covalent radii. d: distances between atoms of the kinds a (rows) and b
    (columns); present: every kind in the structure.

    Electropositive atoms are large, so that distance alone would also join cations (Sr-Sr and Sr-Ti in SrTiO3). They are joined
    only to the elements that can take their electrons: within 1.3 of the highest electronegativity in the structure."""
    near = (d > 0.5) & (d < 1.18 * (covalent_radii[a][:, None] + covalent_radii[b][None]))
    ion_a, ion_b = np.isin(a, GIVERS), np.isin(b, GIVERS)
    takers = {z: TAKERS[z] for z in set(np.asarray(present).tolist()) & set(TAKERS)}
    if takers:
        strong = [z for z, x in takers.items() if x >= max(takers.values()) - 1.3]
        near &= (~ion_a[:, None] | np.isin(b, strong)[None]) & (~ion_b[None] | np.isin(a, strong)[:, None])
    elif not np.isin(present, GIVERS).all():
        near &= ~(ion_a[:, None] & ion_b[None])
    return near


def _bonds(X, num, ions=None, long=None):
    """Pairs [i, j] to connect in a drawing. ions: see bonded(); long: see long_bonds()."""
    d = np.linalg.norm(X[:, None] - X[None], axis=-1)
    near = _joined(d, num, num, num)
    for (a, b), far in (long or {}).items():
        kinds = (num[:, None] == a) & (num[None] == b)
        near |= (d > 0.5) & (d < far) & (kinds | kinds.T)
    if ions is not None:
        near &= ~(ions[:, None] & ions[None])
    return np.argwhere(np.triu(near, 1)).tolist()


ONE_SIDED = 0.4  # mean of the unit vectors to the neighbours: 0 for four or six all around, 0.33 for three corners of a tetrahedron


def bonded(at):
    """The bonds of the endless crystal: atom i, atom j, the vector between them, and which atoms are metal ions. A metal atom that three or more non-metal
    atoms surround has given its electrons to them and forms no bonds with its like, however near they are, as Ti in TiO2. Not so where the non-metal atoms
    sit on one side and a metal atom on the other: In in InSe holds on to a second In, Cr in Cr2AlC to Al."""
    num = at.numbers
    long = long_bonds(at)
    reach = max([2.36 * covalent_radii[num].max(), *long.values()])
    i, j, copy, _ = close(at.positions, at.cell[:], at.pbc, reach)
    v = at.positions[j] + copy @ at.cell[:] - at.positions[i]
    d = np.linalg.norm(v, axis=1)
    use = np.zeros(len(i), bool)
    for a, b in itertools.product(np.unique(num).tolist(), repeat=2):
        m = (num[i] == a) & (num[j] == b)
        if m.any():
            use[m] = _joined(d[m][None], np.array([a]), np.array([b]), num)[0]
            use[m] |= d[m] < long.get((min(a, b), max(a, b)), 0)
    metal = np.array([s not in NONMETAL for s in at.symbols])
    held = use & ~metal[j]
    count = np.bincount(i, held, len(at))
    lean = np.zeros((len(at), 3))  # points to where the non-metal atoms are
    np.add.at(lean, i[held], v[held] / d[held, None])
    far = np.linalg.norm(lean, axis=1)
    behind = (
        use & metal[j] & ((v * lean[i]).sum(axis=1) < -0.5 * d * far[i]) & (far[i] > ONE_SIDED * count[i])
    )
    ions = metal & (count >= 3) & (np.bincount(i, behind, len(at)) == 0)
    use &= ~(ions[i] & ions[j])
    return i[use], j[use], v[use], ions


def bonds_of(at):
    """The bonds of the endless crystal, each in both directions: (atoms i, atoms j, vectors from i to j), or None for a crystal too large to look at."""
    return bonded(at)[:3] if len(at) * (1 + at.pbc.sum()) > 1 and len(at) <= 200 else None


def _outside(at, X, owner, bonds):
    """The bonds of the drawn atoms to neighbours outside the drawing, as two lists of [atom of the drawing, atom that the neighbour repeats, x, y, z
    of the neighbour, whether the first atom lies on the border of the cell].

    The first list is drawn in any case. It holds the atoms that sit among more electronegative ones, such as Mo in MoS2: with only part of its bonds
    drawn, nobody sees that six S atoms surround it. The second is for several cells side by side, where the neighbour is there."""
    i, j, v, _ = bonds
    pull = np.array([TAKERS.get(z, 1.5) for z in at.numbers])
    use = pull[j] - pull[i] >= 0.3
    copies = np.bincount(owner, minlength=len(at))
    first = {int(o): n for n, o in reversed(list(enumerate(owner)))}
    near, links = [], []
    for n, (o, x) in enumerate(zip(owner, X)):
        for m in np.flatnonzero(i == o):
            y = x + v[m]
            if np.linalg.norm(X - y, axis=1).min() > 0.05:
                row = [n, first[int(j[m])], *np.round(y, 4).tolist(), int(copies[o] > 1)]
                (near if use[m] else links).append(row)
    return near, links


def drawn(at, max_atoms=700):
    """Positions (Angstrom) of the atoms to draw and which atom each one is. Atoms on the cell boundary are repeated so that the cell looks complete."""
    f = at.get_scaled_positions()
    pts, owner = [], []
    for i, p in enumerate(f):
        rng = [[0, 1] if abs(x) < 1e-3 else ([0, -1] if abs(x - 1) < 1e-3 else [0]) for x in p]
        for shift in itertools.product(*rng):
            pts.append(p + shift)
            owner.append(i)
    if len(pts) > max_atoms:
        pts, owner = f, range(len(f))
    return np.array(pts) @ at.cell[:], np.array(owner)


def view(at, max_atoms=700):
    """Cartesian atoms, bonds and cell for the 3D viewer."""
    if 'axes' in at.info:  # a model: its layer or chain in the middle of the empty space around it
        at = at.copy()
        f = at.get_scaled_positions(wrap=False)
        empty = [i for i in range(3) if i not in at.info['axes']]
        f[:, empty] += 0.5 - f[:, empty].mean(0)
        at.set_scaled_positions(f)
    if len(at) and not at.numbers.any():
        return _lattice(at)
    X, owner = drawn(at, max_atoms)
    moments = at.get_initial_magnetic_moments()
    num, spins = at.numbers[owner], [round(float(m), 3) for m in moments[owner]]
    bonds = bonded(at) if len(at) <= 200 and at.pbc.all() else None
    near, links = _outside(at, X, owner, bonds) if bonds else ([], [])
    return {
        'cell': at.cell[:].tolist(),
        'atoms': [[chemical_symbols[n], *np.round(x, 4).tolist()] for n, x in zip(num, X)],
        'bonds': _bonds(X, num, bonds and bonds[3][owner], long_bonds(at)) if len(X) <= 1500 else [],
        'near': near,
        'links': links,
        'owner': owner.tolist(),
        **({'spins': spins} if moments.any() else {}),
    }


def _lattice(at):
    """view() for places without elements, as in models that people write themselves: named after their orbitals, each joined to the nearest others."""
    names, axes = at.info.get('labels') or ['X'] * len(at), at.info.get('axes', [0, 1, 2])
    X, owner = drawn(at)
    first = {int(o): n for n, o in reversed(list(enumerate(owner)))}
    repeats = [i in axes for i in range(3)]
    reach = max(np.linalg.norm(at.cell[:], axis=1)) + 0.1  # a place reaches its own copy at least
    i, j, copy, d = close(at.positions, at.cell[:], repeats, reach)
    use = d < 1.03 * d.min() if len(d) else []
    i, v, j = i[use], (at.positions[j] + copy @ at.cell[:] - at.positions[i])[use], j[use]
    bonds, near = set(), []
    for n, (o, x) in enumerate(zip(owner, X)):
        for m in np.flatnonzero(i == o):
            y = x + v[m]
            apart = np.linalg.norm(X - y, axis=1)
            if apart.min() < 0.05:
                bonds.add(tuple(sorted((n, int(apart.argmin())))))
            else:
                near.append([n, first[int(j[m])], *np.round(y, 4).tolist(), 0])
    return {
        'cell': at.cell[:].tolist(),
        'atoms': [[names[o], *np.round(x, 4).tolist()] for o, x in zip(owner, X)],
        'bonds': sorted(bonds),
        'near': near,
        'owner': owner.tolist(),
    }


def view_molecules(at, units, repeat=True):
    """Like view(), but with every molecule whole instead of cut at the cell faces. units: tools.molecules(at).
    A molecule counts as inside when its centre is; centres on a face are repeated, as for atoms."""
    atoms, bonds = [], []
    inv = np.linalg.inv(at.cell[:])
    ions, long = bonded(at)[3], long_bonds(at)
    for u in units:
        X = np.array(u['positions'])
        f = X.mean(axis=0) @ inv
        home = -np.floor(f + 1e-3)
        axes = [[0, 1] if repeat and abs(x) < 2e-3 else [0] for x in f + home]
        num = at.numbers[u['indices']]
        near = _bonds(X, num, ions[u['indices']], long)
        for s in np.stack(np.meshgrid(*axes, indexing='ij'), -1).reshape(-1, 3):
            n0 = len(atoms)
            Y = X + (home + s) @ at.cell[:]
            atoms += [[chemical_symbols[n], *np.round(y, 4).tolist()] for n, y in zip(num, Y)]
            bonds += [[n0 + a, n0 + b] for a, b in near]
    return {'cell': at.cell[:].tolist(), 'atoms': atoms, 'bonds': bonds}


def repeats(cell, atoms, flat, reach, most=math.inf):
    """How often a cell is repeated until every atom is at least `reach` (A) away from its copies, or as far as `most` atoms allow: the numbers
    along the three edges, with as few atoms as possible.

    atoms: number in one cell. flat: axes across empty space, which are not repeated. Edges of equal length get the same number, so the larger
    cell keeps the symmetry of the crystal. The nearest copy need not lie along an edge: in Bi2Te3 the edges are 10.5 A long, and their
    differences 4.4 A.

    Displaced atoms need this for sound: in silicon the forces that reach around a cell of 7.7 A make transverse sound half as fast as it is."""
    cell = np.array(cell, dtype=float)
    lengths = np.round(np.linalg.norm(cell, axis=1), 2)
    # as many as would do if the edges were at right angles to the faces: more never help
    enough = [
        1 if i in flat else max(1, math.ceil(reach * h))
        for i, h in enumerate(np.linalg.norm(np.linalg.inv(cell), axis=0))
    ]
    best = (0.0, 0, [1, 1, 1])
    for n in sorted(itertools.product(*(range(1, m + 1) for m in enough)), key=math.prod):
        if atoms * math.prod(n) > most and max(n) > 1:
            break
        if any(
            n[i] != n[j] and lengths[i] == lengths[j]
            for i, j in ((0, 1), (0, 2), (1, 2))
            if not {i, j} & set(flat)
        ):
            continue
        far = apart(cell * np.array(n)[:, None], flat)
        if far >= 0.98 * reach:
            return list(n)
        if far > best[0] + 0.01:
            best = (far, math.prod(n), list(n))
    return best[2]


def apart(cell, flat=()):
    """Distance (A) between an atom and its nearest copy in a crystal with this cell. flat: axes across empty space, which do not count."""
    use = [i not in flat for i in range(3)]
    small = minkowski_reduce(np.array(cell, dtype=float), pbc=use)[0][use]
    return float(np.linalg.norm(small, axis=1).min()) if any(use) else math.inf


def supercell(at, n):
    n = [int(x) for x in n]
    if min(n) < 1 or np.prod(n) * len(at) > 2000:
        raise StructureError('supercell factors must be at least 1 and give at most 2000 atoms')
    return at.repeat(n)


# ---------------------------------------------------------------- surfaces and interfaces
def _basis(cell, hkl):
    """Integer vectors (c1, c2 in the plane, c3 out of it, determinant 1), as short as possible."""
    h = np.array(hkl) // np.gcd.reduce(hkl)
    N = int(max(np.abs(h).max(), 1)) + 1
    r = np.arange(-N, N + 1)
    V = np.stack(np.meshgrid(r, r, r, indexing='ij'), -1).reshape(-1, 3)
    V = V[np.any(V != 0, axis=1)]
    X = V @ cell
    L = np.linalg.norm(X, axis=1)
    d = V @ h
    P = V[d == 0][np.argsort(np.round(L[d == 0], 6), kind='stable')]
    c1 = P[0]
    c2 = next((v for v in P[1:] if np.array_equal(np.abs(np.cross(c1, v)), np.abs(h))), None)
    n = np.cross(*(np.array([c1, c2]) @ cell)) if c2 is not None else None
    if n is None:
        raise StructureError('this surface has indices that are too high')
    if np.dot(np.cross(c1, c2), h) < 0:
        c2 = -c2
    n = np.cross(c1 @ cell, c2 @ cell)
    n /= np.linalg.norm(n)
    U = V[d == 1]
    Y = U @ cell
    lat = np.linalg.norm(Y - np.outer(Y @ n, n), axis=1)
    c3 = U[np.argmin(np.round(lat, 6))]
    return np.array([c1, c2, c3])


def recut(at, hkl):
    """The same crystal described by a cell whose first two vectors lie in the (hkl) plane (in xy); the third is generally tilted."""
    # With all three edges reversed, a left-handed cell is a right-handed one
    hand = 1 if np.linalg.det(at.cell[:]) > 0 else -1
    cell = hand * at.cell[:]
    B = _basis(cell, hand * np.array(hkl))
    C = B @ cell
    f = hand * at.get_scaled_positions() @ np.linalg.inv(B)
    e1 = C[0] / np.linalg.norm(C[0])
    e3 = np.cross(C[0], C[1])
    e3 /= np.linalg.norm(e3)
    R = np.array([e1, np.cross(e3, e1), e3]).T
    moments = at.get_initial_magnetic_moments()
    s = Atoms(numbers=at.numbers, scaled_positions=f % 1.0, cell=C @ R, magmoms=moments, pbc=True)
    c = s.cell[:].copy()
    c[np.abs(c) < 1e-10] = 0
    s.set_cell(c, scale_atoms=True)
    return s


def own_plane(at, hkl):
    """Miller indices of the conventional cell, written for the cell of `at` itself."""
    d = spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    if d is None:
        return hkl
    h = np.array(hkl) @ d.transformation_matrix
    m = next((m for m in range(1, 49) if np.allclose(m * h, np.round(m * h), atol=1e-3)), None)
    if m is None:
        raise StructureError(
            'this cell does not fit the conventional one, so the plane cannot be found in it'
        )
    h = np.round(m * h).astype(int)
    return tuple(int(x) for x in h // np.gcd.reduce(h))


def straight(cell, most=12):
    """How many cells above each other bring the atoms straight above where they started, for a cell whose first two sides lie in the plane z = 0. None:
    more than `most`."""
    along = np.linalg.solve(cell[:2, :2].T, cell[2, :2])  # the third side, in units of the first two
    return next(
        (n for n in range(1, most + 1) if np.allclose(n * along, np.round(n * along), atol=2e-3)), None
    )


def oriented(at, hkl, max_layers=12, tilted=False):
    """The bulk crystal re-cut with (hkl) in the xy plane: a periodic cell whose third vector is exactly along z (tilted=True: accept a tilted
    third vector when there is no such cell). Miller indices refer to the conventional cell. (ase.build.surface is not used here: it makes the
    third vector perpendicular by force, which is only the same crystal for orientations such as cubic (001) and (110).)"""
    hkl = tuple(int(x) for x in hkl)
    if hkl == (0, 0, 0):
        raise StructureError('Miller indices cannot all be zero')
    if at.get_initial_magnetic_moments().any() and spglib is not None:
        u = recut(at, own_plane(at, hkl))  # an order of the moments belongs to its own cell
    else:
        u = recut(conventional(at), hkl)
    n = straight(u.cell[:], max_layers)
    if n:
        s = u.repeat((1, 1, n))
        d = s.cell[:].copy()
        d[2] = [0, 0, d[2, 2]]
        s.set_cell(d)  # the atoms stay where they are
        s.wrap(eps=1e-6)
        s = _reduce_slab(s)
        i = np.lexsort((np.round(s.get_scaled_positions()[:, 0], 4), np.round(s.positions[:, 2], 3)))
        return s[i]
    if tilted:
        return u
    raise StructureError(
        f'the layers of this surface do not repeat straight above each other within {max_layers} layers; try another orientation'
    )


def _reduce_slab(s):
    """Smallest cell with the same z axis: divide out pure translations (in the plane, then along z)."""
    f = s.get_scaled_positions()
    moments = s.get_initial_magnetic_moments()
    num = kinds(s)
    n0 = len(s)
    T = []
    k = np.where(num == num[0])[0]
    for j in k[1:]:
        t = (f[j] - f[k[0]]) % 1.0
        g = (f + t) % 1.0
        d = np.abs(g[:, None] - f[None])
        d = np.minimum(d, 1 - d) @ np.abs(np.diag(s.cell.lengths()))
        d = np.linalg.norm(d, axis=-1)
        m = np.argmin(d, axis=1)
        if d[np.arange(n0), m].max() < 1e-2 and np.array_equal(num[m], num) and len(set(m.tolist())) == n0:
            T.append(t)
    if not T:
        return s
    C = s.cell[:]
    P = [t - np.round(t) for t in T if min(t[2], 1 - t[2]) < 1e-5]  # translations inside the plane
    V = [(p[0] * C[0] + p[1] * C[1])[:2] for p in P]
    lat = (
        [C[0][:2], C[1][:2]]
        + V
        + [v + a * C[0][:2] + b * C[1][:2] for v in V for a in (-1, 0, 1) for b in (-1, 0, 1)]
    )
    lat = sorted((v for v in lat if np.linalg.norm(v) > 0.5), key=np.linalg.norm)
    a = lat[0]
    area0 = abs(np.cross([*C[0][:2], 0], [*C[1][:2], 0])[2])
    best = None
    for v in lat[1:]:
        ar = abs(a[0] * v[1] - a[1] * v[0])
        if ar > 1e-3 * area0 and (best is None or ar < best[0] - 1e-6):
            best = (ar, v)
    b = best[1]
    if a[0] * b[1] - a[1] * b[0] < 0:
        b = -b
    z = [t[2] for t in T if min(t[0], 1 - t[0]) < 1e-5 and min(t[1], 1 - t[1]) < 1e-5 and t[2] > 1e-5]
    lz = C[2, 2] * (min(z) if z else 1.0)
    cell = np.array([[*a, 0], [*b, 0], [0, 0, lz]])
    th = math.atan2(a[1], a[0])
    R = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    pos = s.positions
    g = np.linalg.solve(cell.T, pos.T).T % 1.0
    g[np.abs(g - 1) < 1e-5] = 0
    keep = []
    for i in range(n0):
        dd = [
            np.linalg.norm((np.abs(g[i] - g[j]) - np.round(np.abs(g[i] - g[j]))) @ cell)
            for j in keep
            if num[j] == num[i]
        ]
        if not dd or min(dd) > 1e-2:
            keep.append(i)
    # Reduction not clean: keep the larger cell
    if abs(len(keep) / n0 - abs(np.linalg.det(cell)) / s.get_volume()) > 1e-3:
        return s
    return Atoms(
        numbers=s.numbers[keep], scaled_positions=g[keep], cell=cell @ R, magmoms=moments[keep], pbc=True
    )


def _planes(z, L, k=None):
    """The atoms from the bottom up, and their heights without a jump, when a crystal that repeats after L is cut above its k-th lowest atom.
    None: at the widest spacing."""
    o = np.argsort(z, kind='stable')
    zs = z[o]
    gaps = np.diff(np.append(zs, zs[0] + L))
    k = int(np.argmax(np.round(gaps, 3))) if k is None else k
    o = np.roll(o, -(k + 1))
    zz = z[o].copy()
    zz[zz < z[o[0]] - 1e-9] += L
    return o, zz


def cuts(u, tol=0.25):
    """Every different way to cut a crystal from oriented() between two of its atomic planes, the best first.

    atom: the cut runs above this atom, counted from the lowest; height: where (A); broken: strength of the bonds it cuts, in electrons per
    square Angstrom with each bond counted as exp((R - d) / 0.37), R the sum of the covalent radii; even: both sides are the same surface;
    ends: the elements next to the cut, (below, above).

    Best means first of all even: a slab with two different sides carries a dipole, and only the mean of its two surface energies is defined.
    Among those, the cut that breaks the least. The widest gap between two planes is not always it: rutile (110) then ends in bare titanium."""
    L, z = u.cell[2, 2], u.positions[:, 2]
    o = np.argsort(z, kind='stable')
    zs = z[o]
    gaps = np.diff(np.append(zs, zs[0] + L))
    places = [k for k in range(len(o)) if gaps[k] > min(tol, 0.999 * gaps.max())]
    i, j, D, _ = bonded(u)
    d = np.linalg.norm(D, axis=1)
    strength = np.exp((covalent_radii[u.numbers[i]] + covalent_radii[u.numbers[j]] - d) / 0.37)
    turns = []
    if spglib is not None:
        found = spglib.get_symmetry((u.cell[:], u.get_scaled_positions(), kinds(u)), symprec=1e-3)
        if found is not None:
            turns = [
                (r[2, 2], t[2])
                for r, t in zip(found['rotations'], found['translations'])
                if r[2, 0] == r[2, 1] == 0
            ]
    out = []
    for k in places:
        h = (zs[k] + gaps[k] / 2) / L
        images = [s * h + t for s, t in turns]
        if any(abs((x - c['height'] / L + 0.5) % 1 - 0.5) * L < 0.02 for x in images for c in out):
            continue  # a symmetry of the crystal turns it into one that is listed already
        up = D[:, 2] > 0
        # how often each bond, repeated with the crystal, passes this height on its way up
        passes = np.floor((z[i] + D[:, 2]) / L - h + 1e-9) - np.floor(z[i] / L - h + 1e-9)
        out.append(
            {
                'atom': k,
                'height': float(h * L),
                'broken': float((strength * passes)[up].sum() / (u.get_volume() / L)),
                'even': any(s < 0 and abs((s * h + t - h + 0.5) % 1 - 0.5) * L < 0.02 for s, t in turns),
                'ends': [
                    ''.join(sorted({u.symbols[a] for a in o if abs((z[a] - edge + L / 2) % L - L / 2) < tol}))
                    for edge in (zs[k], zs[k] + gaps[k])
                ],
            }
        )
    return sorted(out, key=lambda c: (not c['even'], round(c['broken'], 4)))


def plane_repeat(at):
    """Along the normal of the first two edges: the distance (A) after which averages over planes repeat. Shorter than the cell where the planes follow
    each other shifted or turned, as in silicon along [111]: three double layers per cell, all alike on average."""
    n = np.cross(at.cell[0], at.cell[1])
    height = abs(float(at.cell[2] @ n / np.linalg.norm(n)))
    x = spglib and spglib.get_symmetry(
        (at.cell[:], at.get_scaled_positions(), at.get_atomic_numbers()), symprec=1e-3
    )
    if not x:
        return height
    steps = [t[2] % 1.0 for r, t in zip(x['rotations'], x['translations']) if r[2].tolist() == [0, 0, 1]]
    return height * min([s for s in steps if 1e-3 < s < 1 - 1e-3], default=1.0)


def stacks(at):
    """The same crystal in every cell with the same first two sides, from the smallest to the given one. The third side of each is the shortest one that a
    translation of the crystal allows, so it may lean."""
    C, f, mark = at.cell[:], at.get_scaled_positions(), kinds(at)
    found = spglib and spglib.get_symmetry((C, f, mark), symprec=1e-3)
    ways = (
        [t % 1 for R, t in zip(found['rotations'], found['translations']) if (np.eye(3) == R).all()]
        if found
        else []
    )
    n = max(1, len({round(t[2], 4) % 1 for t in ways}))  # so many layers follow each other in the given cell
    side = np.array(list(itertools.product(range(-2, 3), repeat=2)))
    out = []
    for i in range(1, n):
        if n % i:
            continue
        above = [t for t in ways if abs(t[2] - i / n) < 1e-3]
        leaning = np.concatenate([side @ C[:2] + t @ C for t in above])
        long = np.linalg.norm(leaning, axis=1)
        # of equal ones always the same, whatever the rounding
        v = min(leaning[long < long.min() + 1e-3], key=lambda x: tuple(-np.round(x, 3)))
        s = at.copy()
        s.set_cell([C[0], C[1], v])
        s.wrap(eps=1e-5)
        g = s.get_scaled_positions()
        d = (g[:, None] - g + 0.5) % 1 - 0.5
        same = (np.linalg.norm(d @ s.cell[:], axis=-1) < 0.05) & (mark[:, None] == mark)
        first = np.flatnonzero(same.argmax(axis=1) == np.arange(len(s)))
        if len(first) * n == len(s) * i:
            out.append(s[first])
    return [*out, at]


def slab(at, hkl, thickness=15.0, vacuum=15.0, passivate=False, cut=0):
    """Slab of about `thickness` A made of whole cells of the crystal, with `vacuum` A of empty space. cut: which of cuts(). passivate: hydrogen on the cut bonds,
    True for both sides, 'below' for the lower one."""
    u = oriented(at, hkl, tilted=True)
    L = u.cell[2, 2]
    n = max(1, int(math.ceil(thickness / L - 0.25)))
    ways = cuts(u)
    way = ways[min(max(0, int(cut)), len(ways) - 1)]
    o, zz = _planes(u.positions[:, 2], L, way['atom'])
    lift = np.round((zz - u.positions[o, 2]) / L)
    u = u[o]
    u.positions = u.positions + lift[:, None] * u.cell[2]
    u.positions[:, 2] -= u.positions[:, 2].min()  # atoms moved up one period follow the stacking vector
    s = u.repeat((1, 1, n))
    h = np.ptp(s.positions[:, 2])
    s.info['bulk_period'] = L
    bonds = _open_bonds(s)
    ends = [[s.symbols[a] for a, *_ in side] for side in bonds]
    # a bond grows weaker by a factor e for every 0.37 A of its length (bond valence): the long ones of a large ion count for little
    radius = covalent_radii[s.numbers]
    broken = float(sum(math.exp((radius[a] + radius[b] - np.linalg.norm(d)) / 0.37) for a, d, b in bonds[0]))
    if passivate:
        s = _cap(s, bonds[1] if passivate == 'below' else bonds[0] + bonds[1])
    p = s.positions
    lo = p[:, 2].min()
    H = np.ptp(p[:, 2])
    c = s.cell[:].copy()
    c[2] = [0, 0, H + vacuum]
    s.set_cell(c)
    s.positions[:, 2] += vacuum / 2 - lo
    s.info.update(thickness=float(h), period=float(L), nperiods=n, even=way['even'], open=ends, broken=broken)
    if len(s) > 400:
        raise StructureError(f'this slab has {len(s)} atoms; reduce the thickness')
    return s


def _open_bonds(s):
    """Bonds of a stack of cells that a cut above and below it opens: (atom, vector to the lost neighbour, that neighbour) for the upper and the lower side."""
    i, j, D, _ = bonded(s)
    z = s.positions[:, 2]
    end = z[i] + D[:, 2]
    return [
        [(int(a), d, int(b)) for a, d, b in zip(i[side], D[side], j[side])]
        for side in (end > z.max() + 1e-3, end < z.min() - 1e-3)
    ]


def _cap(s, bonds):
    """Hydrogen on open bonds: along the missing bulk bond, at the sum of covalent radii."""
    add = [
        s.positions[a] + d / np.linalg.norm(d) * (covalent_radii[s.numbers[a]] + covalent_radii[1])
        for a, d, _ in bonds
    ]
    return s + Atoms('H' * len(add), positions=add) if add else s


def _reduce2(a, b):
    """Gauss reduction of a 2D lattice basis; returns the short basis and the integer matrix that made it."""
    M = np.eye(2, dtype=int)
    a, b = np.array(a, float), np.array(b, float)
    for _ in range(100):
        if np.linalg.norm(a) > np.linalg.norm(b) + 1e-9:
            a, b = b, a
            M = M[::-1]
        k = int(np.round(np.dot(a, b) / np.dot(a, a)))
        if k == 0:
            break
        b = b - k * a
        M = np.array([M[0], M[1] - k * M[0]])
    if a[0] * b[1] - a[1] * b[0] < 0:
        b = -b
        M = np.array([M[0], -M[1]])
    return a, b, M


# Two short vectors span the same lattice after each of these; which pair fits best onto another lattice is not known beforehand
SAME_LATTICE = [
    np.array(m)
    for m in (
        [[1, 0], [0, 1]],
        [[0, 1], [-1, 0]],
        [[1, 0], [-1, 1]],
        [[1, -1], [0, 1]],
        [[1, 0], [1, 1]],
        [[1, 1], [0, 1]],
    )
]


def match(A, B, max_area=150.0, max_strain=0.06, limit=12):
    """Common in-plane supercells of two oriented bulk cells (Zur & McGill, J. Appl. Phys. 55, 378 (1984)).
    B is strained onto A. Returns candidates sorted by size and strain: {na, nb, area, strain (max |eps|), eps: [e1, e2], MA, MB, atoms}."""
    a2, b2 = A.cell[:2, :2], B.cell[:2, :2]
    areaA, areaB = abs(np.linalg.det(a2)), abs(np.linalg.det(b2))
    out = []

    def hnf(n):
        return [np.array([[p, q], [0, n // p]]) for p in range(1, n + 1) if n % p == 0 for q in range(n // p)]

    for na in range(1, int(max_area / areaA) + 1):
        for nb in range(1, int(max_area / areaB) + 1):
            if abs(nb * areaB / (na * areaA) - 1) > 2.2 * max_strain:
                continue
            RA = [(_reduce2(*(m @ a2)), m) for m in hnf(na)]
            RB = [(_reduce2(*(m @ b2)), m) for m in hnf(nb)]
            for ((ua, va, Ma), ma), ((ub, vb, Mb), mb), turn in itertools.product(RA, RB, SAME_LATTICE):
                # deformation F: Y F = R X  -> principal strains from the metric tensors (independent of the relative rotation)
                F = np.linalg.solve(turn @ np.array([ub, vb]), np.array([ua, va]))
                e = np.sqrt(np.linalg.eigvalsh(F @ F.T)) - 1
                if np.abs(e).max() <= max_strain:
                    out.append(
                        {
                            'na': na,
                            'nb': nb,
                            'area': na * areaA,
                            'strain': float(np.abs(e).max()),
                            'eps': [float(x) for x in e],
                            'MA': (Ma @ ma).tolist(),
                            'MB': (turn @ Mb @ mb).tolist(),
                        }
                    )
    out.sort(key=lambda d: (round(d['area'], 2), round(d['strain'], 5)))
    keep, seen = [], set()
    for d in out:
        k = (d['na'], d['nb'], round(d['strain'], 4))
        if k in seen:
            continue
        seen.add(k)
        # dominated: larger and no better
        if any(x['area'] <= d['area'] + 1e-6 and x['strain'] <= d['strain'] + 1e-4 for x in keep):
            continue
        keep.append(d)
    return keep[:limit]


def _inplane(u, M, nz):
    """Supercell of an oriented bulk cell: in-plane matrix M (rows), nz periods along z."""
    from ase.build import make_supercell

    P = np.eye(3, dtype=int)
    P[:2, :2] = np.array(M)
    P[2, 2] = nz
    if np.linalg.det(P) < 0:
        raise StructureError('left-handed supercell')
    return make_supercell(u, P)


def _layer(u, M, nz, inplane, cz):
    """nz periods of u in supercell M, strained so that its in-plane cell becomes `inplane` (2x2) and each period is cz tall."""
    s = _inplane(u, M, nz)
    f = s.get_scaled_positions()
    cell = np.zeros((3, 3))
    cell[:2, :2] = inplane
    cell[2, 2] = cz * nz
    f[np.abs(f - 1) < 1e-6] = 0
    return Atoms(
        numbers=s.numbers, scaled_positions=f, cell=cell, magmoms=s.get_initial_magnetic_moments(), pbc=True
    )


def interface(
    A,
    B,
    hklA,
    hklB,
    *,
    m=None,
    tA=10.0,
    tB=10.0,
    poisson=0.9,
    gap=None,
    shift=(0.0, 0.0),
    max_area=150.0,
    max_strain=0.06,
):
    """Periodic A|B superlattice plus the two strained bulk references needed for a band offset.

    B is strained in the plane onto A; its height per period changes by (1 - poisson * mean strain) (poisson = 2 C12/C11 on (001), ~0.9).
    gap None: `coherent` stacking when both materials have the same structure type (atoms continue the same lattice), else the spacing
    at the junction is set so that the closest atoms sit at the sum of their covalent radii. shift: lateral offset of B (fractions)."""
    ua, ub = oriented(A, hklA), oriented(B, hklB)
    if m is None:
        c = match(ua, ub, max_area, max_strain)
        if not c:
            raise StructureError(
                f'no common cell below {max_area:g} A^2 and {100 * max_strain:g} % strain. Allow more strain or a larger cell, or try other surfaces'
            )
        m = c[0]
    XA = np.array(m['MA']) @ ua.cell[:2, :2]
    e = float(np.mean(m['eps']))
    cA = ua.cell[2, 2]
    cB = ub.cell[2, 2] * (1 - poisson * e)
    # rotate the common cell so that its first vector is along x
    th = math.atan2(XA[0, 1], XA[0, 0])
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    Xr = XA @ R
    nA, nB = max(1, round(tA / cA)), max(1, round(tB / cB))
    refA, refB = _layer(ua, m['MA'], 1, Xr, cA), _layer(ub, m['MB'], 1, Xr, cB)
    LA, LB = _layer(ua, m['MA'], nA, Xr, cA), _layer(ub, m['MB'], nB, Xr, cB)
    same = (
        _same_type(ua, ub)
        and m['na'] == m['nb']
        and tuple(np.abs(hklA)) == tuple(np.abs(hklB))
        and np.array_equal(m['MA'], m['MB'])
    )
    coherent = same and gap is None
    if coherent:
        pa, pb = LA.positions.copy(), LB.positions.copy()
        pb[:, 2] += LA.cell[2, 2]
        H = LA.cell[2, 2] + LB.cell[2, 2]
    else:

        def flat(S, L):
            o, zz = _planes(S.positions[:, 2], L)
            p = S.positions[o].copy()
            p[:, 2] = zz - zz.min()
            return o, p

        oa, pa = flat(LA, LA.cell[2, 2])
        ob, pb = flat(LB, LB.cell[2, 2])
        LA, LB = LA[oa], LB[ob]
        pb[:, :2] += np.array(shift, float) @ Xr
        ha, hb = np.ptp(pa[:, 2]), np.ptp(pb[:, 2])
        d1 = gap if gap is not None else _contact(pa, LA.numbers, pb, LB.numbers, Xr, ha)
        d2 = gap if gap is not None else _contact(pb, LB.numbers, pa, LA.numbers, Xr, hb)
        pb[:, 2] += ha + d1
        H = ha + d1 + hb + d2
    cell = np.zeros((3, 3))
    cell[:2, :2] = Xr
    cell[2, 2] = H
    S = Atoms(
        numbers=np.append(LA.numbers, LB.numbers),
        positions=np.vstack([pa, pb]),
        cell=cell,
        magmoms=np.append(LA.get_initial_magnetic_moments(), LB.get_initial_magnetic_moments()),
        pbc=True,
    )
    S.wrap(eps=1e-7)
    if len(S) > 600:
        raise StructureError(f'{len(S)} atoms: too large. Choose thinner layers or a smaller common cell')
    info = {
        'match': m,
        'coherent': bool(coherent),
        'nA': int(nA),
        'nB': int(nB),
        'periodA': float(cA),
        'periodB': float(cB),
        'natoms': len(S),
        'nA_atoms': len(LA),
        'strain': m['strain'],
        'zA': float(pa[:, 2].min() + np.ptp(pa[:, 2]) / 2),
        'zB': float(pb[:, 2].min() + np.ptp(pb[:, 2]) / 2),
        'height': float(H),
        'tA': float(np.ptp(pa[:, 2])),
        'tB': float(np.ptp(pb[:, 2])),
    }
    return S, refA, refB, info


def _contact(p1, n1, p2, n2, X, h):
    """Smallest spacing d such that no atom of slab 2 (placed at h + d) comes closer than the covalent-radius sum to slab 1."""
    d = 0.0
    r1, r2 = covalent_radii[n1], covalent_radii[n2]
    sh = np.array([[i, j] for i in (-1, 0, 1) for j in (-1, 0, 1)]) @ X
    for a in np.where(p1[:, 2] > h - 3.5)[0]:
        for b in np.where(p2[:, 2] < 3.5)[0]:
            rs = r1[a] + r2[b]
            dx = p2[b, :2] + sh - p1[a, :2]
            q = rs**2 - (dx**2).sum(1)
            q = q[q > 0]
            if len(q):
                d = max(d, float(np.sqrt(q.max()) + p1[a, 2] - h - p2[b, 2]))
    return max(d, 1.0)


def _same_type(a, b):
    """Same structure type: equal atom count and the same sites (fractional) with a one-to-one mapping of the elements."""
    if len(a) != len(b):
        return False
    fa, fb = a.get_scaled_positions(), b.get_scaled_positions()
    mp = {}
    for i in range(len(a)):
        d = np.abs(fa[i] - fb)
        d = np.minimum(d, 1 - d)
        k = int(np.argmin((d**2).sum(1)))
        if (d[k] > 0.03).any() or mp.setdefault(a.numbers[i], b.numbers[k]) != b.numbers[k]:
            return False
    return True
