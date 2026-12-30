"""The import lines of a script that Studio writes: found from the names that the script uses, so that none is missing and none is left over.

A script that uses a name which neither it nor the tables below know is refused here, and not after hours of computing."""

import builtins
import symtable
import sys

WHOLE = {  # name: what is imported under it
    'argparse': 'argparse',
    'contextlib': 'contextlib',
    'functools': 'functools',
    'gpaw': 'gpaw',
    'inspect': 'inspect',
    'itertools': 'itertools',
    'json': 'json',
    'math': 'math',
    'np': 'numpy as np',
    'os': 'os',
    'phonopy': 'phonopy',
    'shutil': 'shutil',
    'spglib': 'spglib',
    'sys': 'sys',
    'time': 'time',
}
PARTS = {  # module: names that come from it. 'A as b' is known as b
    'ase': 'Atoms, units',
    'ase.build': 'minimize_rotation_and_translation',
    'ase.calculators.calculator': 'Calculator, all_changes',
    'ase.calculators.mixing': 'SumCalculator',
    'ase.calculators.singlepoint': 'SinglePointCalculator',
    'ase.constraints': 'FixAtoms, FixCom, FixConstraint, FixSymmetry',
    'ase.data': 'covalent_radii',
    'ase.filters': 'FrechetCellFilter',
    'ase.md.bussi': 'Bussi',
    'ase.md.velocitydistribution': 'Stationary',
    'ase.md.verlet': 'VelocityVerlet',
    'ase.mep': 'NEB',
    'ase.mep.neb': 'NEBOptimizer',
    'ase.optimize': 'BFGS',
    'ase.parallel': 'broadcast',
    'ase.stress': 'full_3x3_to_voigt_6_stress, voigt_6_to_full_3x3_stress',
    'ase.units': 'Bohr',
    'gpaw': 'GPAW, KohnShamConvergenceError, PW, FermiDirac, setup_paths',
    'gpaw.core.atom_arrays': 'AtomArraysLayout',
    'gpaw.mpi': 'serial_comm, world',
    'gpaw.new.pw.nschse': 'NonSelfConsistentHybridXCCalculator',
    'gpaw.new.symmetry': 'create_symmetries_object',
    'gpaw.new.xc': 'create_functional',
    'gpaw.response.g0w0': 'G0W0',
    'gpaw.response.groundstate': 'ResponseGroundStateAdapter',
    'gpaw.response.paw': 'calculate_pair_density_correction',
    'gpaw.sphere.gaunt': 'gaunt',
    'gpaw.sphere.spherical_harmonics': 'Y, nablarlYL',
    'gpaw.spinorbit': 'soc, soc_eigenstates',
    'gpaw.utilities': 'pack_density, unpack_hermitian',
    'gpaw.xc': 'XC as functional',
    'gpaw.xc.kernel': 'XCKernel',
    'gpaw.xc.libxc': 'LibXC',
    'phonopy.structure.atoms': 'PhonopyAtoms',
    'phonopy.structure.cells': 'get_supercell',
    'scipy.integrate': 'cumulative_trapezoid, simpson',
    'scipy.interpolate': 'CubicSpline',
    'scipy.ndimage': 'map_coordinates',
    'scipy.optimize': 'brentq',
    'scipy.spatial': 'cKDTree',
    'scipy.spatial.transform': 'Rotation',
    'scipy.special': 'expit, spherical_jn',
    # modules of Studio, copied into the folder of the job
    'downhill': 'Downhill',
    'flow': 'Around, Flow, PAIRS, Window, Zone, dagger, diagonalise',
    'learned_forces': 'Model, OnTheFly',
    'learned_search': 'Search, even, largest',
    'states': 'density',
    'thin': 'steady',
    'tunnel': 'Microscope, average, kernel, scan, spreads',
    'winding': 'follow, index, places, planes_of',
}
COPIED = (
    'downhill',
    'flow',
    'learned_forces',
    'learned_search',
    'planewave',
    'states',
    'thin',
    'tunnel',
    'winding',
)
MOVED = {  # places of GPAW 25
    'gpaw.sphere.gaunt': 'gpaw.gaunt',
    'gpaw.sphere.spherical_harmonics': 'gpaw.spherical_harmonics',
}


def _known_as(part):
    return part.rsplit(' as ', 1)[-1]


HOME = {_known_as(part): (module, part) for module, parts in PARTS.items() for part in parts.split(', ')}


def missing(text):
    """Names that a script uses and does not define."""
    top = symtable.symtable(text, 'script', 'exec')
    given = {*dir(builtins), '__file__', '__name__'}
    used = set()

    def look(scope):
        for x in scope.get_symbols():
            if scope is top or x.is_global():
                if x.is_assigned() or x.is_imported() or x.is_namespace():
                    given.add(x.get_name())
                if x.is_referenced():
                    used.add(x.get_name())
        for inner in scope.get_children():
            look(inner)

    look(top)
    return used - given


def _order(part):
    """Constants, classes, functions, as isort sorts them."""
    return (0 if part.isupper() and len(part) > 1 else 1 if part[0].isupper() else 2, part)


def _place(module):
    """The standard library, installed packages, Studio's own modules."""
    first = module.split('.')[0]
    return 0 if first in sys.stdlib_module_names else 2 if first in COPIED else 1


def lines(text, elsewhere=None, also=()):
    """The import lines for a script.

    elsewhere: {name: module}, where it differs from the table. also: more lines of the form 'import module'."""
    whole, parts = [(x[len('import ') :].split()[0], x) for x in also], {}
    for name in sorted(missing(text)):
        if name in (elsewhere or {}):
            parts.setdefault(elsewhere[name], []).append(name)
        elif name in WHOLE:
            whole.append((WHOLE[name].split()[0], f'import {WHOLE[name]}'))
        elif name in HOME:
            module, part = HOME[name]
            parts.setdefault(module, []).append(part)
        else:
            raise ValueError(f'the script uses "{name}", which nothing defines')

    def line(module, source=None):
        return f'from {source or module} import {", ".join(sorted(parts[module], key=_order))}'

    out = [[], [], []]
    for module, x in sorted(whole):
        out[_place(module)].append(x)
    for module in sorted(set(parts) - set(MOVED)):
        out[_place(module)].append(line(module))
    if moved := sorted(set(parts) & set(MOVED)):
        out[2] += [
            '',
            'try:',
            *(f'    {line(m)}' for m in moved),
            'except ImportError:  # GPAW 25',
            *(f'    {line(m, MOVED[m])}' for m in moved),
        ]
    first, *rest = ['\n'.join(x) for x in (out[0], out[1] + out[2]) if x]
    return '\n\n'.join([first, *rest])
