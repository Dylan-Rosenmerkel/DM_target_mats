"""Reads the outputs of calculations that Studio did not run.

Quantum ESPRESSO (`read_qe.py`), VASP (`read_vasp.py`), GPAW (.gpw), and every other program whose energies and forces ASE can read. Every reader
returns the same record (see `records.py`); what a file does not say stays None. `kind` picks the reader from the first bytes of a file, never
from its name.
"""

import os

import numpy as np

from . import methods as M
from .read_qe import qe_out, qe_xml
from .read_vasp import vasprun
from .records import ImportProblem, NoResults, electrons, grid_of, is_path, known, record


def gpw(path):
    """GPAW restart file (.gpw); read without GPAW."""
    from ase import Atoms
    from ase.io import ulm

    with ulm.open(path) as f:
        a, p = f.atoms, dict(f.parameters.asdict())
        r = record('GPAW', path, engine='gpaw', version=getattr(f, 'gpaw_version', ''))
        r['at'] = Atoms(a.numbers, cell=np.array(a.cell), positions=a.positions, pbc=a.pbc)
        if 'results' in f:
            r['energy'] = getattr(f.results, 'energy', None)
            if 'forces' in f.results:
                r['forces'] = np.asarray(f.results.forces).tolist()
            m = float(getattr(f.results, 'magmom', 0) or 0)
        else:
            m = 0.0
        w = f.wave_functions
        e = np.asarray(w.eigenvalues)
        occ = np.asarray(w.occupations) if 'occupations' in w else None
        k = np.asarray(w.kpts.ibzkpts)
        weights = np.asarray(w.kpts.weights)
        bz = np.asarray(w.kpts.bzkpts)
        fermi = float(np.atleast_1d(w.fermi_levels)[0]) if 'fermi_levels' in w else None
    e = e.reshape(-1, len(k), e.shape[-1])
    mode = p.get('mode') or {}
    if isinstance(mode, dict):
        r['ecut'] = float(mode['ecut']) if mode.get('ecut') else 340.0 if mode.get('name') == 'pw' else None
    xc = p.get('xc', 'LDA')
    xc = xc.get('name') if isinstance(xc, dict) else xc
    r['functional_text'] = str(xc)
    r['functional'] = next(
        (g['id'] for g in M.FUNCTIONALS if g.get('gpaw') == xc or g['id'] == xc),
        known({'MGGA_X_TB09+MGGA_C_TPSS': 'TB09', 'GGA_X_PBE_SOL+GGA_C_PBE_SOL': 'PBEsol'}.get(xc)),
    )
    r['U'] = _gpaw_u(p.get('setups'))
    if r['U']:
        r['functional'] = known(f'{r["functional"]}+U')
        r['functional_text'] += ' + U'
    o = p.get('occupations') or {}
    r['smearing'] = float(o['width']) if isinstance(o, dict) and o.get('width') is not None else None
    r['soc'] = bool(p.get('soc'))
    noncol = r['soc'] or 'noncollinear' in str(p.get('magmoms', ''))
    r['spin'] = len(e) == 2
    if r['spin']:
        r['moment'] = m
    x = {
        'e': e,
        'occ': None if occ is None else occ.reshape(e.shape),
        'kfrac': k,
        'weights': weights,
        'fermi': fermi,
        'noncolin': noncol,
        'lsda': r['spin'],
    }
    x['nel'] = electrons(x)
    r['states'] = x
    r['path'] = is_path(bz)
    if r['path']:
        r['energy'] = r['forces'] = None  # bands on top of a fixed density
    else:
        r['kgrid'] = grid_of(bz, r['at'])
    return r


def _gpaw_u(setups):
    """Hubbard U (eV) by element or number of the atom, from the setups of GPAW: {'Ni': ':d,6.0'} or 'paw:d,6.0,0;p,2.0'."""
    out = {}
    for who, text in (setups if isinstance(setups, dict) else {'all': setups}).items():
        for part in str(text).split(':', 1)[1].split(';') if ':' in str(text) else []:
            out[str(who)] = max(out.get(str(who), 0.0), float(part.split(',')[1]))
    return out


ASE_FORMATS = {
    'abinit-out': 'ABINIT',
    'aims-output': 'FHI-aims',
    'castep-castep': 'CASTEP',
    'extxyz': 'Extended XYZ file',
    'gamess-us-out': 'GAMESS',
    'gaussian-out': 'Gaussian',
    'gpaw-log': 'GPAW',
    'gpaw-out': 'GPAW',
    'nwchem-out': 'NWChem',
    'onetep-out': 'ONETEP',
    'orca-output': 'ORCA',
    'qbox': 'Qbox',
    'traj': 'ASE trajectory',
    'turbomole': 'Turbomole',
    'vasp-out': 'VASP',
}


def by_ase(path):
    """Structure, energies and forces of any program that ASE understands. Band energies are not read this way."""
    from ase.io import formats, read

    try:
        form = formats.filetype(path)
    except (formats.UnknownFileTypeError, OSError, UnicodeDecodeError) as e:
        raise NoResults(f'{os.path.basename(path)}: the format was not recognised.') from e
    if form not in ASE_FORMATS:
        raise NoResults(f'{os.path.basename(path)}: no results in this kind of file ({form}).')
    try:
        L = read(path, index=':', format=form)
    except Exception as e:  # noqa: BLE001  (parsers of many programs fail in many ways)
        raise ImportProblem(f'{os.path.basename(path)} could not be read ({type(e).__name__}: {e}).') from e
    L = [a for a in L if a.calc is not None and a.calc.results.get('energy') is not None]
    if not L:
        raise ImportProblem(
            f'{os.path.basename(path)} holds no energy. For a structure alone, use "Add a material" on the Materials page.'
        )
    program = ASE_FORMATS[form]
    r = record(
        program, path, engine={'GPAW': 'gpaw', 'ABINIT': 'abinit', 'VASP': 'vasp'}.get(program, 'other')
    )
    for a in L:
        if a.cell.rank != 3:  # a molecule
            a.center(vacuum=6.0)
            a.pbc = False
            r['kgrid'] = [1, 1, 1]
        f = a.calc.results.get('forces')
        s = a.calc.results.get('stress')
        r['frames'].append(
            {
                'cell': a.cell[:].tolist(),
                'pos': a.get_scaled_positions(wrap=False).tolist(),
                'e': float(a.calc.results['energy']),
                'fmax': None if f is None else float(np.linalg.norm(f, axis=1).max()),
                **({} if s is None else {'pressure_GPa': float(-np.mean(s[:3]) * 160.21766)}),
            }
        )
    a = L[-1]
    r['at'] = a
    r['energy'] = r['frames'][-1]['e']
    f = a.calc.results.get('forces')
    r['forces'] = None if f is None else np.asarray(f).tolist()
    r['cell_relax'] = not np.allclose(L[0].cell[:], a.cell[:], atol=1e-6)
    r['finished'] = None  # these files do not say
    if len(L) == 1:
        r['frames'] = []
    else:
        r['notes'].append(
            {
                'level': 'info',
                'title': 'Several structures in one file',
                'text': 'They are shown as the steps of a relaxation. This kind of file does not say whether it was one, or molecular dynamics.',
            }
        )
    return r


def kind(path):
    """Which reader fits, from the first bytes of the file: 'vasprun', 'qe_xml', 'qe_out', 'gpw', 'ase' or None."""
    with open(path, 'rb') as f:
        head = f.read(6000)
    if head[:6] == b'- of U' or head[:8] == b'AFFormat':
        return 'gpw' if b'gpaw' in head[:64].lower() else 'ase'
    t = head.decode('utf-8', 'replace')
    if '<modeling' in t:
        return 'vasprun'
    if '<qes:espresso' in t or 'quantum-espresso.org/ns/qes' in t:
        return 'qe_xml'
    if 'Program PWSCF' in t:
        return 'qe_out'
    if '\0' in t:
        return None
    return 'ase'


READERS = {'vasprun': vasprun, 'qe_xml': qe_xml, 'qe_out': qe_out, 'gpw': gpw, 'ase': by_ase}
