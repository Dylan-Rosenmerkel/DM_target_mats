"""Reads the outputs of calculations that Studio did not run.

Quantum ESPRESSO (text output or data-file-schema.xml), VASP (vasprun.xml), GPAW (.gpw), and every other program whose energies and forces ASE
can read. Every reader returns the same record (see `record`); what a file does not say stays None. `kind` picks the reader from the first
bytes of a file, never from its name.
"""

import contextlib
import itertools
import math
import os
import re
import xml.etree.ElementTree as ET

import numpy as np

from . import methods as M
from . import tools as T
from .engines import qe_output
from .units import BOHR, HARTREE, RYDBERG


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


# ---------------------------------------------------------------- VASP
VASP_GGA = {
    'CA': 'LDA',
    'PE': 'PBE',
    'PS': 'PBEsol',
    'AM': 'AM05',
    'RP': 'RPBE',
    'RE': 'revPBE',
    '91': 'PW91',
    'BL': 'BLYP',
}
VASP_META = {
    'SCAN': 'SCAN',
    'R2SCAN': 'r2SCAN',
    'TPSS': 'TPSS',
    'RTPSS': 'revTPSS',
    'M06L': 'M06-L',
    'MBJ': 'TB09',
}
VASP_VDW = {'CX': 'vdW-DF-cx', 'BO': 'optB88-vdW', 'OR': 'optPBE-vdW', 'RE': 'vdW-DF', 'ML': 'vdW-DF2'}
VASP_RVV10 = {'SCAN': 15.7, 'R2SCAN': 11.95}  # BPARAM of rVV10 that was fitted to each
VASP_D = {
    1: 'D2',
    10: 'D2',
    11: 'D3zero',
    12: 'D3',
    2: 'TS',
    20: 'TS',
    202: 'MBD',
}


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


def vasp_functional(p, titles):
    """(id or None, text) from the INCAR values and the names of the PAW datasets."""

    def f(k, d=0.0):
        try:
            return float(p.get(k, d))
        except (TypeError, ValueError):
            return d

    gga = str(p.get('GGA') or '--').strip().upper()
    if gga in ('--', ''):
        t = ' '.join(titles)
        gga = 'PE' if 'PAW_PBE' in t else '91' if 'PAW_GGA' in t else 'CA' if 'PAW' in t else '--'
    base = VASP_GGA.get(gga)
    if gga == 'LIBXC':
        parts = [p.get('LIBXC1'), p.get('LIBXC2')]
        base, gga = by_parts(parts), 'LIBXC, ' + ' + '.join(str(x).strip() for x in parts if x)
    meta = str(p.get('METAGGA') or '--').strip().upper()
    meta = '' if meta in ('--', 'NONE', 'F') else meta
    added, said = (
        [],
        '',
    )  # what comes on top; Studio knows few of the combinations, the others keep their name in the text only
    if p.get('LDAU') is True:
        added, said = ['U'], ', LDAU'
    if ivdw := int(f('IVDW')):
        added, said = [*added, VASP_D.get(ivdw, '?')], said + f', IVDW = {ivdw}'
    b = f('BPARAM', 6.3)
    if meta and p.get('LUSE_VDW') is True:
        fits = (
            f('IVDW_NL', 2) == 2
            and abs(b - VASP_RVV10.get(meta, 0)) < 1e-3
            and abs(f('CPARAM', 0.0093) - 0.0093) < 1e-6
        )
        added, said = [*added, 'rVV10' if fits else '?'], said + f', LUSE_VDW, BPARAM = {b:g}'

    def answer(name, text):
        return known('+'.join([name, *added])) if name else None, text + said

    text = f'GGA = {gga}'
    if p.get('LHFCALC') is True:
        x, s = f('AEXX', 0.25), f('HFSCREEN')
        text = f'hybrid, {100 * x:g} % exact exchange, screening {s:g} per A, GGA = {gga}'
        if x > 0.999:
            return answer('EXX', text)
        if gga == 'B3':
            return answer('B3LYP', text)
        if gga == 'PE' and abs(x - 0.25) < 1e-3:
            for screen, name in ((0.0, 'PBE0'), (0.2, 'HSE06'), (0.207, 'HSE06'), (0.3, 'HSE03')):
                if abs(s - screen) < 2e-3:
                    return answer(name, text)
        return answer(None, text)
    if meta:
        return answer(VASP_META.get(meta), f'METAGGA = {meta}')
    if p.get('LUSE_VDW') is True:
        name = VASP_VDW.get(gga)
        if gga == 'MK':
            name = 'optB86b-vdW' if abs(f('PARAM2') - 1) < 1e-3 else 'rev-vdW-DF2'
        if f('IVDW_NL', 1) == 2:
            name = {('ML', 6.3): 'rVV10', ('PE', 10.0): 'PBE+rVV10L'}.get((gga, b))
            return answer(name, f'van der Waals functional rVV10, GGA = {gga}, BPARAM = {b:g}')
        return answer(name, f'van der Waals functional, GGA = {gga}')
    return answer(base, text)


def _value(e):
    """An <i> or <v> element of vasprun.xml as Python values."""
    t = (e.text or '').strip()
    kind = e.get('type')
    if kind == 'logical':
        v = [x.upper().startswith('T') for x in t.split()]
    elif kind == 'string':
        return t
    else:
        v = []
        for x in t.split():
            try:
                v.append(int(x) if kind == 'int' else float(x))
            except ValueError:
                v.append(math.nan)  # VASP prints ***** when a number does not fit
    return v if e.tag == 'v' else (v[0] if v else None)


def _rows(e):
    return np.array([[float(x) if '*' not in x else math.nan for x in r.text.split()] for r in e], float)


def _table(e):
    """The nested <set>s of a vasprun array as {comment path: rows}."""
    out = []

    def walk(s):
        if len(s) and s[0].tag == 'set':
            for c in s:
                walk(c)
        else:
            out.append(_rows(s))

    walk(e)
    return out


def vasprun(path):
    """vasprun.xml of VASP 4.6 and later. A file that breaks off is read as far as it goes."""
    root, stack, finished = None, [], True
    try:
        for event, e in ET.iterparse(path, events=('start', 'end')):
            if event == 'start':
                if root is None:
                    root = e
                stack.append(e)
            else:
                stack.pop()
    except ET.ParseError as x:
        finished = False
        if root is None:
            raise ImportProblem('This vasprun.xml cannot be read: ' + str(x)) from x
        if len(stack) > 1:  # the element that was being written is incomplete
            stack[-2].remove(stack[-1])
            if len(stack) > 2 and stack[1].tag == 'calculation':
                stack[0].remove(stack[1])
    r = record('VASP', path, engine='vasp', finished=finished)
    g = root.find('generator')
    if g is not None:
        r['version'] = ((g.findtext("i[@name='version']") or '').split() or [''])[0]
    p = {}
    for tag in (
        'parameters',
        'incar',
    ):  # what was used, then what was asked for (it has the untruncated strings)
        for e in root.find(tag).iter() if root.find(tag) is not None else ():
            if e.tag in ('i', 'v') and e.get('name') and e.get('name') not in p:  # <v>: a list, such as LDAUU
                p[e.get('name')] = _value(e)
    info = root.find('atominfo')
    first = root.find("structure[@name='initialpos']")
    if info is None or first is None:
        raise ImportProblem('This vasprun.xml breaks off before the first step: nothing to show.')
    symbols = [c.find('c').text.strip() for c in info.findall("array[@name='atoms']/set/rc")]
    symbols = [{'r': 'Zr', 'X': 'X'}.get(s, s) for s in symbols]  # some versions print 'r ' for zirconium
    titles = [c.findall('c')[-1].text for c in info.findall("array[@name='atomtypes']/set/rc")]

    def geometry(e):
        return (
            _rows(e.find("crystal/varray[@name='basis']")),
            _rows(e.find("varray[@name='positions']")),
        )

    cell, pos = geometry(first)
    calc = root.findall('calculation')
    frozen = int(p.get('ICHARG') or 0) >= 11  # bands from a fixed density: the energy means nothing
    for c in calc:
        if c.find('structure') is not None:
            cell, pos = geometry(c.find('structure'))
        f = c.find("varray[@name='forces']")
        f = _rows(f) if f is not None else None
        s = c.find("varray[@name='stress']")
        e = c.find('energy')
        last = c.findall('scstep/energy')
        energy = None
        if e is not None and e.find("i[@name='e_fr_energy']") is not None:
            energy = float(e.findtext("i[@name='e_fr_energy']"))
            if last and last[-1].find("i[@name='e_0_energy']") is not None:
                # extrapolated to zero smearing; only the last electronic step has it right (VASP bug, see ase.io.vasp)
                energy += float(last[-1].findtext("i[@name='e_0_energy']")) - float(
                    last[-1].findtext("i[@name='e_fr_energy']")
                )
        r['frames'].append(
            {
                'cell': cell.tolist(),
                'pos': pos.tolist(),
                'e': energy,
                'fmax': float(np.linalg.norm(f, axis=1).max()) if f is not None and len(f) else None,
                **({'pressure_GPa': float(np.trace(_rows(s)) / 30)} if s is not None else {}),
            }
        )
        if f is not None:
            r['forces'] = f.tolist()
    from ase import Atoms

    r['at'] = Atoms(symbols, cell=cell, scaled_positions=pos, pbc=True)
    r['energy'] = None if frozen or not r['frames'] else r['frames'][-1]['e']
    nelm = int(p.get('NELM') or 60)
    if calc:
        # with LEPSILON the steps of the field response are listed too, so their number says nothing
        response = p.get('LEPSILON') is True or int(p.get('IBRION', -1)) in (7, 8)
        r['scf_ok'] = None if frozen or response else len(calc[-1].findall('scstep')) < nelm
        r['seconds'] = sum(
            float(t.text.split()[-1]) for c in calc for t in c.findall("time[@name='totalsc']")
        )
    moving = int(p.get('NSW') or 0) > 1 and int(p.get('IBRION', -1)) in (1, 2, 3)
    if moving and r['frames']:
        r['cell_relax'] = int(p.get('ISIF') or 2) >= 3
        goal = float(p.get('EDIFFG') or 0)
        r['fmax'] = -goal if goal < 0 else None
        steps = len(r['frames'])
        r['converged'] = finished and steps < int(p['NSW'])
        if goal < 0 and r['frames'][-1]['fmax'] is not None:
            r['converged'] = r['converged'] or r['frames'][-1]['fmax'] <= -goal
    else:
        if len(r['frames']) > 1:
            r['notes'].append(
                {
                    'level': 'info',
                    'title': 'Molecular dynamics',
                    'text': f'The file holds {len(r["frames"])} steps in which the atoms move. Only the last one is shown.',
                }
            )
        r['frames'] = []
    r['ecut'] = p.get('ENMAX') or p.get('ENCUT')
    r['spin'] = p.get('ISPIN') == 2
    r['soc'] = p.get('LSORBIT') is True
    noncol = r['soc'] or p.get('LNONCOLLINEAR') is True
    r['smearing'] = float(p.get('SIGMA') or 0) if int(p.get('ISMEAR') or 0) > -4 else 0.0
    r['functional'], r['functional_text'] = vasp_functional(p, titles)
    if p.get('LDAU') is True:
        L, U = (np.atleast_1d(p.get(k) or []).tolist() for k in ('LDAUL', 'LDAUU'))
        J = np.atleast_1d(p.get('LDAUJ') or 0.0).tolist()
        if int(p.get('LDAUTYPE') or 2) == 2:  # here only the difference U - J counts
            U = [u - j for u, j in itertools.zip_longest(U, J[: len(U)], fillvalue=0.0)]
        # one number for each type of atom, and an element can have two
        types = [c.findall('c')[1].text.strip() for c in info.findall("array[@name='atomtypes']/set/rc")]
        r['U'] = {e: u for e, ell, u in zip(types, L, U) if ell >= 0 and u}

    def states(k, w, eig, fermi):
        t = _table(eig.find('array/set'))
        ns = 2 if r['spin'] else 1
        nk = len(t) // ns
        a = np.array([x[:, :2] if x.shape[1] > 1 else np.c_[x, x * math.nan] for x in t])
        a = a.reshape(ns, nk, a.shape[1], 2)
        occ = None if np.isnan(a[..., 1]).any() else a[..., 1]
        x = {
            'e': a[..., 0],
            'occ': occ,
            'kfrac': k[:nk],
            'weights': w[:nk] if w is not None and len(w) >= nk else np.ones(nk) / nk,
            'fermi': fermi,
            'noncolin': noncol,
            'lsda': r['spin'],
        }
        x['nel'] = float(p['NELECT']) if p.get('NELECT') else electrons(x)
        return x

    kp = root.find('kpoints')
    dos = calc[-1].find('dos') if calc else None
    fermi = None
    if dos is not None and dos.find("i[@name='efermi']") is not None:
        with contextlib.suppress(ValueError):  # printed as ****** when it is not known
            fermi = float(dos.findtext("i[@name='efermi']"))
    eig = [c.find('eigenvalues') for c in calc if c.find('eigenvalues') is not None]
    if kp is not None and kp.find("varray[@name='kpointlist']") is not None:
        k = _rows(kp.find("varray[@name='kpointlist']"))
        w = kp.find("varray[@name='weights']")
        w = _rows(w)[:, 0] if w is not None else None
        gen = kp.find('generation')
        n = gen.find("v[@name='divisions']") if gen is not None else None
        if n is not None:
            r['kgrid'] = [int(v) for v in _value(n)]
        r['path'] = r['kgrid'] is None and (
            (gen is not None and gen.get('param') == 'listgenerated') or is_path(k, w)
        )
        if eig:
            r['states'] = states(k, w, eig[-1], fermi)
        if r['kgrid'] is None and not r['path']:
            r['kgrid'] = grid_of(k, r['at'], w)
    opt = calc[-1].find('eigenvalues_kpoints_opt') if calc else None
    if opt is not None:  # KPOINTS_OPT: a second set of k-points in the same run
        k = _rows(opt.find("kpoints/varray[@name='kpointlist']"))
        if is_path(k):
            r['second'] = states(k, None, opt.find('eigenvalues'), fermi)
    if dos is not None and dos.find('total/array/set') is not None:
        r['dos'] = _vasp_dos(dos, symbols, r['spin'])
    loss = calc[-1].findall('dielectricfunction') if calc else []
    if loss and p.get('LOPTICS') is True:
        r['optics'] = _vasp_optics(loss, float(p.get('CSHIFT') or 0.1))
    return r


def _vasp_dos(dos, symbols, spin):
    """Total density of states and its share per element and orbital; None when the energy grid is too coarse to be useful."""
    total = _table(dos.find('total/array/set'))[: 2 if spin else 1]
    parts = {}
    a = dos.find('partial/array')
    if a is not None:
        names = [f.text.strip() for f in a.findall('field')][1:]
        for i, ion in enumerate(a.find('set')):
            for s in list(ion)[: 2 if spin else 1]:
                v = _rows(s)
                for j, name in enumerate(names):
                    orbital = (
                        'd' if name.startswith('x2') else name[0]
                    )  # px, py, pz -> p; x2-y2 is the fifth d
                    key = f'{symbols[i]} {orbital}'
                    parts[key] = parts.get(key, 0) + v[:, 1 + j]
    if not parts and len(total[0]) < 1000:
        return None
    return {
        'e': total[0][:, 0].tolist(),
        'total': [t[:, 1].tolist() for t in total],
        'parts': {k: v.tolist() for k, v in parts.items() if v.max() > 1e-4},
        'how': 'spheres',
    }


def _vasp_optics(found, eta):
    """Dielectric function of LOPTICS = .TRUE. along x, y and z."""
    best = next((e for e in found if 'density-density' in (e.get('comment') or '')), found[0])
    im, re_ = _rows(best.find('imag/array/set')), _rows(best.find('real/array/set'))
    ok = np.isfinite(im).all(axis=1) & np.isfinite(re_).all(axis=1)
    im, re_ = im[ok], re_[ok]
    D = {}
    for i, a in enumerate('xyz'):
        e = re_[:, 1 + i] + 1j * im[:, 1 + i]
        D[a] = {'eps1': e.real.tolist(), 'eps2': e.imag.tolist(), 'elf': (-1 / e).imag.tolist()}
    if all(np.allclose(im[:, 1], im[:, 1 + i], atol=1e-3 * max(1.0, im[:, 1:4].max())) for i in (1, 2)):
        D = {'x': D['x']}
    return {'w': im[:, 0].tolist(), 'eta': eta, 'scissor': 0.0, 'directions': D}


# ---------------------------------------------------------------- Quantum ESPRESSO
QE_XC = {
    'PBE': 'PBE',
    'SLA PW PBE PBE': 'PBE',
    'SLA PW PBX PBC': 'PBE',
    'PBESOL': 'PBEsol',
    'SLA PW PSX PSC': 'PBEsol',
    'PZ': 'LDA',
    'LDA': 'LDA',
    'SLA PZ NOGX NOGC': 'LDA',
    'SLA PW NOGX NOGC': 'LDA',
    'PW91': 'PW91',
    'SLA PW GGX GGC': 'PW91',
    'BLYP': 'BLYP',
    'SLA LYP B88 BLYP': 'BLYP',
    'REVPBE': 'revPBE',
    'SLA PW REVX PBC': 'revPBE',
    'WC': 'WC',
    'SCAN': 'SCAN',
    'R2SCAN': 'r2SCAN',
    'TPSS': 'TPSS',
    'M06L': 'M06-L',
    'TB09': 'TB09',
    'HSE': 'HSE06',
    'PBE0': 'PBE0',
    'B3LYP': 'B3LYP',  # with another fit of the uniform gas, which moves gaps by 0.003 eV and all levels by 0.1 eV
    'B3LYP-V1R': 'B3LYP',
    'GAUPBE': 'Gau-PBE',
    'GAUP': 'Gau-PBE',
    'HF': 'EXX',
    'VDW-DF': 'vdW-DF',
    'VDW-DF2': 'vdW-DF2',
    'VDW-DF-CX': 'vdW-DF-cx',
    'VDW-DF-OBK8': 'optB88-vdW',
    'VDW-DF-OB86': 'optB86b-vdW',
    'VDW-DF2-B86R': 'rev-vdW-DF2',
    'VDW-DF3-OPT1': 'vdW-DF3-opt1',
    'RVV10': 'rVV10',
}
QE_D3 = ('grimme-d3', 'dft-d3')
D3_KIND = {'3': 'D3zero', '4': 'D3'}  # dftd3_version; without it pw.x takes 3, the older damping
QE_VDW = {
    'grimme-d2': 'D2',
    'dft-d': 'D2',
    'ts': 'TS',
    'ts-vdw': 'TS',
    'tkatchenko-scheffler': 'TS',
    'mbd': 'MBD',
    'mbd_vdw': 'MBD',
    'many-body-dispersion': 'MBD',
    'xdm': 'XDM',
}
QE_HYBRID = {'HSE06': (0.25, 0.106), 'PBE0': (0.25, None)}  # share of exact exchange, screening (1/Bohr)
LIBXC = {(-263, -267): 'SCAN', (-497, -498): 'r2SCAN', (-208, -231): 'TB09'}


def qe_functional(text, extra=''):
    """(id or None, text). `extra`: dispersion or Hubbard, named the way Studio does."""
    t = ' '.join(re.sub(r'[+]', ' ', text.split('(')[0]).upper().split())
    base = QE_XC.get(t)
    if t.startswith('XC-') or 'L-' in t:  # XC-000I-000I-000I-000I-263L-267L: libxc numbers
        base = LIBXC.get(tuple(-int(n) for n in re.findall(r'(\d+)L', t) if int(n)))
    return known(f'{base}+{extra}' if extra and base else base), (
        text.strip() + (' + ' + extra if extra else '')
    )


def _added_xml(out):
    """What comes on top of the functional, from the output part of the XML file: (such as 'U' or 'D3', {element: Hubbard U in eV})."""
    added, U = ['U'] if out.find('dft/dftU') is not None else [], {}
    if vdw := (out.findtext('dft/vdW/vdw_corr') or '').strip().lower():
        version = (out.findtext('dft/vdW/dftd3_version') or '3').strip()
        added.append(
            D3_KIND.get(version, 'D3 of version ' + version) if vdw in QE_D3 else QE_VDW.get(vdw, vdw)
        )
    for u in out.findall('dft/dftU/Hubbard_U'):
        if value := float(u.text) * HARTREE:
            U[_element(u.get('specie', ''))] = round(value, 6)
    return '+'.join(added), U


def _added_text(t):
    """The same from the text output."""
    added = ['U'] if re.search(r'Hubbard (?:projectors|\w+ parameters)|Simplified (?:LDA|DFT)\+U', t) else []
    if 'DFT-D3 Dispersion' in t:
        added.append('D3 (the text output does not say which damping, data-file-schema.xml does)')
    elif 'mbdlib' in t:  # MBD starts from the quantities of TS and prints their names too
        added.append('MBD')
    elif 'TS-vdW initialization' in t:
        added.append('TS')
    elif 'Dispersion Correction' in t:
        added.append('D2')
    U = re.findall(r'^\s+U\((\w+)-\w+\)\s*=\s*([\d.]+)', t, re.M)
    return '+'.join(added), {_element(a): float(u) for a, u in U}


def _usual_hybrid(r, fraction, screening=None):
    """QE names a hybrid after its family. With another share of exact exchange or another range it is not the one Studio knows."""
    share, reach = QE_HYBRID.get(r['functional'], (None, None))
    changed = share and fraction is not None and abs(fraction - share) > 1e-4
    if changed or reach and screening is not None and abs(screening - reach) > 1e-3:
        r['functional'] = None
        r['functional_text'] += f' with {100 * fraction:g} % exact exchange' + (
            f' and a screening of {screening:g} per Bohr' if screening else ''
        )


def _qe_xml(path):
    """data-file-schema.xml, which has every number in full precision."""
    root = ET.parse(path).getroot()
    x = qe_output.read_xml(path)
    inp, out = root.find('input'), root.find('output')
    kind = (inp.findtext('control_variables/calculation') or 'scf').strip()
    r = record('Quantum ESPRESSO', path, engine='qe')
    v = root.find('general_info/creator')
    r['version'] = v.get('VERSION', '') if v is not None else ''
    from ase import Atoms

    symbols = [_element(s) for s in x['symbols']]
    r['at'] = Atoms(symbols, cell=x['cell'], positions=x['positions'], pbc=True)
    r['ecut'] = float(out.findtext('basis_set/ecutwfc')) * HARTREE
    extra, r['U'] = _added_xml(out)
    r['functional'], r['functional_text'] = qe_functional(out.findtext('dft/functional') or '?', extra)
    share, reach = (out.findtext('dft/hybrid/' + k) for k in ('exx_fraction', 'screening_parameter'))
    _usual_hybrid(r, share and float(share), reach and float(reach))
    b = out.find('band_structure')
    r['soc'] = (out.findtext('magnetization/spinorbit') or b.findtext('spinorbit') or '').strip() == 'true'
    r['spin'] = x['lsda']
    s = b.find('smearing')
    r['smearing'] = float(s.get('degauss')) * HARTREE if s is not None else 0.0
    occ = np.array([[float(v) for v in k.findtext('occupations').split()] for k in b.findall('ks_energies')])
    if x['lsda']:
        n = occ.shape[1] // 2
        occ = np.stack([occ[:, :n], occ[:, n:]])
    else:
        occ = occ[None]
    r['states'] = dict(
        {k: x[k] for k in ('e', 'kfrac', 'weights', 'fermi', 'nel', 'noncolin', 'lsda')}, occ=occ
    )
    mp = b.find('starting_k_points/monkhorst_pack')
    if mp is not None:
        r['kgrid'] = [int(mp.get(f'nk{i}')) for i in (1, 2, 3)]
    else:
        r['path'] = kind == 'bands' or is_path(x['kfrac'], x['weights'])
        r['kgrid'] = None if r['path'] else grid_of(x['kfrac'], r['at'], x['weights'])
    q = out.find('dft/hybrid/qpoint_grid')
    q = q is not None and [int(q.get(f'nqx{i}') or 1) for i in (1, 2, 3)]
    if q and r['kgrid'] and q != r['kgrid']:
        r['notes'].append(
            {
                'level': 'warn',
                'title': 'Exact exchange',
                'text': f'It was sampled at {" × ".join(map(str, q))} momenta (nqx1, nqx2, nqx3), for {" × ".join(map(str, r["kgrid"]))} k-points. '
                'Gaps are then too large, often by more than 1 eV.',
            }
        )
    if kind not in ('bands', 'nscf'):
        r['energy'] = x['energy']
        r['forces'] = x['forces'].tolist() if 'forces' in x else None
        c = out.findtext('convergence_info/scf_conv/convergence_achieved')
        r['scf_ok'] = None if c is None else c.strip() == 'true'
        if x.get('moment') is not None and x['lsda']:
            r['moment'] = x['moment']
    if kind in ('relax', 'vc-relax'):

        def vec(e):
            return np.array(e.text.split(), float)

        for step in root.findall('step') + [out]:
            st = step.find('atomic_structure')
            cell = np.array([vec(st.find('cell/' + a)) for a in ('a1', 'a2', 'a3')]) * BOHR
            pos = np.array([vec(a) for a in st.find('atomic_positions')]) * BOHR
            f = step.find('forces')
            r['frames'].append(
                {
                    'cell': cell.tolist(),
                    'pos': (pos @ np.linalg.inv(cell)).tolist(),
                    'e': float(step.findtext('total_energy/etot')) * HARTREE,
                    'fmax': float(np.linalg.norm(vec(f).reshape(-1, 3), axis=1).max()) * HARTREE / BOHR
                    if f is not None
                    else None,
                }
            )
        r['cell_relax'] = kind == 'vc-relax'
        t = inp.findtext('control_variables/forc_conv_thr')
        r['fmax'] = float(t) * HARTREE / BOHR if t else None
        c = out.findtext('convergence_info/opt_conv/convergence_achieved')
        r['converged'] = None if c is None else c.strip() == 'true'
    t = root.find('timing_info/total/wall')
    r['seconds'] = float(t.text) if t is not None else None
    return r


def _element(name):
    """'Sn1', 'Fe_up' or 'PB' -> chemical symbol."""
    from ase.data import chemical_symbols

    m = re.match(r'[A-Za-z]{1,2}', name.strip())
    s = (m[0] if m else 'X').capitalize()
    return s if s in chemical_symbols else s[:1]


def qe_out(path):
    """Text output of pw.x: scf, nscf, bands, relax or vc-relax."""
    with open(path, encoding='utf-8', errors='replace') as f:
        t = f.read()
    r = record('Quantum ESPRESSO', path, engine='qe', finished='JOB DONE' in t)

    def last(pattern, default=None, kind=float):
        m = re.findall(pattern, t)
        return kind(m[-1]) if m else default

    r['version'] = last(r'Program PWSCF v\.(\S+)', '', str)
    alat = last(r'lattice parameter \(alat\)\s*=\s*([\d.]+)')
    axes = re.search(r'crystal axes:.*\n((?:\s*a\(\d\) = \(.*\n){3})', t)
    sites = re.search(r'site n\.\s+atom\s+positions \(alat units\)\n((?:.*tau\(.*\n)+)', t)
    if not (alat and axes and sites):
        raise ImportProblem('This Quantum ESPRESSO output breaks off before the crystal is described.')
    cell = np.array(re.findall(r'-?\d+\.\d+', axes[1]), float).reshape(3, 3) * alat * BOHR
    names, pos = [], []
    for line in sites[1].splitlines():
        names.append(_element(line.split()[1]))
        pos.append([float(v) for v in re.findall(r'-?\d+\.\d+', line.split('=')[-1])[:3]])
    from ase import Atoms

    at = Atoms(names, cell=cell, positions=np.array(pos) * alat * BOHR, pbc=True)
    r['ecut'] = (
        last(r'kinetic-energy cutoff\s*=\s*([\d.]+)', None)
        and last(r'kinetic-energy cutoff\s*=\s*([\d.]+)') * RYDBERG
    )
    extra, r['U'] = _added_text(t)
    r['functional'], r['functional_text'] = qe_functional(
        last(r'Exchange-correlation= *(.+)', '?', str), extra
    )
    _usual_hybrid(r, last(r'EXX-fraction\s*=\s*([\d.]+)'))
    r['soc'] = 'with spin-orbit' in t
    noncol = r['soc'] or 'Noncollinear calculation' in t or 'Non-collinear' in t
    r['spin'] = 'SPIN UP' in t or bool(re.search(r'Starting magnetic structure', t)) and not noncol
    r['smearing'] = last(r'smearing, width \(Ry\)=\s*([\d.]+)', 0.0) * RYDBERG
    moving = 'BFGS Geometry Optimization' in t
    fixed = 'Band Structure Calculation' in t  # nscf or bands: no energy, no forces
    E = [float(v) * RYDBERG for v in re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', t)]
    if E and not fixed:
        r['energy'] = E[-1]
        r['scf_ok'] = 'convergence NOT achieved' not in t
    if moving:
        r['frames'], at = _qe_frames(t, at)
        r['cell_relax'] = 'CELL_PARAMETERS' in t
        r['converged'] = 'bfgs converged' in t if r['finished'] else False
        v = last(r'force convergence thresh\.\s*=\s*([\d.E+-]+)')
        r['fmax'] = v * RYDBERG / BOHR if v else None
    f = qe_output.last_forces(t, len(at))
    if f is not None and not fixed:
        r['forces'] = f.tolist()
    if r['spin']:
        r['moment'] = last(r'total magnetization\s+=\s+(-?[\d.]+)')
    r['at'] = at
    w = re.findall(r'PWSCF\s+:.*CPU\s+(.+?)\s*WALL', t)
    if w:
        unit = {'d': 86400, 'h': 3600, 'm': 60, 's': 1}
        r['seconds'] = sum(float(a) * unit[b] for a, b in re.findall(r'([\d.]+)\s*([dhms])', w[-1]))
    _qe_states(t, r, noncol, last)
    return r


def _qe_frames(t, at):
    """Every step of a relaxation. The geometry printed after a step belongs to the next one."""
    from ase.units import Bohr

    out = []
    cell, pos = at.cell[:].copy(), at.get_scaled_positions(wrap=False)
    for b in re.split(r'(?=\n!\s+total energy)', t)[1:]:
        f = re.findall(r'atom\s+\d+ type\s+\d+\s+force =\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)', b)[
            : len(at)
        ]
        p = re.search(r'P=\s*(-?[\d.]+)', b)
        out.append(
            {
                'cell': cell.tolist(),
                'pos': pos.tolist(),
                'e': float(re.search(r'!\s+total energy\s+=\s+(-?[\d.]+)', b)[1]) * RYDBERG,
                'fmax': float(np.linalg.norm(np.array(f, float), axis=1).max()) * RYDBERG / BOHR
                if f
                else None,
                **({'pressure_GPa': float(p[1]) / 10} if p else {}),
            }
        )
        c = re.search(
            r'CELL_PARAMETERS\s*[({]?\s*(\w+)\s*(?:=\s*([\d.]+))?\s*[)}]?\n((?:\s*(?:-?[\d.]+\s+){2}-?[\d.]+\s*\n){3})',
            b,
        )
        if c:
            scale = {'angstrom': 1.0, 'bohr': Bohr, 'alat': float(c[2] or 1) * Bohr}[c[1].lower()]
            cell = np.array(c[3].split(), float).reshape(3, 3) * scale
        a = re.search(r'ATOMIC_POSITIONS\s*[({]?\s*(\w+)\s*[)}]?\n((?:\s*[A-Za-z]\S*\s+-?[\d.]+.*\n)+)', b)
        if a:
            q = np.array([line.split()[1:4] for line in a[2].splitlines()[: len(at)]], float)
            if a[1].lower() == 'crystal':
                pos = q
            else:
                alat = re.search(r'lattice parameter \(alat\)\s*=\s*([\d.]+)', t)
                scale = {'angstrom': 1.0, 'bohr': Bohr, 'alat': float(alat[1]) * Bohr}[a[1].lower()]
                pos = q * scale @ np.linalg.inv(cell)
    at = at.copy()
    if out:  # the structure that the last energy and forces belong to
        at.set_cell(out[-1]['cell'])
        at.set_scaled_positions(out[-1]['pos'])
    return out, at


def _qe_states(t, r, noncol, last):
    """Eigenvalues printed at the end of a run. pw.x leaves them out for more than 100 k-points unless verbosity is 'high'."""
    end = max(t.rfind('End of self-consistent calculation'), t.rfind('End of band structure calculation'))
    block = t[end:] if end >= 0 else ''
    hits = list(
        re.finditer(
            r'\n\s+k =\s*(.+?)\s*\(\s*\d+ PWs\)\s+bands \(ev\):\s*\n\n((?:[ \t]*-?[\d.*][^\n]*\n)+)', block
        )
    )
    number = re.compile(r'-?\d+\.\d+')
    if not hits:
        why = (
            "Quantum ESPRESSO prints them only with verbosity = 'high' when there are many k-points. "
            'The file data-file-schema.xml in the .save folder always has them: open that one'
        )
        if r['energy'] is None:
            raise ImportProblem(f'{os.path.basename(r["file"])} holds no band energies. {why} instead.')
        if end >= 0:
            r['notes'].append(
                {
                    'level': 'info',
                    'title': 'No band energies in this file',
                    'text': f'{why} together with this output.',
                }
            )
        return
    alat = last(r'lattice parameter \(alat\)\s*=\s*([\d.]+)') * BOHR
    k = np.array([[float(v) for v in number.findall(m[1])[:3]] for m in hits]) / alat
    e = [[float(v) for v in number.findall(m[2])] for m in hits]
    n = min(map(len, e))
    e = np.array([v[:n] for v in e])
    lsda = 'SPIN UP' in block and 'SPIN DOWN' in block
    # the list at the start has more digits than the headings, but pw.x prints it only for up to 100 k-points
    intro = t.split('number of k points=')[-1].split('cryst. coord.')[0]
    listed = re.findall(r'k\(\s*\d+\) = \((.*?)\), wk =\s*([\d.]+)', intro)
    w = np.array([v[1] for v in listed], float)
    if len(listed) == len(k):
        k = np.array([[float(v) for v in number.findall(v[0])] for v in listed]) / alat
    if lsda:
        half = len(e) // 2
        e, k = np.stack([e[:half], e[half:]]), k[:half]
    else:
        e = e[None]
    w = w[: len(k)] if len(w) >= len(k) else np.ones(len(k)) / len(k)
    fermi = last(r'the Fermi energy is\s+(-?[\d.]+) ev')
    up = re.findall(r'highest occupied, lowest unoccupied level \(ev\):\s+(-?[\d.]+)\s+(-?[\d.]+)', t)
    top = last(r'highest occupied level \(ev\):\s+(-?[\d.]+)')
    if fermi is None:
        fermi = (float(up[-1][0]) + float(up[-1][1])) / 2 if up else top
    cell = r['at'].cell[:]
    x = {
        'e': e,
        'occ': None,
        'kfrac': k @ cell.T,  # k in units of 2 pi per Angstrom
        'weights': w,
        'fermi': fermi,
        'nel': last(r'number of electrons\s+=\s+([\d.]+)'),
        'noncolin': noncol,
        'lsda': lsda,
    }
    if r['cell_relax']:  # k-points are printed in units of the starting cell's lattice parameter: still right
        x['kfrac'] = np.round(x['kfrac'], 4)
    r['states'] = x
    r['spin'] = lsda
    r['path'] = is_path(x['kfrac'], w)
    if not r['path']:
        r['kgrid'] = grid_of(np.round(x['kfrac'], 4), r['at'], w)


# ---------------------------------------------------------------- GPAW and everything ASE reads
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


READERS = {'vasprun': vasprun, 'qe_xml': _qe_xml, 'qe_out': qe_out, 'gpw': gpw, 'ase': by_ase}
