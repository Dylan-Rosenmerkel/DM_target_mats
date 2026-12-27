"""Reads the results of VASP (vasprun.xml)."""

import contextlib
import itertools
import math
import xml.etree.ElementTree as ET

import numpy as np
from ase import Atoms

from .records import ImportProblem, by_parts, electrons, grid_of, is_path, known, record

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
    # What comes on top; Studio knows few of the combinations, the others keep their name in the text only
    added, said = (
        [],
        '',
    )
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


def _tree(path):
    """(root element, whether the file is complete). What was being written when a file broke off is left out."""
    root, stack = None, []
    try:
        for event, e in ET.iterparse(path, events=('start', 'end')):
            if event == 'start':
                if root is None:
                    root = e
                stack.append(e)
            else:
                stack.pop()
    except ET.ParseError as x:
        if root is None:
            raise ImportProblem('This vasprun.xml cannot be read: ' + str(x)) from x
        if len(stack) > 1:  # the step, or the list of atoms, that was being written
            root.remove(stack[1])
        return root, False
    return root, True


def _parameters(root):
    """The settings of the run: what was used, then what was asked for, which has the untruncated strings."""
    p = {}
    for tag in ('parameters', 'incar'):
        part = root.find(tag)
        for e in () if part is None else part.iter():
            if e.tag in ('i', 'v') and e.get('name') and e.get('name') not in p:  # <v>: a list, such as LDAUU
                p[e.get('name')] = _value(e)
    return p


def _geometry(e):
    """(cell, positions in fractions) of a <structure>."""
    return _rows(e.find("crystal/varray[@name='basis']")), _rows(e.find("varray[@name='positions']"))


def _energy(step):
    """The free energy of a step, extrapolated to zero smearing."""
    e = step.find('energy')
    if e is None or e.find("i[@name='e_fr_energy']") is None:
        return None
    energy = float(e.findtext("i[@name='e_fr_energy']"))
    last = step.findall('scstep/energy')
    if last and last[-1].find("i[@name='e_0_energy']") is not None:
        # only the last electronic step has the extrapolated one right (VASP bug, see ase.io.vasp)
        energy += float(last[-1].findtext("i[@name='e_0_energy']")) - float(
            last[-1].findtext("i[@name='e_fr_energy']")
        )
    return energy


class _Vasprun:
    """One vasprun.xml. Each method fills in one part of the record `r`."""

    def __init__(self, path):
        self.root, finished = _tree(path)
        self.r = record('VASP', path, engine='vasp', finished=finished)
        self.p = _parameters(self.root)
        self.info = self.root.find('atominfo')
        self.first = self.root.find("structure[@name='initialpos']")
        if self.info is None or self.first is None:
            raise ImportProblem('This vasprun.xml breaks off before the first step: nothing to show.')
        symbols = [c.find('c').text.strip() for c in self.info.findall("array[@name='atoms']/set/rc")]
        self.symbols = [{'r': 'Zr'}.get(s, s) for s in symbols]  # some versions print 'r ' for zirconium
        self.steps = self.root.findall('calculation')
        self.frozen = self.whole('ICHARG') >= 11  # bands from a fixed density: the energy means nothing

    def whole(self, key, usual=0):
        return int(self.p.get(key) or usual)

    def number(self, key, usual=0.0):
        return float(self.p.get(key) or usual)

    def on(self, key):
        return self.p.get(key) is True

    def last(self, tag):
        """This element of the last step, or None."""
        return self.steps[-1].find(tag) if self.steps else None

    def version(self):
        g = self.root.find('generator')
        if g is not None:
            self.r['version'] = ((g.findtext("i[@name='version']") or '').split() or [''])[0]

    def geometry(self):
        """The steps of the atoms with their energies and forces, and the last arrangement."""
        r, (cell, pos) = self.r, _geometry(self.first)
        for step in self.steps:
            if step.find('structure') is not None:
                cell, pos = _geometry(step.find('structure'))
            f, s = (step.find(f"varray[@name='{name}']") for name in ('forces', 'stress'))
            frame = {'cell': cell.tolist(), 'pos': pos.tolist(), 'e': _energy(step), 'fmax': None}
            if f is not None:
                f = _rows(f)
                r['forces'] = f.tolist()
                frame['fmax'] = float(np.linalg.norm(f, axis=1).max()) if len(f) else None
            if s is not None:
                frame['pressure_GPa'] = float(np.trace(_rows(s)) / 30)
            r['frames'].append(frame)
        r['at'] = Atoms(self.symbols, cell=cell, scaled_positions=pos, pbc=True)
        r['energy'] = None if self.frozen or not r['frames'] else r['frames'][-1]['e']

    def convergence(self):
        """Did the electrons and the atoms come to rest, and how long did it take."""
        r = self.r
        if self.steps:
            # with LEPSILON the steps of the field response are listed too, so their number says nothing
            response = self.on('LEPSILON') or int(self.p.get('IBRION', -1)) in (7, 8)
            enough = len(self.steps[-1].findall('scstep')) < self.whole('NELM', 60)
            r['scf_ok'] = None if self.frozen or response else enough
            r['seconds'] = sum(
                float(t.text.split()[-1]) for c in self.steps for t in c.findall("time[@name='totalsc']")
            )
        moving = self.whole('NSW') > 1 and int(self.p.get('IBRION', -1)) in (1, 2, 3)
        if moving and r['frames']:
            r['cell_relax'] = self.whole('ISIF', 2) >= 3
            goal, left = self.number('EDIFFG'), r['frames'][-1]['fmax']
            r['fmax'] = -goal if goal < 0 else None
            r['converged'] = r['finished'] and len(r['frames']) < self.whole('NSW')
            if goal < 0 and left is not None:
                r['converged'] = r['converged'] or left <= -goal
            return
        if len(r['frames']) > 1:
            r['notes'].append(
                {
                    'level': 'info',
                    'title': 'Molecular dynamics',
                    'text': f'The file holds {len(r["frames"])} steps in which the atoms move. Only the last one is shown.',
                }
            )
        r['frames'] = []

    def settings(self):
        r, p = self.r, self.p
        r['ecut'] = p.get('ENMAX') or p.get('ENCUT')
        r['spin'] = p.get('ISPIN') == 2
        r['soc'] = self.on('LSORBIT')
        r['smearing'] = self.number('SIGMA') if self.whole('ISMEAR') > -4 else 0.0
        types = [c.findall('c') for c in self.info.findall("array[@name='atomtypes']/set/rc")]
        r['functional'], r['functional_text'] = vasp_functional(p, [c[-1].text for c in types])
        if self.on('LDAU'):
            L, U = (np.atleast_1d(p.get(k) or []).tolist() for k in ('LDAUL', 'LDAUU'))
            J = np.atleast_1d(p.get('LDAUJ') or 0.0).tolist()
            if self.whole('LDAUTYPE', 2) == 2:  # here only the difference U - J counts
                U = [u - j for u, j in itertools.zip_longest(U, J[: len(U)], fillvalue=0.0)]
            # one number for each type of atom, and an element can have two
            r['U'] = {c[1].text.strip(): u for c, ell, u in zip(types, L, U) if ell >= 0 and u}

    def fermi(self):
        dos = self.last('dos')
        if dos is not None and dos.find("i[@name='efermi']") is not None:
            with contextlib.suppress(ValueError):  # printed as ****** when it is not known
                return float(dos.findtext("i[@name='efermi']"))
        return None

    def states(self, k, w, eig):
        """The energies of an <eigenvalues> at the k-points k with the weights w (None: equal ones)."""
        t = _table(eig.find('array/set'))
        ns = 2 if self.r['spin'] else 1
        nk = len(t) // ns
        a = np.array([x[:, :2] if x.shape[1] > 1 else np.c_[x, x * math.nan] for x in t])
        a = a.reshape(ns, nk, a.shape[1], 2)
        x = {
            'e': a[..., 0],
            'occ': None if np.isnan(a[..., 1]).any() else a[..., 1],
            'kfrac': k[:nk],
            'weights': w[:nk] if w is not None and len(w) >= nk else np.ones(nk) / nk,
            'fermi': self.fermi(),
            'noncolin': self.r['soc'] or self.on('LNONCOLLINEAR'),
            'lsda': self.r['spin'],
        }
        x['nel'] = float(self.p['NELECT']) if self.p.get('NELECT') else electrons(x)
        return x

    def momenta(self):
        """The k-points, a grid or lines, and the energies there."""
        r, kp = self.r, self.root.find('kpoints')
        if kp is not None and kp.find("varray[@name='kpointlist']") is not None:
            k = _rows(kp.find("varray[@name='kpointlist']"))
            w = kp.find("varray[@name='weights']")
            w = _rows(w)[:, 0] if w is not None else None
            how = kp.find('generation')
            n = how.find("v[@name='divisions']") if how is not None else None
            if n is not None:
                r['kgrid'] = [int(v) for v in _value(n)]
            lines = how is not None and how.get('param') == 'listgenerated'
            r['path'] = r['kgrid'] is None and (lines or is_path(k, w))
            found = [c.find('eigenvalues') for c in self.steps if c.find('eigenvalues') is not None]
            if found:
                r['states'] = self.states(k, w, found[-1])
            if r['kgrid'] is None and not r['path']:
                r['kgrid'] = grid_of(k, r['at'], w)
        second = self.last('eigenvalues_kpoints_opt')
        if second is not None:  # KPOINTS_OPT: a second set of k-points in the same run
            k = _rows(second.find("kpoints/varray[@name='kpointlist']"))
            if is_path(k):
                r['second'] = self.states(k, None, second.find('eigenvalues'))

    def spectra(self):
        """Density of states and, with LOPTICS, the dielectric function."""
        dos = self.last('dos')
        if dos is not None and dos.find('total/array/set') is not None:
            self.r['dos'] = _dos(dos, self.symbols, self.r['spin'])
        found = self.steps[-1].findall('dielectricfunction') if self.steps else []
        if found and self.on('LOPTICS'):
            self.r['optics'] = _optics(found, self.number('CSHIFT', 0.1))


def vasprun(path):
    """vasprun.xml of VASP 4.6 and later. A file that breaks off is read as far as it goes."""
    f = _Vasprun(path)
    for part in (f.version, f.geometry, f.convergence, f.settings, f.momenta, f.spectra):
        part()
    return f.r


def _dos(dos, symbols, spin):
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
                    # px, py, pz -> p; x2-y2 is the fifth d
                    orbital = 'd' if name.startswith('x2') else name[0]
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


def _optics(found, eta):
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
