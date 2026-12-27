"""Pseudopotentials in the UPF format: what a file says, and which files a run takes. Quantum ESPRESSO, ABINIT and the built-in engine read them."""

import glob
import os
import re

import numpy as np
from ase.data import atomic_numbers

from .. import config
from .. import methods as M
from ..files import read_text


def read_upf_header(path):
    """{element, z_valence, rel (no|scalar|full), type (NC|US|PAW), xc, cutoff hint, number of orbitals} from a UPF 1 or 2 file."""
    with open(path, encoding='utf-8', errors='replace') as f:
        t = f.read(400000)
    h = {}
    m = re.search(r'<PP_HEADER(.*?)(/>|>)', t, re.S)
    if m and '=' in m[1]:
        a = {k: v.strip() for k, v in re.findall(r'(\w+)\s*=\s*"([^"]*)"', m[1])}
        h = {
            'element': a.get('element', '').strip(),
            'z_valence': float(a.get('z_valence', 0).replace('D', 'E')),
            'rel': a.get('relativistic', 'scalar'),
            'type': a.get('pseudo_type', 'NC'),
            'xc': a.get('functional', ''),
            'so': a.get('has_so', 'F').strip().upper()[:1] == 'T' or a.get('has_so', '').lower() == '.true.',
            'nlcc': a.get('core_correction', 'F').upper().strip('.')[:1] == 'T',
            'ecut': float((a.get('wfc_cutoff') or '0').replace('D', 'E')),
            'nwfc': int(a.get('number_of_wfc', 0) or 0),
        }
    else:
        b = re.search(r'<PP_HEADER>(.*?)</PP_HEADER>', t, re.S)
        if not b:
            return None
        L = b[1].strip().splitlines()
        z = next((x.split()[0] for x in L if 'Z valence' in x), '0')
        so = '<PP_ADDINFO>' in t or 'PP_SPIN_ORB' in t
        h = {
            'element': L[1].split()[0],
            'z_valence': float(z.replace('D', 'E')),
            'rel': 'full' if so else 'scalar',
            'type': L[2].split()[0],
            'xc': ' '.join(L[4].split()[:4]) if len(L) > 4 else '',
            'so': so,
            'nlcc': 'T' in L[3].split()[0],
            'ecut': 0.0,
            'nwfc': t.count('<PP_CHI') or 1,
        }
    h['file'], h['path'] = os.path.basename(path), os.path.abspath(path)
    return h if h['element'] in atomic_numbers else None


def atomic_shells(path, spinors=False):
    """The atomic orbitals in a UPF 2 file, in its order: [(energy in Ry, number of functions)]; spinors: counted with spin."""
    with open(path, encoding='utf-8', errors='replace') as f:
        t = f.read()
    j = [float(x) for x in re.findall(r'<PP_RELWFC\.\d+[^>]*?\bjchi\s*=\s*"\s*([\d.]+)', t)]
    out = []
    for i, tag in enumerate(re.findall(r'<PP_CHI\.\d+(.*?)>', t, re.S)):
        a = {k: v.strip() for k, v in re.findall(r'(\w+)\s*=\s*"([^"]*)"', tag)}
        n = 2 * int(a['l']) + 1
        if spinors:
            n = int(2 * j[i] + 1) if j else 2 * n
        out.append((float(a.get('pseudo_energy', '0').replace('D', 'E')), n))
    return out


_PP = {}


def pseudos():
    """Every readable pseudopotential in the search folders: [{element, rel, type, path, ...}]."""
    out = []
    for d in config.pseudo_dirs():
        for p in sorted(glob.glob(os.path.join(d, '*.[uU][pP][fF]'))):
            k = (p, os.path.getmtime(p))
            if k not in _PP:
                try:
                    _PP[k] = read_upf_header(p)
                except (OSError, ValueError, StopIteration, IndexError):
                    _PP[k] = None
            if _PP[k]:
                out.append(_PP[k])
    return out


def choose_pseudos(els, soc, chosen=None):
    """{element: header}, and the list of elements without a usable file. With spin-orbit coupling fully relativistic files are needed.

    All elements come from the first folder that has them all, since files of one set are made to be used together. When there is no such
    folder, each element takes the first file found."""
    allp = pseudos()
    out, missing = {}, []
    usable = [p for p in allp if p['so'] or not soc]
    for d in dict.fromkeys(os.path.dirname(p['path']) for p in usable):
        if {p['element'] for p in usable if os.path.dirname(p['path']) == d} >= set(els):
            allp.sort(key=lambda p, d=d: os.path.dirname(p['path']) != d)
            break
    for e in els:
        c = [p for p in allp if p['element'] == e]
        if chosen and chosen.get(e):
            c = [p for p in c if p['path'] == chosen[e] or p['file'] == chosen[e]]
        if soc:
            c = [p for p in c if p['so']]
        else:
            # Prefer scalar-relativistic files; Quantum ESPRESSO averages fully relativistic ones
            c = sorted(c, key=lambda p: p['so'])
        if c:
            out[e] = c[0]
        else:
            missing.append(e)
    return out, missing


def orbitals(path):
    """Names such as '3D' of the states of the free atom in a UPF 2 file."""
    with open(path, encoding='utf-8', errors='replace') as f:
        return {
            x.strip().upper()
            for x in re.findall(r'<PP_CHI\.\d+\s[^>]*?label\s*=\s*"([^"]*)"', f.read(), re.S)
        }


def hubbard(p, els, pp):
    """{element: (shell such as '3d', U in eV)} for the elements els of a run with the parameters p and the files pp, for programs that take the shell
    from the file."""
    if not M.functional_of(p).get('needs_U'):
        return {}
    out = {}
    for e, U in (p.get('U') or {}).items():
        if e in els and float(U):
            shell = f'{M.HUBBARD_N[e]}{M.HUBBARD_L[e]}'
            known = orbitals(pp[e]['path']) if e in pp else ()
            if known and shell.upper() not in known:
                raise ValueError(
                    f'The pseudopotential {pp[e]["file"]} has no {shell} orbital of {e}, which its Hubbard U needs. '
                    'Choose another file under Pseudopotentials, or use GPAW.'
                )
            out[e] = shell, float(U)
    return out


def free_atom(path):
    """Valence density n(r) of the free atom in a UPF file, in atomic units: (r, n)."""
    text = read_text(path)
    r, n = (
        np.array(re.search(rf'<{tag}(?:\s[^>]*)?>([^<]*)</{tag}>', text, re.S)[1].split(), float)
        for tag in ('PP_R', 'PP_RHOATOM')
    )
    k = min(len(r), len(n))
    r, n = r[:k], n[:k]
    use = r > 1e-3
    return r[use], n[use] / (4 * np.pi * r[use] ** 2)
