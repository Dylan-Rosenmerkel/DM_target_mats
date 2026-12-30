"""Online crystal databases through OPTIMADE, the common search language of the materials databases (Evans et al., Digital Discovery 3, 1509 (2024)).

One client therefore reaches all of them. Studio contacts only the addresses below, only when you press Search, and sends only the formula or
elements you typed. No key is needed."""

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from ase import Atoms

from . import structures as S

DATABASES = [  # base addresses as listed by the OPTIMADE consortium (packages optimade 1.5 and pymatgen)
    {
        'id': 'mp',
        'name': 'Materials Project',
        'url': 'https://optimade.materialsproject.org',
        'kind': 'computed',
        'note': 'About 150 000 inorganic crystals relaxed with PBE or r2SCAN, with stability.',
        'page': 'https://materialsproject.org/materials/{id}',
    },
    {
        'id': 'cod',
        'name': 'Crystallography Open Database',
        'url': 'https://www.crystallography.net/cod/optimade',
        'kind': 'measured',
        'note': 'More than 500 000 measured structures, including organic crystals and MOFs. The best source for real materials.',
        'page': 'https://www.crystallography.net/cod/{id}.html',
    },
    {
        'id': 'oqmd',
        'name': 'OQMD',
        'url': 'https://oqmd.org/optimade',
        'kind': 'computed',
        'note': 'Over a million PBE structures, many of them hypothetical.',
        'page': 'https://oqmd.org/materials/entry/{id}',
    },
    {
        'id': 'jarvis',
        'name': 'JARVIS-DFT (NIST)',
        'url': 'https://jarvis.nist.gov/optimade/jarvisdft',
        'kind': 'computed',
        'note': 'OptB88-vdW relaxations and TB09 gaps. Strong on layered materials.',
        'page': '',
    },
    {
        'id': 'gnome',
        'name': 'GNoME',
        'url': 'https://optimade-gnome.odbx.science',
        'kind': 'computed',
        'note': 'Crystals predicted to be stable by machine learning, checked with DFT.',
        'page': '',
    },
    {
        'id': 'mc3d',
        'name': 'Materials Cloud 3D',
        'url': 'https://aiida.materialscloud.org/mc3d/optimade',
        'kind': 'computed',
        'note': 'Experimentally known crystals relaxed with Quantum ESPRESSO.',
        'page': '',
    },
    {
        'id': 'mc2d',
        'name': 'Materials Cloud 2D',
        'url': 'https://aiida.materialscloud.org/mc2d/optimade',
        'kind': 'computed',
        'note': 'Exfoliable monolayers.',
        'page': '',
    },
    {
        'id': 'cofs',
        'name': 'CURATED COFs',
        'url': 'https://aiida.materialscloud.org/curated-cofs/optimade',
        'kind': 'measured',
        'note': 'Covalent organic frameworks, cleaned for simulation.',
        'page': '',
    },
    {
        'id': 'pmofs',
        'name': 'Pyrene MOFs',
        'url': 'https://aiida.materialscloud.org/pyrene-mofs/optimade',
        'kind': 'measured',
        'note': 'Metal-organic frameworks with pyrene linkers.',
        'page': '',
    },
    {
        'id': 'twod',
        'name': '2DMatpedia',
        'url': 'http://optimade.2dmatpedia.org',
        'kind': 'computed',
        'note': 'Monolayers and layered crystals. This server has no encrypted address.',
        'page': '',
    },
    {
        'id': 'odbx',
        'name': 'odbx',
        'url': 'https://optimade.odbx.science',
        'kind': 'computed',
        'note': 'Structure-prediction results.',
        'page': '',
    },
    {
        'id': 'tcod',
        'name': 'Theoretical COD',
        'url': 'https://www.crystallography.net/tcod/optimade',
        'kind': 'computed',
        'note': 'Computed structures deposited with papers.',
        'page': '',
    },
    {
        'id': 'omdb',
        'name': 'Open Materials Database',
        'url': 'https://optimade.openmaterialsdb.se',
        'kind': 'computed',
        'note': 'High-throughput results of the httk project, Linköping.',
        'page': '',
    },
    {
        'id': 'aflow',
        'name': 'AFLOW',
        'url': 'https://aflow.org/API/optimade',
        'kind': 'computed',
        'note': 'Millions of PBE entries.',
        'page': '',
    },
]
GAPS = (
    '_mp_band_gap',
    '_oqmd_band_gap',
    '_jarvis_optb88vdw_bandgap',
    '_jarvis_mbj_bandgap',
    '_gnome_bandgap',
    '_twodmatpedia_band_gap',
)
FIELDS = 'id,chemical_formula_reduced,nsites,lattice_vectors,cartesian_site_positions,species,species_at_sites,structure_features'
EL = re.compile(r'[A-Z][a-z]?')


def query(text, max_atoms=60):
    """What was typed -> an OPTIMADE filter. 'GaAs' or 'Sr Sn As' or 'Sr-Sn-As' or an existing filter containing HAS or =."""
    t = text.strip()
    if not t or len(t) > 300:
        raise ValueError('type a formula such as SrSn2As2, or elements separated by spaces')
    if re.search(r'\bHAS\b|=', t):
        return t
    from ase.data import atomic_numbers

    cap = f' AND nsites<={int(max_atoms)}' if max_atoms else ''
    if re.search(r'[\s,-]', t):
        e = [x for x in re.split(r'[\s,-]+', t) if x]
        if not all(x in atomic_numbers for x in e):
            raise ValueError('unknown element in ' + t)
        return 'elements HAS ALL ' + ','.join(f'"{x}"' for x in e) + f' AND nelements={len(e)}' + cap
    p = re.findall(r'([A-Z][a-z]?)(\d*)', t)
    if ''.join(a + b for a, b in p) != t or not all(a in atomic_numbers for a, _ in p):
        raise ValueError(f'{t} is not a chemical formula')
    n = {}
    for a, b in p:
        n[a] = n.get(a, 0) + int(b or 1)
    g = int(np.gcd.reduce(list(n.values())))
    return (
        'chemical_formula_reduced="'
        + ''.join(a + (str(n[a] // g) if n[a] // g > 1 else '') for a in sorted(n))
        + '"'
        + cap
    )


def _get(url, timeout=25):
    q = urllib.request.Request(
        url, headers={'Accept': 'application/vnd.api+json, application/json', 'User-Agent': 'dft-studio'}
    )
    with urllib.request.urlopen(q, timeout=timeout) as r:
        return json.loads(r.read(30_000_000))


def parse(d, db):
    """One OPTIMADE entry -> a library record, or a reason why it cannot be used."""
    a = d.get('attributes') or {}
    f = a.get('chemical_formula_reduced') or '?'
    o = {
        'id': f'{db["id"]}:{d.get("id")}',
        'name': f,
        'formula': f,
        'source': db['name'],
        'link': db['page'].format(id=d.get('id')) if db['page'] else '',
        'natoms': a.get('nsites'),
        'kind': db['kind'],
    }
    for g in GAPS:
        if isinstance(a.get(g), (int, float)):
            o['gap_calc'] = a[g]
            break
    try:
        if 'disorder' in (a.get('structure_features') or []):
            return dict(
                o,
                problem='Partly occupied sites: DFT needs an ordered model. Build one from an ordered relative with the alloy tool.',
            )
        sp = {}
        for s in a.get('species') or []:
            c = [
                (x, y)
                for x, y in zip(s['chemical_symbols'], s.get('concentration') or [1.0])
                if x not in ('vacancy', 'X')
            ]
            if len(s['chemical_symbols']) > 1 or not c or abs(c[0][1] - 1) > 1e-3:
                return dict(
                    o,
                    problem='Partly occupied sites: DFT needs an ordered model. Build one from an ordered relative with the alloy tool.',
                )
            sp[s['name']] = c[0][0]
        X, C = np.array(a['cartesian_site_positions'], float), np.array(a['lattice_vectors'], float)
        if (
            X.shape != (len(a['species_at_sites']), 3)
            or C.shape != (3, 3)
            or not np.isfinite(X).all()
            or not np.isfinite(C).all()
        ):
            raise ValueError
        at = Atoms([sp.get(s, s) for s in a['species_at_sites']], positions=X, cell=C, pbc=True)
        S._check_cell(at.cell[:])
        at.wrap(eps=1e-7)
        o.update(S.to_dict(at))
        return o
    except (KeyError, TypeError, ValueError, IndexError, S.StructureError):
        return dict(o, problem='This entry has no complete three-dimensional structure.')


def one(db, flt, n=12, base=None):
    u = (
        (base or db['url']).rstrip('/')
        + '/v1/structures?'
        + urllib.parse.urlencode(
            {
                'filter': flt,
                'page_limit': n,
                'response_format': 'json',
                'response_fields': FIELDS
                + ''.join(
                    ',' + g
                    for g in GAPS
                    if g.startswith(
                        '_' + {'gnome': 'gnome', 'twod': 'twodmatpedia'}.get(db['id'], db['id']) + '_'
                    )
                ),
            }
        )
    )
    r = {'id': db['id'], 'name': db['name'], 'items': []}
    try:
        d = _get(u)
        r['items'] = [parse(x, db) for x in (d.get('data') or [])[:n]]
        m = d.get('meta') or {}
        r['total'] = m.get('data_returned')
    except urllib.error.HTTPError as e:
        r['error'] = (
            f'The server answered {e.code}. It may not support this kind of question.'
            if e.code != 403
            else 'Access refused (403): either by the database or by a network filter on this computer.'
        )
    except (urllib.error.URLError, TimeoutError, OSError) as e:
        r['error'] = f'No connection ({getattr(e, "reason", e)}).'
    except (ValueError, AttributeError) as e:
        r['error'] = f'The answer could not be read ({e}).'
    return r


def search(text, ids=None, n=12, max_atoms=60):
    """Ask several databases at once. -> {filter, results: [{id, name, items, total, error}]}"""
    f = query(text, max_atoms)
    D = [d for d in DATABASES if not ids or d['id'] in ids]
    with ThreadPoolExecutor(len(D) or 1) as ex:
        return {'filter': f, 'results': list(ex.map(lambda d: one(d, f, n), D))}
