"""What finished runs found out about one material, as a table: property, value, method, and the measured value where the library has one.

Only runs on the same crystal count: the same smallest cell in composition, number of atoms and space group. A strained cell, a single layer,
a surface or a doped crystal made from the material is another crystal; such runs are listed, but their numbers stay out of the table."""

import functools
import itertools
import os

from . import analysis, config, items, library, magnetic_order, result_sections, runner, stability
from . import methods as M
from . import structures as S
from .files import read_json

# (group, ((property, ((section, label), ...)), ...)) in reading order. A label that is missing takes the name of the property.
ROWS = (
    (
        'Crystal',
        (
            *((f'Lattice constant {x}', (('relax',), ('eos',))) for x in 'abc'),
            ('Formation energy', (('stability',),)),
            ('Is it stable?', (('stability',),)),
        ),
    ),
    (
        'Electrons',
        (
            ('Band gap', (('gap',),)),
            ('Smallest direct gap', (('gap',),)),
            ('Topological class', (('topology', 'Class'),)),
            ('States at the Fermi level', (('fermi',),)),
            ('Speed of the electrons', (('fermi',),)),
        ),
    ),
    (
        'Light',
        (
            ('Dielectric constant (electronic)', (('optics',), ('dfpt', 'Electronic dielectric constant'))),
            ('Static dielectric constant', (('dfpt',),)),
            ('Refractive index', (('optics',),)),
            ('First bright excitation', (('excitations',),)),
            ('Highest loss peak', (('optics',),)),
            ('Plasmon energy', (('plasmon',),)),
        ),
    ),
    (
        'Stiffness',
        (
            ('Bulk modulus', (('elastic',), ('eos',))),
            ('Shear modulus', (('elastic',),)),
            ("Young's modulus", (('elastic',),)),
            ("Poisson's ratio", (('elastic',),)),
            ('Area modulus', (('elastic',), ('eos',))),
        ),
    ),
    (
        'Vibrations and heat',
        (
            ('Dynamically stable', (('phonons',),)),
            ('Highest frequency', (('phonons',),)),
            ('Heat capacity at 300 K', (('heat',), ('phonons',))),
            ('Thermal expansion at 300 K', (('heat',),)),
            ('Heat conduction at 300 K', (('conduct',),)),
        ),
    ),
    (
        'Magnetism and superconductivity',
        (
            ('Magnetic order', (('magnetic', 'Order'),)),
            ('Ordering temperature', (('magnetic',),)),
            ('Critical temperature', (('coupling',),)),
            ('Electron-phonon coupling', (('coupling',),)),
        ),
    ),
)
SIZE = 0.01  # a run whose volume differs from that of the library by more is marked
FINER = {'quick': 0, 'standard': 1, 'tight': 2}


@functools.lru_cache(4096)
def _identity(path, _stamp):
    """identity() of the crystal in a job file, remembered until the file changes."""
    return identity(S.from_dict(read_json(path)['structure']))


def identity(at):
    """(composition, number of atoms, space group) of the smallest cell, and its volume per atom."""
    cell = S.primitive(at)
    i = S.analyse(cell)
    return (i['formula'], len(cell), i['spacegroup']), cell.get_volume() / len(cell)


def runs_of(material):
    """The finished runs that started from a material: (folder, job, results), oldest first."""
    out = []
    for base in (config.EXAMPLES, config.JOBS):
        for i in os.listdir(base) if os.path.isdir(base) else ():
            d = os.path.join(base, i)
            j = read_json(os.path.join(d, 'job.json')) or {}
            own = library.ALIAS.get(j.get('material_id'), j.get('material_id'))
            if own == material and runner.state(d)['status'] == 'done':
                r = read_json(os.path.join(d, 'results.json')) or {}
                if r:
                    out.append((d, j, r))
    return sorted(out, key=lambda x: x[1].get('created', 0))


def _rank(job):
    """How much a method takes into account, then how new the run is: the order within a row of the table."""
    p = job['params']
    return (
        100 if job['goal'] == 'gw' else M.functional_of(p)['cost'],
        bool(p.get('spin')),
        bool(p.get('soc')),
        job.get('created', 0),
    )


def _method(job):
    """Runs that agree in this answer the same question; only the best of them is shown at once."""
    p = job['params']
    return (
        job['goal'] == 'gw',
        M.functional_of(p)['name'],
        bool(p.get('spin')),  # iron without its moments is another crystal
        bool(p.get('soc')),
        str(sorted((p.get('U') or {}).items())),
        job['engine'],
    )


def _has(r, extra):
    """The curves of a run, by the names of static/js/compare.js."""
    phonons = extra.get('phonons') or {}
    return [
        name
        for name, there in (
            ('Bands', r.get('bands') or r.get('bands_soc')),
            ('Density of states', r.get('dos')),
            ('Loss function', extra.get('optics')),
            ('Absorption', extra.get('optics')),
            ('Vibrations', phonons.get('freq_meV')),
            ('Density of vibrations', phonons.get('dos')),
        )
        if there
    ]


def measured(rec, at):
    """{property: item} of what the library knows from measurements. Only the lattice constants of its curated crystals come from there."""
    out = {}
    if rec.get('gap_exp') is not None:
        g = rec['gap_exp']
        out['Band gap'] = items.item(
            'Band gap',
            g or 'none (metal or semimetal)',
            'eV' if g else '',
            (rec.get('gap_type') or '') if g else '',
        )
    if rec.get('source') == 'curated':
        for name, x in analysis.usual_constants(at):
            out[f'Lattice constant {name}'] = items.item('', x, 'A')
        h = stability.measured(S.to_dict(at))
        if h is not None:
            out['Formation energy'] = items.item('', h, 'eV/atom')
    if rec.get('magnet'):
        text = magnetic_order.measured({'material_id': rec['id']})
        if text:
            out['Magnetic order'] = items.item('', text)
    return out


def _entries(found, name, places):
    """(run, direction or '', item) for every item of the result pages that belongs in the row `name` of the data sheet."""
    for job, sections in found:
        for s, place in itertools.product(sections, places):
            kind, label = (*place, name)[:2]
            if s['id'].split('-')[0] == kind:
                along = s['title'].partition(' along ')[2]
                yield from (
                    (job, along, i) for i in s['items'] if i['label'] == label and i['value'] is not None
                )


def _values(entries):
    """What each method found, the most elaborate method first, and of the runs with the same one the finest."""
    by = {}
    for job, along, item in entries:
        by.setdefault((*_method(job), along), []).append((job, along, item))
    values = []
    for same in by.values():
        job, along, item = max(
            same, key=lambda x: (FINER.get(x[0]['params'].get('quality'), 1), x[0].get('created', 0))
        )
        note = f'along {along}' if along else ''
        about = {'note': note, 'run': job['id'], 'more': len(same) - 1}
        values.append((_rank(job), {k: item.get(k) for k in ('value', 'unit', 'error')} | about))
    return [v for _, v in sorted(values, key=lambda x: x[0], reverse=True)]


def table(found, known):
    """found: [(job, sections)], known: from measured() -> [{'title', 'rows': [{'name', 'values', 'measured'}]}].
    values: [{'value', 'unit', 'note', 'error', 'run', 'more'}], one per method, the most elaborate first; more: that many other values
    of the same method, from other runs."""
    out = []
    for title, rows in ROWS:
        found_here = {name: _values(_entries(found, name, places)) for name, places in rows}
        L = [
            {'name': name, 'values': values, 'measured': known.get(name)}
            for name, values in found_here.items()
            if values or name in known
        ]
        if L:
            out.append({'title': title, 'rows': L})
    return out


def sheet(material):
    """{'groups': see table(), 'runs': {id: run on this crystal}, 'others': [run on a crystal made from it]}."""
    rec = library.get(material)
    at = S.from_dict(rec)
    mine, volume = identity(at)
    found, runs, others = [], {}, []
    for d, j, r in runs_of(rec['id']):
        path = os.path.join(d, 'job.json')
        own, v = _identity(path, os.path.getmtime(path))
        one = {
            k: j.get(k) for k in ('id', 'name', 'goal', 'engine', 'formula', 'params', 'created', 'imported')
        }
        if own != mine:
            others.append(one)
            continue
        a = result_sections.sections(j, r, d)
        size = v / volume - 1
        runs[j['id']] = one | {'has': _has(r, a['extra']), 'volume': 100 * size if abs(size) > SIZE else None}
        found.append((j, a['sections']))
    return {'groups': table(found, measured(rec, at)), 'runs': runs, 'others': others[::-1]}
