"""The readable output of a finished run: titled sections of numbers with units and notes. The interface draws the charts from the same results.

`sections` asks one function after the other, in the order of the page. Each gets a `Run` and returns its sections, a list of
{id, title, items, note}; what the charts and the later checks need goes to `run.extra`. What belongs to one topic, such as transport or
excitons, lives in the module of that topic."""

import math
import os

import numpy as np

from . import (
    adsorption,
    advisor,
    barrier,
    berry,
    conduct,
    dot_levels,
    dynamics,
    edges,
    facets,
    fermi_surface,
    heat,
    magnetic_order,
    manybody,
    migdal,
    own_calculations,
    own_hamiltonians,
    plasmons,
    response,
    ribbons,
    squeeze,
    stability,
    stm,
    superconductivity,
    transport,
    valleys,
)
from . import analysis as A
from . import methods as M
from . import structures as S
from .items import item, part, point, section, small

# Goals whose page starts with the gap
WITH_GAP = ('scf', 'bands', 'dos', 'relax', 'optics', 'tddft', 'plasmon', *M.WANNIER, 'gw')


class Run:
    """What the sections are made of. gap: the one to quote. extra: what the functions below find out, for the charts and for each other."""

    def __init__(self, job, r, folder):
        self.job, self.r, self.folder = job, r, folder
        self.goal, self.p = job['goal'], job['params']
        self.options = self.p.get('options') or {}
        self.at = S.from_dict(job['structure'])
        self.f = M.functional_of(self.p)
        self.gap = A.best_gap(r)
        self.extra = {}


# ---------------------------------------------------------------- the electrons


def _gap(run):
    r, gap = run.r, run.gap
    if not gap or gap.get('gap') is None or run.goal not in WITH_GAP:
        return []
    items = _no_gap(run) if gap.get('metal') else _band_edges(run)
    without = r.get('gap_path_scalar') or r.get('gap_scalar')
    if without and without.get('gap') is not None and run.p.get('soc'):
        items.append(
            item(
                'Change from spin-orbit coupling',
                gap['gap'] - without['gap'],
                'eV',
                f'Without it: {without["gap"]:.3f} eV',
            )
        )
    if r.get('discontinuity_eV'):
        items.append(item('Potential jump added', r['discontinuity_eV'], 'eV', 'Part of the GLLB-SC gap'))
    out = [section('gap', 'Band gap', items)]
    reach = None if gap.get('metal') else dark_matter(gap['gap'])
    if reach:
        name = run.f['name']
        note = (
            'Uses the GW gap.'
            if r.get('gw')
            else f'Uses the {name} gap as computed. {name} gaps: {run.f["gap"]}.'
        )
        out.append(section('dm', 'As a dark-matter target', reach, note))
    return out


def _no_gap(run):
    alone = advisor.character(run.at)[0] == 'molecule'
    overlap = -run.gap['gap']
    return [
        item(
            'Band gap',
            'none (the highest level is partly filled)' if alone else 'none (metal or overlapping bands)',
            '',
            f'Overlap {overlap:.3f} eV' if overlap > 1e-3 else '',
            'gap',
        )
    ]


def _band_edges(run):
    gap = run.gap
    if gap is run.r.get('gap_path'):
        where = ', along the path'
    elif gap.get('whole_zone'):
        where = ', the smallest in the whole zone'
    else:
        where = ', on the k-point grid; the true band edges may lie between grid points'
    kind = 'Direct' if gap.get('direct') else 'Indirect'
    out = [item('Band gap', gap['gap'], 'eV', kind + where, 'gap')]
    if not gap.get('direct') and gap.get('direct_gap') is not None:
        out.append(
            item('Smallest direct gap', gap['direct_gap'], 'eV', 'What light sees first', 'direct_gap')
        )
    return [
        *out,
        item('Valence band maximum at k', point(gap['k_vbm']), '', 'Fractions of the reciprocal vectors'),
        item('Conduction band minimum at k', point(gap['k_cbm'])),
    ]


def dark_matter(gap):
    """What follows for the detection of dark matter from the size of the gap alone (eV)."""
    if not gap or gap <= 0:
        return None
    # Of the fastest particles of the halo: 544 km/s to escape, 232 of the Sun, as in src/dmtargets/constants.py
    v = 776 / 299792.458
    return [
        item(
            'Lightest dark matter that can scatter an electron across the gap',
            2 * gap / v**2 / 1000,
            'keV',
            'All kinetic energy of the fastest halo particle: 2 Eg / v^2 with v = 776 km/s',
        ),
        item('Lightest dark matter that can be absorbed', gap, 'eV', 'Mass equal to the gap'),
        item(
            'Suggested operating temperature',
            gap / (125 * 8.617333e-5),
            'K',
            'Eg / (125 k): thermal carriers across the gap are then negligible. A rule of thumb',
        ),
    ]


def _masses(run):
    r, extra = run.r, run.extra
    if r.get('mass_stencil'):
        extra['masses'] = A.masses(r['mass_stencil'])
    elif r.get('bands') or r.get('bands_soc'):
        b = r.get('bands_soc') or r['bands']
        kpts = (r.get('bands') or b).get('kpts')
        extra['path_masses'] = A.path_masses({**b, 'kpts': kpts} if r.get('bands_soc') else b, run.gap or {})
    return []


def _energy(run):
    r, natoms = run.r, len(run.at)
    if r.get('energy_eV') is None or run.f.get('no_energy'):
        return []
    items = [
        item(
            'Total energy',
            r['energy_eV'],
            'eV',
            'Only differences between runs with the same settings and engine have meaning',
        ),
        item('Per atom', r['energy_eV'] / ((r.get('md') or {}).get('atoms') or natoms), 'eV/atom'),
    ]
    if r.get('forces'):
        most = np.linalg.norm(np.array(r['forces']), axis=1).max()
        items.append(item('Largest force', most, 'eV/A', 'Near zero when the atoms are at rest'))
    return [section('energy', 'Energy and forces', items)]


def _moments(run):
    r = run.r
    if r.get('total_moment') is None or r.get('magnetic'):
        return []
    symbols, whose = run.at.get_chemical_symbols(), 'Inside the atomic sphere'
    if run.job['engine'] == 'builtin':
        whose = 'Its share of the electrons (Hirshfeld)'
    each = [
        item(f'{symbols[i]} {i + 1}', m, 'muB', whose)
        for i, m in enumerate(r.get('magnetic_moments') or [])
        if abs(m) > 0.02
    ]
    total = item('Total moment', r['total_moment'], 'muB', 'Bohr magnetons in the whole cell')
    return [section('magnetism', 'Magnetism', [total, *each[:24]])]


# ---------------------------------------------------------------- the atoms


def _relaxation(run):
    r, x = run.r, run.r.get('relax') or {}
    if not x.get('frames'):
        return []
    c = A.relaxation(x)
    start, end = x['frames'][0], x['frames'][-1]
    items = []
    if x.get('cell'):
        items += [
            item(f'Lattice constant {n}', v, 'A', 'Of the usual cell of this crystal') for n, v in c['usual']
        ]
        items.append(item(f'{c["size"].capitalize()} change', round(c['volume'], 2), '%', 'From the start'))
    elif c['moved'] is not None:
        items.append(item('Largest atom movement', small(c['moved']), 'A'))
    items += [
        item('Energy gained', (start['e'] - end['e']) * 1000 / len(run.at), 'meV/atom'),
        item(
            'Largest force now',
            small(end.get('fmax')),
            'eV/A',
            f'Target {x["target"]:.2g} eV/A' if x.get('target') else '',
        ),
        item('Steps', len(x['frames'])),
    ]
    if x.get('cell'):
        items += [
            item(f'Lattice vector {n}', q, 'A', f'{100 * (q / p - 1):+.2f} % from the start')
            for n, p, q in zip('abc', c['before'], c['after'])
        ]
        if c['moved'] is not None:
            items.append(item('Largest atom movement', small(c['moved']), 'A', 'Relative to the cell'))
    if r.get('basis_stress_GPa'):
        items.append(_added_pressure(run.job['engine'], [-s for s in r['basis_stress_GPa'][:3]]))
    return [section('relax', 'Relaxation', items)]


def _added_pressure(engine, push):
    """The pressure (GPa along x, y and z) that makes up for the fixed number of plane waves."""
    source = (
        'the waves just beyond the cutoff'
        if engine == 'builtin'
        else 'one calculation with a much higher cutoff'
    )
    each = f': {push[0]:.1f}, {push[1]:.1f} and {push[2]:.1f} GPa along x, y and z.'
    return item(
        'Pressure added for the cutoff',
        round(sum(push) / 3, 2),
        'GPa',
        'A larger cell holds more plane waves; the stress of the program leaves that out. Taken from '
        + source
        + (each if max(push) - min(push) > 0.1 else '.'),
    )


def _equation_of_state(run):
    e = run.r.get('eos') or {}
    if not e.get('V0'):
        return []
    x = run.extra['eos'] = A.equation_of_state(e, run.at)
    note = f'Of the usual cell. {100 * (e["scale"] - 1):+.2f} % from the starting structure'
    items = [item(f'Lattice constant {n}', v, 'A', '' if i else note) for i, (n, v) in enumerate(x['usual'])]
    height = S.layer_height(run.at)
    if height:
        # B counts volumes, which here are mostly empty: area = volume^(2/3) in this scan
        items.append(
            item(
                'Area modulus',
                9 / 4 * e['B_GPa'] * height * e['scale'] / 10,
                'N/m',
                'Resistance of the layer against being stretched in both directions',
            )
        )
    else:
        items += [
            item('Bulk modulus', e['B_GPa'], 'GPa', 'Resistance against compression'),
            item('Volume', e['V0'] / e['natoms'], 'A^3/atom'),
            item(
                'Pressure derivative of the bulk modulus',
                round(x['B1'], 2),
                '',
                'Between 3 and 6 for most crystals',
            ),
        ]
    items.append(item('Points off the fitted curve', small(x['miss']), 'meV/atom', 'Typical distance'))
    m = e.get('moments')
    if m and max(m) - min(m) > 0.02 * max(m):
        note = 'From the smallest to the largest volume. Where it changes fast, the curve has a bend, and the numbers above depend on the range of volumes'
        items.append(item('Moments of all atoms', f'{m[0]:.2f} to {m[-1]:.2f}', 'muB', note))
    return [section('eos', 'Equation of state', items)]


def _convergence(run):
    if run.r.get('converge'):
        run.extra['recommend'] = A.recommend(run.r['converge'])
    return []


def _stiffness(run):
    if not run.r.get('elastic_raw'):
        return []
    E = run.extra['elastic'] = A.elastic(run.r['elastic_raw'], run.at)
    if not E:
        return []
    items = [
        item('Mechanically stable', 'yes' if E['stable'] else 'no: at least one strain lowers the energy')
    ]
    if E.get('young'):
        items += _of_layer(E)
    if E.get('K'):
        items += [
            item('Bulk modulus', E['K'], 'GPa', f'Voigt {E["KV"]:.1f}, Reuss {E["KR"]:.1f}'),
            item('Shear modulus', E['G'], 'GPa', f'Voigt {E["GV"]:.1f}, Reuss {E["GR"]:.1f}'),
            item("Young's modulus", E['E'], 'GPa', 'Average over all directions'),
            item("Poisson's ratio", E['nu']),
            item('Bulk / shear (Pugh)', E['pugh'], '', 'Above about 1.75 materials tend to be ductile'),
            item('Elastic anisotropy', E['AU'], '', '0 = same in every direction'),
            item('Sound speed, longitudinal', E['vl'], 'm/s'),
            item('Sound speed, transverse', E['vt'], 'm/s'),
            item('Debye temperature', E['debye_K'], 'K', 'From the average sound speed'),
        ]
    return [section('elastic', 'Elastic properties', items)]


def _of_layer(E):
    """What layer_elastic() found."""
    a, b = E['young']
    alike = abs(a - b) < 0.01 * max(a, b)
    sides = [('', a, E['nu'][0])] if alike else [(' along x', a, E['nu'][0]), (' along y', b, E['nu'][1])]
    out = [item('Area modulus', E['area'], 'N/m', 'Resistance against being stretched in both directions')]
    for name, y, nu in sides:
        out += [
            item(
                "Young's modulus" + name, y, 'N/m', 'Force on each length of edge, for each part of stretch'
            ),
            item("Poisson's ratio" + name, nu, '', 'How much narrower the layer gets when it is pulled'),
        ]
    out.append(item('Shear modulus', E['shear'], 'N/m'))
    for name, v in E['directions'].items():
        out.append(
            item(f'Sound speeds along {name}', ' / '.join(f'{x:.0f}' for x in v), 'm/s', 'Within the plane')
        )
    return out


def _vibrations(run):
    r = run.r
    if not r.get('phonons_ready') or not os.path.exists(os.path.join(run.folder, 'phonopy.yaml')):
        return []
    try:
        P = run.extra['phonons'] = A.phonons(run.folder)
    except ImportError:
        note = 'The forces are ready. Install phonopy in the Python that runs Studio to see the phonons.'
        return [section('phonons', 'Vibrations', [], note)]
    learned = r.get('phonons_from') == 'learned'
    return [
        section(
            'phonons',
            'Vibrations' + (', estimated' if learned else ''),
            _of_vibrations(P),
            'From the learned forces of this run, not from DFT directly. Frequencies are good to a few percent; the goal "Phonons" confirms them.'
            if learned
            else None,
        )
    ]


def _of_vibrations(P):
    n, heat_, warm = P['natoms'], P['thermal'], 300
    i = int(np.argmin(np.abs(np.array(heat_['T']) - warm)))
    e, D = np.array(P['dos']['e_meV']), np.array(P['dos']['dos'])
    e, D = e[e > 0], D[e > 0]
    out = [
        item(
            'Dynamically stable',
            'yes' if P['stable'] else f'no: imaginary modes down to {P["min_meV"]:.1f} meV',
        ),
        item('Highest frequency', P['max_meV'], 'meV', f'{P["max_meV"] * 8.06554:.0f} cm^-1'),
        item('Zero-point energy', float(0.5 * np.trapezoid(e * D, e)) / n, 'meV/atom'),
        item('Heat capacity at 300 K', heat_['Cv'][i] / n, 'J/(K mol atoms)', 'Classical limit 24.94'),
        item('Entropy at 300 K', heat_['S'][i] / n, 'J/(K mol atoms)'),
    ]
    for j, a in enumerate('xyz'):
        out.append(item(f'Sound speeds along {a}', ' / '.join(f'{x:.0f}' for x in P['sound_m_s'][j]), 'm/s'))
    for element, u2 in (P.get('swing') or {}).items():
        out.append(
            item(
                f'B factor of {element} at 300 K',
                round(8 * math.pi**2 * u2[i], 3),
                'A^2',
                f'As diffraction measures it, zero-point motion included. The atoms swing by {math.sqrt(u2[i]):.3f} Å along each direction',
            )
        )
    return out


# ---------------------------------------------------------------- light


def _optics(run):
    o = response.optics_of(run.r)
    if not o:
        return []
    O = run.extra['optics'] = A.optics(o, run.at.get_volume(), run.r.get('nelectrons'))
    O['kernel'] = o.get('kernel')
    metal = (run.gap or {}).get('metal')
    out = [
        section(
            'optics-' + a,
            'Optical response' + (f' along {a}' if len(O['dirs']) > 1 else ''),
            _of_light(d, metal),
        )
        for a, d in O['dirs'].items()
    ]
    return out + part(run.extra, plasmons.sections, run.job, run.r, run.folder, o, run.extra)


def _of_light(d, metal):
    # the free electrons of a metal screen a steady field completely: a finite number would only tell the damping that was put in
    steady = [
        item('Dielectric constant (electronic)', d['eps_inf'], '', 'Atoms held still'),
        item('Refractive index', d['n0'], '', 'At low photon energy'),
    ]
    out = [
        *([] if metal else steady),
        item('Highest loss peak', d['plasmon_eV'], 'eV', 'Where energy loss is largest'),
        item('Reflectivity at low energy', d['R'][0] * 100, '%'),
        item(
            'Kramers-Kronig sum',
            d['kk'],
            '',
            f'Should be {d["kk_expected"]:.3f} (1 - 1/eps). A shortfall means the frequency range is too short',
        ),
    ]
    if d.get('f_sum_fraction') is not None:
        out.append(
            item(
                'f-sum rule',
                d['f_sum_fraction'] * 100,
                '%',
                'Share of all electrons in the calculation that respond below the highest frequency; 100 % at infinite range. Meta-GGAs and a scissor shift can exceed 100 %',
            )
        )
    return out


# ---------------------------------------------------------------- surfaces, junctions and defects


def _surface(run):
    r = run.r
    if run.goal != 'slab' or not r.get('profile') or not r.get('bulk'):
        return []
    s = run.extra['slab'] = A.slab(r, (run.job.get('extra') or {}).get('bulk_reference'))
    side = '' if s['even'] else '. Upper side of the slab, as all levels here'
    items = [item('Work function', s['work_function'], 'eV', 'Vacuum level minus Fermi level' + side)]
    if not s['even']:
        items.append(
            item('Work function of the lower side', s['below'], 'eV', 'The slab has two different sides')
        )
    if 'IP' in s:
        items = [
            item(
                'Ionisation potential',
                s['IP'],
                'eV',
                'Energy to lift an electron from the top of the valence band into vacuum',
            ),
            item('Electron affinity', s['EA'], 'eV', 'Uses the bulk gap of this functional'),
            item(
                'Gap of the slab itself',
                s['gap_slab'],
                'eV',
                f'Bulk {s["gap_bulk"]:.3f} eV. Thin slabs have wider gaps, and surface states can close them',
            ),
            *items,
        ]
    cost = s['price'] = facets.price(run.job, r)
    if cost is not None:
        when = 'after the atoms found their rest' if run.options.get('relax') else 'before the atoms move'
        items.append(
            item(
                'Surface energy',
                cost * facets.JOULE,
                'J/m^2',
                f'{1000 * cost:.0f} meV/Å². What it costs to cut the crystal open here, {when}'
                + ('' if s['even'] else '; mean of the two sides'),
            )
        )
    return [section('slab', 'Levels against vacuum', items)]


def _junction(run):
    r, x = run.r, run.job.get('extra') or {}
    if run.goal != 'interface' or not all(r.get(k) for k in ('profile', 'bulk_a', 'bulk_b')):
        return []
    s = run.extra['interface'] = A.interface(r, x['info'], (x.get('refA'), x.get('refB')))
    a, b = x['nameA'], x['nameB']
    items = [
        item(
            'Valence band offset',
            s['dEv'],
            'eV',
            f'Positive: the valence band of {b} lies higher, so holes collect in {b}',
            'dEv',
        )
    ]
    if 'dEc' in s:
        items += [
            item(
                'Conduction band offset',
                s['dEc'],
                'eV',
                f'Positive: the conduction band of {b} lies higher, so electrons collect in {a}. Uses the gaps of this functional',
                'dEc',
            ),
            item('Type', s['type']),
        ]
    items += [
        item('Potential step', s['dV'], 'eV', 'Electrostatic part'),
        item('Strain in ' + b, 100 * x['info']['strain'], '%'),
    ]
    return [section('interface', 'Band alignment', items)]


def _defect(run):
    r, volume = run.r, run.at.get_volume()
    if run.goal != 'defect' or not r.get('charges') or not r.get('host'):
        return []
    eps = run.options.get('eps_static')
    s = run.extra['defect'] = A.defect(
        r, float(eps) if eps else None, volume ** (1 / 3), _references(run.job)
    )
    items = [
        item(
            f'Level ({v["from"]:+d}/{v["to"]:+d})'.replace('+0', '0'),
            v['above_vbm'],
            'eV',
            _depth_of_level(v),
        )
        for v in s['levels']
    ]
    if s['formation']:
        items.append(
            item(
                'Formation energy, neutral',
                s['lines'].get('0'),
                'eV',
                'Atoms exchanged with their elemental crystals. In a compound the true value depends on growth conditions',
            )
        )
    items.append(item('Concentration in this cell', 1e24 / volume, 'cm^-3'))
    missing = 'No dielectric constant was given, so the image-charge correction is missing. Enter the static dielectric constant in the options.'
    return [section('defect', 'Defect levels', items, None if eps else missing)]


def _depth_of_level(v):
    """One line on where a transition level lies and what that means."""
    place = 'Above the valence band'
    if v['below_cbm'] is not None:
        place += f'; {v["below_cbm"]:.3f} eV below the conduction band'
    kind = {
        'electron': '. Shallow donor: the electron is spread over the whole cell',
        'hole': '. Shallow acceptor: the hole is spread over the whole cell',
    }
    return place + kind.get(v['shallow'], '. Deep level')


def _references(job):
    """Reference crystals of the added and removed atoms, or None when one is missing from the shelf."""
    x = job.get('extra') or {}
    R = x.get('references') or {}
    need = {e for e in (x.get('element'), x.get('removed')) if e}
    return R if need and need <= set(R) else None


# ---------------------------------------------------------------- single topics


def _topics(run):
    job, r, folder, extra = run.job, run.r, run.folder, run.extra
    out = []
    for topic in (
        stability,
        facets,
        stm,
        adsorption,
        manybody,
        magnetic_order,
        superconductivity,
        fermi_surface,
        migdal,
        transport,
        barrier,
        squeeze,
        own_calculations,
        ribbons,
        dot_levels,
        valleys,
    ):
        out += part(extra, topic.sections, job, r, extra)
    out += part(extra, heat.sections, job, r, folder, extra)
    out += part(extra, conduct.sections, job, r, extra)
    for topic in (response, dynamics, edges, berry):
        out += part(extra, topic.sections, job, r, folder, extra)
    return out


PARTS = (
    _gap,
    _masses,
    _energy,
    _moments,
    _relaxation,
    _equation_of_state,
    _convergence,
    _topics,
    _optics,
    _stiffness,
    _vibrations,
    _surface,
    _junction,
    _defect,
)


def sections(job, r, folder):
    """{sections: [{id, title, items, ...}], extra: what the charts need} of one run."""
    if job['goal'] == own_hamiltonians.GOAL:
        return own_hamiltonians.page(job, r, folder)
    run = Run(job, r, folder)
    return {'sections': [s for f in PARTS for s in f(run)], 'extra': run.extra}
