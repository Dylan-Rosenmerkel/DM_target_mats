"""Everything a run produced as tables for a spreadsheet: {name: text with commas between the values}."""

import numpy as np

from . import (
    adsorption,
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
    stability,
    stm,
    superconductivity,
    transport,
)


def row(*values):
    return ','.join(
        '' if x is None else f'{x:.8g}' if isinstance(x, (float, np.floating)) else str(x) for x in values
    )


def table(head, rows):
    return '\n'.join([row(*head), *(row(*v) for v in rows)])


def _bands(T, r):
    for k in ('bands', 'bands_soc', 'bands_dft'):
        b = r.get(k)
        if not b:
            continue
        kpts = b.get('kpts') or (r.get('bands') or {}).get('kpts') or [[None] * 3] * len(b['x'])
        for s, e in enumerate(b['e']):
            head = ['distance_per_A', 'k1', 'k2', 'k3', *(f'band{i + 1}_eV' for i in range(len(e[0])))]
            name = k + (f'_spin{s + 1}' if len(b['e']) > 1 else '')
            T[name] = table(head, ([x, *q, *v] for x, q, v in zip(b['x'], kpts, e)))


def _density_of_states(T, r):
    d = r.get('dos')
    if d:
        n, P = len(d['total']), d['parts']
        total = [f'total{i + 1}' for i in range(n)] if n > 1 else ['total']
        head = ['energy_from_band_top_or_fermi_eV', *total, *P]
        T['dos'] = table(head, zip(d['e'], *d['total'], *P.values()))


def _optics(T, extra):
    o = extra.get('optics') or {}
    head = 'energy_eV eps1 eps2 loss_function n k reflectivity absorption_per_cm'.split()
    for a, d in o.get('dirs', {}).items():
        columns = (d[k] for k in ('eps1', 'eps2', 'elf', 'n', 'k', 'R', 'alpha_cm'))
        T['optics_' + a] = table(head, zip(o['w'], *columns))


def _vibrations(T, extra):
    x = extra.get('phonons')
    if x:
        modes = [f'mode{i + 1}_meV' for i in range(len(x['freq_meV'][0]))]
        T['phonon_bands'] = table(
            ['distance_per_A', *modes], ([a, *b] for a, b in zip(x['x'], x['freq_meV']))
        )
        T['phonon_dos'] = table(['energy_meV', 'states_per_meV'], zip(x['dos']['e_meV'], x['dos']['dos']))
        t = x['thermal']
        head = ['T_K', 'Cv_J_per_K_mol_cell', 'S_J_per_K_mol_cell', 'F_kJ_per_mol_cell']
        T['thermal'] = table(head, zip(t['T'], t['Cv'], t['S'], t['F']))


def _atoms(T, r, extra):
    """Stiffness, equation of state and relaxation."""
    E = extra.get('elastic') or {}
    if E.get('C'):
        layer = E.get('layer')
        head = 'xx yy xy' if layer else 'xx yy zz yz xz xy'
        T['elastic_N_per_m' if layer else 'elastic_GPa'] = table(head.split(), E['C'])
    if r.get('eos'):
        T['eos'] = table(['volume_A3', 'energy_eV'], zip(r['eos']['V'], r['eos']['E']))
    if r.get('relax'):
        T['relaxation'] = table(
            ['step', 'energy_eV', 'largest_force_eV_per_A', 'pressure_GPa'],
            (
                [i, f['e'], f.get('fmax'), f.get('pressure_GPa')]
                for i, f in enumerate(r['relax']['frames'], 1)
            ),
        )


def _potential(T, r, extra):
    p = r.get('profile')
    if p:
        average = (extra.get('interface') or extra.get('slab') or {}).get('macro') or [None] * len(p['z'])
        T['potential'] = table(
            ['z_A', 'planar_average_eV', 'macroscopic_average_eV'], zip(p['z'], p['v'], average)
        )


def _defect(T, extra):
    d = extra.get('defect')
    if d:
        T['defect_energies'] = table(
            ['fermi_level_eV', *(f'charge_{c}_eV' for c in d['lines'])],
            (
                [x, *(e + int(c) * x for c, e in d['lines'].items())]
                for x in np.linspace(0, d['gap'] or 1.0, 41)
            ),
        )


def _convergence(T, r):
    for k in ('ecut', 'kpts'):
        points = (r.get('converge') or {}).get(k)
        if points:
            T['convergence_' + k] = table(
                [k, 'energy_eV_per_atom', 'gap_eV', 'irreducible_k'],
                (['x'.join(map(str, v[0])) if isinstance(v[0], list) else v[0], *v[1:]] for v in points),
            )


def _topics(T, job, r, extra):
    manybody.tables(r, row, T)
    magnetic_order.tables(r, row, T, extra)
    superconductivity.tables(r, extra, row, T)
    for topic in (fermi_surface, stability, facets, stm, adsorption, migdal):
        topic.tables(row, T, extra)
    for topic in (transport, barrier, dynamics):
        topic.tables(r, row, T, extra)
    for topic in (plasmons, edges, berry, ribbons, dot_levels, heat, conduct):
        topic.tables(row, T, extra)
    own_calculations.tables(r, row, T)
    own_hamiltonians.tables(r, row, T)
    response.tables(job, r, extra, row, T)


def tables(job, r, extra):
    T = {}
    _bands(T, r)
    _density_of_states(T, r)
    _optics(T, extra)
    _vibrations(T, extra)
    _atoms(T, r, extra)
    _potential(T, r, extra)
    _defect(T, extra)
    _convergence(T, r)
    _topics(T, job, r, extra)
    return T
