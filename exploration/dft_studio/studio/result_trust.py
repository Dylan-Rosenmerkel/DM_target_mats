"""How far the numbers of a finished run can be trusted: the checks that a careful referee would make.

`trust` asks one function after the other, in the order of the page. Each reads the run from a `Review` and adds its verdicts. The checks that
belong to one topic, such as transport or excitons, live in the module of that topic."""

import math

import numpy as np
from ase.data import atomic_numbers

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
    stability,
    stm,
    superconductivity,
    transport,
)
from . import methods as M
from . import structures as S
from .analysis import best_gap
from .engines import gpaw_inner
from .items import part


class Review:
    """A run with its results, and the verdicts on it: [{level: ok|warn|bad|info, title, text, fix}].

    fix, where one clear step answers the point: {label, params to change, goal if it is another calculation}."""

    def __init__(self, job, r, state, extra):
        self.job, self.r, self.state, self.extra = job, r, state, extra
        self.found = []
        self.goal, self.engine, self.p = job['goal'], job['engine'], job['params']
        self.options = self.p.get('options') or {}
        self.at = S.from_dict(job['structure'])
        self.els = set(self.at.get_chemical_symbols())
        self.f = M.functional_of(self.p)
        self.done = state.get('status') == 'done'
        self.elsewhere = job.get('imported') or {}

    def add(self, level, title, text, fix=None):
        self.found.append({'level': level, 'title': title, 'text': text, **({'fix': fix} if fix else {})})

    def judge(self, good, title, text, otherwise='', fix=None, bad='warn'):
        """One point that is either fine or not. otherwise: what to add to the text, and fix: what to offer, if it is not."""
        self.add('ok' if good else bad, title, text + ('' if good else otherwise), None if good else fix)

    def grid(self, title, kpts, **more):
        """The offer to repeat the run with other k-points."""
        return {'label': f'{title} {_times(kpts)}', 'params': {'kpts': kpts, **more}}


def _times(numbers):
    return ' × '.join(map(str, numbers))


def _relax_first(cell):
    return {'label': 'Relax it first', 'goal': 'relax', 'params': {'relax_cell': cell}}


def is_metal(job, r):
    """Whether the crystal of a run is a metal: as computed or, where a run does not say, as known. An interface counts when one side is."""
    if job['goal'] == 'interface':
        return any((r.get(side) or {}).get('metal') for side in ('bulk_a', 'bulk_b'))
    for found in (r.get('gap'), r.get('host'), r):
        if found and found.get('metal') is not None:
            return bool(found['metal'])
    return bool(r.get('coupling')) or job.get('gap_exp') == 0


def through_corner(at, kpts):
    """The grid of a hexagonal crystal that holds the corner K of the zone, where the bands of graphite touch: its first two numbers can be divided
    by 3. None for other crystals, and if the grid holds K already."""
    a, b, _, _, _, angle = at.cell.cellpar()
    if abs(a - b) > 1e-3 * a or min(abs(angle - 60), abs(angle - 120)) > 0.1 or kpts[0] != kpts[1]:
        return None
    n = 3 * math.ceil(kpts[0] / 3)
    return None if n == kpts[0] else [n, n, kpts[2]]


# ---------------------------------------------------------------- the run itself


def _finished(v):
    if v.done and v.elsewhere and v.elsewhere.get('finished', True) is None:
        v.add(
            'info', 'Computed elsewhere', 'This kind of file does not say whether the program ended normally.'
        )
    elif v.done:
        v.add('ok', 'Run finished', 'Every step ended normally.')
    else:
        v.add('warn', 'Not finished', 'Numbers shown so far are partial.')


def _orbital_model(v):
    """The Wannier functions that later steps are built on."""
    model = v.r.get('wannier') or {}
    weakest = (model.get('window') or {}).get('weakest')
    if weakest is not None and weakest < 0.3:
        v.add(
            'warn',
            'Too few empty bands',
            'At some momenta the computed bands do not hold all of the atomic orbitals that the model is made of; the missing ones lie higher. The model is '
            'wrong there. Repeat with less empty space around the atoms: it holds fewer free waves, which take the places of these bands.',
        )
    off = model.get('symmetry_meV') or 0
    if off > 5:
        v.add(
            'warn',
            'The orbitals broke a symmetry',
            f'At momenta that the symmetry of the crystal makes alike, the energies of the model differ by up to {off:.0f} meV. Speeds, curvature and spins are off '
            'there as well. Repeat with a finer grid for the orbitals.',
        )


def _notes_of_import(v):
    v.found += v.elsewhere.get('notes') or []


# ---------------------------------------------------------------- the settings


def _k_points(v):
    p, goal, at = v.p, v.goal, v.at
    if v.job.get('molecule'):
        return
    if not p['kpts']:
        v.add(
            'info',
            'k-points not known',
            'The file does not say which grid was used. Look it up before you quote numbers.',
        )
        return
    if goal == 'converge':
        return
    used = ((v.r.get('barrier') or {}).get('dense') or p)['kpts']
    if v.engine == 'builtin' and (v.r.get('optics') or {}).get('mesh'):
        used = v.r['optics']['mesh']  # the spectrum; the grid is for the ground state only
    flat = advisor.flat_axes(at, goal)
    apart = advisor.reciprocal_lengths(at.cell[:]) / used
    dk = max(x for i, x in enumerate(apart) if i not in flat)
    kind = advisor.character(at, goal in (*M.SLABS, 'ribbon', 'dots'))[0]
    metal = is_metal(v.job, v.r)
    # the grid that Studio suggests for its own engine with exact exchange is wider
    coarse = v.engine == 'builtin' and v.f.get('hybrid') and not metal
    usual = 1.1 * advisor.spacing('standard', kind, metal, goal)
    limit = round(usual * advisor.WIDE if coarse else usual, 2)
    if goal == 'tc':  # the momentum grid grows with it, so that the two still fit together
        q = advisor.kgrid(at, 2 * limit, flat)
        better = v.grid('Repeat with', [2 * n if n > 1 else 1 for n in q], options={**v.options, 'qgrid': q})
    else:
        k = [max(x) for x in zip(p['kpts'], advisor.kgrid(at, limit, flat))]
        better = v.grid('Repeat with', [n + n % 2 if n > 1 else n for n in k] if goal == 'topology' else k)
    v.judge(
        dk <= 1.05 * limit,
        'k-point spacing',
        f'{dk:.2f} per Angstrom; {limit:g} or less is usual {"with exact exchange" if coarse else "here"}.',
        ' Repeat with a denser grid before quoting numbers.',
        better,
    )


def _inner_shells(v):
    frozen = ' and '.join(sorted(v.els & set(gpaw_inner.INNER)))
    ours = v.engine == 'gpaw' and v.done and not v.elsewhere and v.f.get('gpaw') != 'GLLBSC'
    if frozen and ours and not v.r.get('datasets'):
        v.add(
            'warn',
            f'Too few electrons for {frozen}',
            f'This run is from before Studio kept the outermost inner shell of {frozen} in GPAW. Its lattice constants come out up to 1.6 % too '
            'large, and pressures and gaps shift with them. New runs keep the shell: repeat it before you quote numbers.',
            {'label': 'Repeat with the shell', 'params': {}},
        )


def _exact_exchange(v):
    q, all_ = v.r.get('exchange_grid'), list(v.p.get('kpts') or [])
    if not (q and all_):
        return
    if q == all_:
        v.add('ok', 'Exact exchange', 'Every k-point exchanges with every other one, as it should.')
    else:
        v.add(
            'warn',
            'Exact exchange',
            f'It was sampled at {_times(q)} momenta, for {_times(all_)} k-points. Gaps are then too large, often by more than 1 eV, '
            'and pressures wrong. Do not use these numbers.',
            {'label': 'Repeat with all momenta', 'params': {'options': {**v.options, 'nq': None}}},
        )


def _reduced_basis(v):
    b, x = v.r.get('reduced_basis'), v.r.get('patches')
    if x:
        miss = 1000 * x['miss'] + b['error_meV']
        v.judge(
            miss < 10,
            'Bands between the exact momenta',
            f'Curvature and spin come from a small matrix around each of {x["momenta"]} momenta. Near the gap or the Fermi level its energies are within '
            f'{float(f"{miss:.1g}"):g} meV of the exact ones at 60 momenta in between.',
            ' Choose a smaller distance of the exact momenta.',
        )
    elif b:
        error = float(f'{b["error_meV"]:.1g}')
        v.judge(
            b['error_meV'] < 5,
            'Bands between the exact momenta',
            f'Solved exactly at {b["momenta"]} momenta; everywhere else the error is below about {error:g} meV.',
        )


def _convergence(v):
    for k, x in (v.extra.get('recommend') or {}).items():
        name = {'ecut': 'cutoff', 'kpts': 'k-points'}[k]
        found = _times(x['value']) if k == 'kpts' else f'{x["value"]:g} eV'
        if x['converged']:
            v.add(
                'ok',
                f'The {name} settled',
                f'From {found} on, energy and gap stay within 1 meV per atom and 10 meV.',
            )
        else:
            v.add(
                'warn',
                f'The {name} did not settle',
                'Energy or gap still changed at the last point. Extend the range.',
            )


def _cutoff(v):
    p, goal = v.p, v.goal
    if not p['ecut'] or goal == 'converge':
        return
    if v.engine in advisor.PAW:
        low, usual = 400, advisor.QUALITY['standard']['paw']
    else:  # norm-conserving pseudopotentials need more
        stress = goal in advisor.STRESS and (goal != 'relax' or p.get('relax_cell'))
        files = ((v.job.get('meta') or {}).get('pseudos') or {}).values()
        soft = files and goal not in advisor.RESPONSE and not advisor.rough(p['functional'])
        quick, usual = (
            advisor.cutoff_nc(v.els, q, stress, soft and advisor.from_dojo(files))[0]
            for q in ('quick', 'standard')
        )
        low = max(quick, min(800, 0.85 * usual))
    fine = p['ecut'] >= low
    v.judge(
        fine,
        'Plane-wave cutoff',
        f'{p["ecut"]:g} eV ({p["ecut"] / 13.6057:.0f} Ry). '
        + ('Typical for this engine.' if fine else 'Low: fine for a first look, not for final numbers.'),
        fix={'label': f'Repeat with {usual} eV', 'params': {'ecut': usual}},
    )


# ---------------------------------------------------------------- the electrons


def _false_gap(v):
    gap = (v.r.get('gap') or {}).get('gap') or 0
    if v.job.get('gap_exp') == 0 and gap > 0.05:
        k = through_corner(v.at, v.p['kpts'])
        v.add(
            'warn',
            'Measured: no gap',
            f'This run found {gap:.2f} eV. Either the bands touch between the points of the grid'
            + (', as those of graphite do at the corner K' if k else '')
            + ', or the functional or the atoms of this run open a gap that the real crystal does not have. The bands along lines show which.',
            v.grid('Repeat with', k) if k else None,
        )


def _size_of_gap(v):
    f = v.f
    asked = v.goal in ('scf', 'bands', 'optics', 'dos', 'interface') and (
        v.r.get('gap') or v.r.get('gap_path')
    )
    if not asked or f.get('hybrid') or f['id'] == 'unknown':
        return
    errors = [x[f['id']] - x['expt'] for x in M.accuracy_table().values() if f['id'] in x]
    v.add(
        'info',
        'Size of the gap',
        f'{f["name"]} gaps: {f["gap"]}.'
        + (
            f" In this project's {len(errors)} benchmark crystals the error ranges from {min(errors):+.2f} to {max(errors):+.2f} eV."
            if errors
            else ''
        ),
    )


def _spin(v):
    p, goal = v.p, v.goal
    heavy = sorted(e for e in v.els if atomic_numbers[e] >= 49)
    if heavy and goal in ('scf', 'bands', 'gw') and not p.get('soc'):
        v.add(
            'warn',
            'Spin-orbit coupling is off',
            f'{", ".join(heavy)}: it can move the gap by 0.1 to 1 eV.',
            {'label': 'Repeat with spin-orbit', 'params': {'soc': True}},
        )
    may = sorted(v.els & set(advisor.MAGNETIC))
    if may and not p.get('spin') and goal not in ('magnetic', 'stability'):
        v.add(
            'warn',
            'Magnetic moments were left out',
            f'{" and ".join(may)} can carry one. The numbers only hold if the moments vanish in a run that allows them.',
            {'label': 'Check it', 'goal': 'scf', 'params': {'spin': True, 'soc': False}},
        )
    found = v.r.get('magnetic_moments') or []
    if p.get('spin') and found and max(map(abs, found)) < 0.1 and goal != 'magnetic':
        v.add(
            'info',
            'The moments vanished',
            'The atoms started with magnetic moments and ended with none. Either the material has none with this functional, or the cycle ended in a state '
            'that is not the lowest. The goal "Magnetic order" tries several starts and compares their energies.',
            {'label': 'Compare magnetic orders', 'goal': 'magnetic'} if may else None,
        )
    if p.get('soc') and v.engine == 'gpaw' and v.els & {'Pb', 'Bi', 'Tl', 'Hg'}:
        v.add(
            'info',
            'Spin-orbit for very heavy elements',
            'Added after the self-consistent run in the ZORA form. For PbTe and SnTe this agrees with fully relativistic Quantum ESPRESSO to about 0.05 eV (exploration/physics).',
        )


def _band_path(v):
    off = v.r.get('path_vs_scf_eV')
    if off is not None:
        v.judge(
            off < 0.005,
            'Band path agrees with the main run',
            f'Same k-point, both runs: {1000 * off:.2f} meV apart.',
            ' The path run lost part of the potential: do not use these bands.',
            bad='bad',
        )
    grid, path = v.r.get('gap') or {}, v.r.get('gap_path') or {}
    if path.get('gap') is not None and best_gap(v.r) is v.r.get('gap'):
        v.add(
            'warn',
            'The path misses the band edges',
            f'The gap is {path["gap"]:.3f} eV along the path but {grid["gap"]:.3f} eV on the grid: '
            'the highest filled or lowest empty state lies away from the lines drawn. The smaller number is quoted.',
        )


# ---------------------------------------------------------------- the atoms


def _rest(v):
    r = v.r
    if r.get('relaxed') is not None:
        v.add(
            'ok' if r['relaxed'] else 'warn',
            'Atoms are at rest' if r['relaxed'] else 'Atoms were still moving',
            'The forces on the atoms reached the target.'
            if r['relaxed']
            else 'The relaxation stopped before the forces reached the target. Relax the crystal first, or repeat the run with a higher cutoff.'
            if v.goal == 'elastic'
            else 'The relaxation ran out of steps before the forces reached the target. Relax the result once more.',
        )
    if r.get('converged') is not None:
        _relaxation(v)
    elif r.get('forces') and v.goal in ('scf', 'bands', 'dos') and len(v.at) > 1 and not v.f.get('no_energy'):
        most = float(np.linalg.norm(np.array(r['forces']), axis=1).max())
        v.judge(
            most < 0.05,
            'Forces on the atoms',
            f'Largest {most:.3f} eV/A.',
            ' The structure is not at rest for this functional: relax it, or keep it if it is the measured one.',
            _relax_first(False),
            bad='warn' if most < 0.3 else 'bad',
        )


def _relaxation(v):
    x, good = v.r.get('relax') or {}, v.r['converged']
    end = (x.get('frames') or [{}])[-1]
    text = []
    if end.get('fmax') is not None:
        target = f', target {x["target"]:.2g} eV/A.' if x.get('target') else '.'
        text.append(f'Largest force {end["fmax"]:.3f} eV/A{target}')
    if x.get('cell') and end.get('pressure_GPa') is not None:
        text.append(f'Pressure left in the cell: {end["pressure_GPa"]:.2f} GPa.')
    v.judge(
        good,
        'Relaxation target reached' if good else 'Relaxation stopped early',
        ' '.join(text),
        fix={'label': 'Go on from here', 'params': {}},
    )


def _volumes(v):
    e = v.r.get('eos') or {}
    if e.get('V0'):
        v.add(
            'ok' if e['inside'] else 'bad',
            'Minimum inside the scanned range',
            'The energy curve brackets its lowest point.'
            if e['inside']
            else 'The lowest energy lies outside the volumes computed. Restart from the fitted lattice constant.',
        )


def _stiffness(v):
    x = v.extra.get('elastic')
    if not x:
        return
    hard = sorted(advisor.HARD & v.els)
    if hard and v.engine in advisor.PAW and v.p['ecut'] < 0.9 * advisor.STIFF:
        v.add(
            'warn',
            'Cutoff for stresses',
            f'{" and ".join(hard)} need about {advisor.STIFF} eV here. Below that the stress misses many GPa, and C11 and C12 with it.',
            {'label': f'Repeat with {advisor.STIFF} eV', 'params': {'ecut': advisor.STIFF}},
        )
    v.judge(
        abs(x['pressure_GPa']) < 1,
        'Starting pressure',
        f'{x["pressure_GPa"]:.2f} GPa.',
        ' The cell is not relaxed for this functional, which changes the constants by a few times this pressure. Relax the cell first.',
        _relax_first(True),
    )
    if x['asymmetry'] > 3:
        v.add(
            'warn',
            'Asymmetry of the stiffness matrix',
            f'{x["asymmetry"]:.1f} {"N/m" if x.get("layer") else "GPa"} between C_ij and C_ji: the size of the numerical noise.',
        )


def _vibrations(v):
    x, r = v.extra.get('phonons'), v.r
    if not x:
        return
    if x['stable']:
        v.add('ok', 'No imaginary modes', 'The crystal is at a minimum with respect to small displacements.')
    else:
        v.add(
            'bad',
            'Imaginary modes',
            f'Down to {x["min_meV"]:.1f} meV. Either the atoms or cell are not relaxed for this functional, the supercell is too small, or the crystal really distorts.',
        )
    repeated = v.at.cell[:] * np.array(r.get('supercell') or [1, 1, 1])[:, None]
    reach = S.apart(repeated, S.empty_axes(v.at))
    direct = bool(r.get('dfpt') or r.get('coupling'))
    v.judge(
        reach >= 9.5,
        'Momentum grid of the vibrations' if direct else 'Supercell size',
        f'Forces are followed out to {reach:.1f} A.' if direct else f'Shortest repeat {reach:.1f} A.',
        ' Below about 10 A the forces can reach around the cell. Frequencies suffer little, sound speeds a lot '
        f'(up to a factor of 2); try the next larger {"grid" if direct else "supercell"}.',
    )
    if len(v.els) > 1 and not is_metal(v.job, r) and not (r.get('dfpt') or {}).get('born'):
        v.add(
            'info',
            'Polar crystal',
            'The splitting between longitudinal and transverse optical modes at long wavelength is not included (it needs Born charges). The DFPT goal includes it.',
        )


# ---------------------------------------------------------------- junctions, surfaces and defects


def _junction(v):
    i = v.extra.get('interface')
    if v.goal != 'interface' or not i:
        return
    m = max(i['flatA'], i['flatB'])
    v.judge(
        m < 0.03,
        'Flat potential inside both layers',
        f'Varies by {1000 * m:.0f} meV in the middle of the layers.',
        ' The layers are too thin, or the interface carries a charge (polar surface). Use thicker layers.',
    )
    built = v.job['extra']['info']
    s = built['strain']
    v.judge(
        s < 0.01,
        'Strain',
        f'{100 * s:.2f} % to force the lattices together.',
        ' The offset belongs to the strained film, not to the free crystal.',
        bad='warn' if s < 0.03 else 'bad',
    )
    if not v.options.get('relax') and not built.get('coherent'):
        v.add(
            'warn',
            'Atoms at the junction were not relaxed',
            'The spacing at the junction is a guess from atomic radii. Switch on relaxation for the final number.',
        )


def _missing_charges(v):
    if v.r.get('no_charges'):
        v.add(
            'info',
            'No bonds and charges',
            'GPAW computes this functional with its older code, from which Studio cannot read the density. A run with PBE shows where the electrons sit; that hardly depends on the functional.',
        )


def _surface(v):
    s = v.extra.get('slab')
    if v.goal != 'slab' or not s:
        return
    if s['even']:
        v.judge(
            s['vacuum_flat'] < 0.02,
            'Flat vacuum level',
            f'{1000 * s["vacuum_flat"]:.0f} meV across the vacuum.',
            ' The two faces differ (dipole). Use a symmetric slab or more vacuum.',
        )
    else:
        v.add(
            'info',
            'Two different sides',
            f'The vacuum level differs by {s["vacuum_flat"]:.2f} eV between them. A dipole layer in the empty space keeps them from feeling each other.',
        )
    v.judge(
        s['interior_flat'] < 0.05,
        'Bulk-like interior',
        f'The potential in the middle varies by {1000 * s["interior_flat"]:.0f} meV over one period.',
        ' Use a thicker slab.',
    )


def _defect(v):
    if v.goal == 'defect' and v.extra.get('defect'):
        L = v.at.get_volume() ** (1 / 3)
        v.judge(
            L > 14,
            'Supercell size',
            f'{L:.1f} A between the defect and its copies.',
            ' Shallow donors and acceptors spread over 20 to 100 A: this cell shows that they are shallow, not their depth.',
        )


# ---------------------------------------------------------------- single topics, and what is left


def _topics(v):
    job, r, extra = v.job, v.r, v.extra
    for topic in (
        manybody,
        magnetic_order,
        superconductivity,
        migdal,
        transport,
        barrier,
        dynamics,
        plasmons,
        edges,
        berry,
        ribbons,
        dot_levels,
        heat,
        conduct,
    ):
        part(extra, topic.trust, job, r, extra, v.add)
    for topic in (fermi_surface, stability, facets, stm, adsorption):
        part(extra, topic.trust, extra, v.add)
    part(extra, response.trust, job, r, v.state, extra, v.add)


def _failures(v):
    if v.extra.get('failed') and v.state.get('status') not in ('running', 'queued'):
        v.add(
            'warn',
            'Part of the evaluation failed',
            '; '.join(v.extra['failed']) + '. The numbers are in results.json, under Files.',
        )


def _sum_rule(v):
    """The first direction speaks for all."""
    directions = (v.extra.get('optics') or {}).get('dirs', {}).values()
    d = next((d for d in directions if d['kk_expected']), None)
    if d:
        off = d['kk'] / d['kk_expected'] - 1
        v.judge(
            abs(off) < 0.03,
            'Kramers-Kronig sum rule',
            f'{100 * off:+.1f} % off.',
            ' Extend the frequency range or add empty bands.',
        )


CHECKS = (
    _finished,
    _orbital_model,
    _notes_of_import,
    _k_points,
    _inner_shells,
    _exact_exchange,
    _reduced_basis,
    _convergence,
    _cutoff,
    _false_gap,
    _size_of_gap,
    _spin,
    _band_path,
    _rest,
    _volumes,
    _stiffness,
    _vibrations,
    _junction,
    _missing_charges,
    _surface,
    _topics,
    _failures,
    _sum_rule,
    _defect,
)


def trust(job, r, state, extra):
    """The verdicts on a run, see `Review`."""
    if job['goal'] == own_hamiltonians.GOAL:
        return own_hamiltonians.trust(job, r, state, extra)
    if job['engine'] == own_calculations.ENGINE:
        return own_calculations.trust(job)
    v = Review(job, r, state, extra)
    for check in CHECKS:
        check(v)
    return v.found
