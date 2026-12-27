"""The one line that a list says about a finished run, such as "gap 1.118 eV", and the small curve next to it."""

import os
import sys

import numpy as np

from . import (
    adsorption,
    advisor,
    analysis,
    barrier,
    berry,
    conduct,
    dot_levels,
    dynamics,
    edges,
    facets,
    heat,
    magnetic_order,
    migdal,
    own_calculations,
    own_hamiltonians,
    pictures,
    plasmons,
    result_sections,
    ribbons,
    stability,
    stm,
    summaries,
    superconductivity,
    transport,
)
from . import structures as S
from .files import read_json


class Run:
    """job, results: as stored. extra, items: what the page of the run shows besides, where that is needed here."""

    def __init__(self, job, results):
        self.job, self.goal, self.results = job, job['goal'], results
        self.extra, self.items = {}, []

    def work_out(self, folder):
        found = result_sections.sections(self.job, self.results, folder)
        self.extra = found['extra']
        self.items = [i for s in found['sections'] for i in s['items']]

    @property
    def metal(self):
        return bool((self.results.get('gap') or {}).get('metal'))


# ---------------------------------------------------------------- one function for each question


def _gap(run):
    x = analysis.best_gap(run.results)
    if not x:
        return None
    if not x.get('metal'):
        return f'gap {x["gap"]:.3f} eV'
    alone = advisor.character(S.from_dict(run.job['structure']))[0] == 'molecule'
    return 'highest level partly filled' if alone else 'metal'


def _eos(run):
    x = run.results.get('eos') or {}
    if not x.get('B_GPa'):
        return None
    at = S.from_dict(run.job['structure'])  # quote the lattice constant of the usual (conventional) cell
    a = S.conventional(at).cell.lengths()[0] * (x['V0'] / at.get_volume()) ** (1 / 3)
    return f'a {a:.4f} A' + ('' if S.empty_axes(at) else f', B {x["B_GPa"]:.0f} GPa')


def _relax(run):
    if not (run.results.get('relax') or {}).get('frames'):
        return None
    x = analysis.relaxation(run.results['relax'])
    if x['usual']:
        t = ', '.join(f'{n} {v:.3f}' for n, v in x['usual']) + f' A, {x["size"]} {x["volume"]:+.1f} %'
    elif x['moved'] is not None:
        t = f'atoms moved by {x["moved"]:.3f} A' if x['moved'] > 5e-4 else 'already at rest'
    else:
        t = f'{len(run.results["relax"]["frames"])} steps'
    return t + (', not finished' if run.results.get('converged') is False else '')


def _excitations(run):
    x = run.extra
    pair = next(iter(x.get('excitons') or []), None)
    if pair and pair['binding'] > 0:
        return f'lowest exciton {pair["E"]:.2f} eV, bound by {pair["binding"]:.2f} eV'
    if x.get('molecule', {}).get('kernels'):
        q = x['molecule']['kernels'][x['molecule']['main']]
        e = next((v['E'] for v in q['peaks'] if v['f'] > 0.01), None)
        return f'first bright line {e:.2f} eV' if e else None
    if x.get('optics'):
        q = next(iter(x['optics']['dirs'].values()))
        t = f'loss peak {q["plasmon_eV"]:.1f} eV'
        return t if run.metal else f'dielectric constant {q["eps_inf"]:.3g}, {t}'
    if run.results.get('loss_line'):
        q = run.results['loss_line'][0]
        return f'loss peak {q["w"][int(np.argmax(q["elf"]))]:.1f} eV at {q["q_invA"]:g} 1/A'
    return None


def _converge(run):
    x = (run.extra.get('recommend') or {}).get('ecut')
    return x and f'cutoff {x["value"]:g} eV' + ('' if x['converged'] else ' or more')


def _number(run, fits):
    """The first number on the page whose name fits."""
    for i in run.items:
        if fits(i['label']) and isinstance(i['value'], (int, float)):
            return f'{i["label"].lower()} {i["value"]:.3g} {i["unit"]}'.rstrip()
    return None


def _named(*names):
    return lambda run: _number(run, lambda label: label in names)


def _optics(run):
    name = 'Highest loss peak' if run.metal else 'Dielectric constant (electronic)'
    return _named(name)(run)


def _elastic(run):
    found = _named('Bulk modulus', 'Area modulus')(run)
    stable = (run.extra.get('elastic') or {'stable': True})['stable']
    return found or (None if stable else 'not stable: a strain lowers the energy')


def _of_results(entry, say):
    """The module of the question makes the line from results.json, where this entry is there."""
    return lambda run: say(run.results) if run.results.get(entry) else None


def _of_page(entry, say):
    """The same from what the page of the run shows."""
    return lambda run: say(run.extra[entry]) if run.extra.get(entry) else None


# These need nothing but results.json: their page is not worked out for a list
SHORT = {
    'scf': _gap,
    'bands': _gap,
    'dos': _gap,
    'gw': _gap,
    'eos': _eos,
    'relax': _relax,
    'edges': lambda run: edges.headline(run.results),
    'berry': lambda run: berry.headline(run.results),
}
LONG = {
    'barrier': _of_results('barrier', barrier.headline),
    'dynamics': _of_results('md', dynamics.headline),
    own_hamiltonians.GOAL: lambda run: own_hamiltonians.headline(run.results),
    'topology': _of_page('topology', lambda x: f'{x["name"].lower()}, Z2 {x["nu"]}'),
    'migdal': _of_page('migdal', migdal.headline),
    'transport': _of_page('transport', transport.headline),
    'stability': _of_page('stability', stability.headline),
    'facets': _of_page('facets', facets.headline),
    'heat': _of_page('heat', heat.headline),
    'conduct': _of_page('conduct', conduct.headline),
    'stm': _of_page('stm', stm.headline),
    'adsorb': _of_page('adsorb', adsorption.headline),
    'magnetic': _of_page('magnetic', magnetic_order.headline),
    'plasmon': _of_page('plasmon', plasmons.headline),
    'ribbon': _of_page('ribbon', ribbons.headline),
    'dots': _of_page('dots', dot_levels.headline),
    'tc': _of_page(
        'coupling', lambda x: f'coupling {x["lam"]:.2f}, Tc {superconductivity.kelvin(x["best"])} K'
    ),
    'tddft': _excitations,
    'converge': _converge,
    'optics': _optics,
    'elastic': _elastic,
    'interface': _named('Valence band offset'),
    'slab': _named('Ionisation potential', 'Work function'),
    'phonons': _named('Highest frequency'),
    'defect': lambda run: _number(run, lambda name: name.startswith('Level')),
    'dfpt': _named('Static dielectric constant'),
    'wannier': _named('Average spread'),
}


# ---------------------------------------------------------------- for the lists


def _tried(run, what, make):
    """A list stays readable when one of its runs cannot be read."""
    try:
        return make()
    except Exception as e:  # noqa: BLE001
        print(f'{run.job["id"]}: no {what}, {e!r}', file=sys.stderr)
        return None


def line(run):
    if run.goal in SHORT:
        return SHORT[run.goal](run)
    if run.goal in LONG:
        return LONG[run.goal](run)
    return own_calculations.headline(run.results) if run.results.get('own') else None


def made(folder, job, results):
    """{'headline', 'picture'} of a run."""
    run = Run(job, results)
    if results and run.goal not in SHORT:
        _tried(run, 'page', lambda: run.work_out(folder))
    return {
        'headline': _tried(run, 'headline', lambda: line(run)) if results else None,
        'picture': _tried(run, 'picture', lambda: pictures.run(job, results, run.extra)),
    }


def summary(folder, job, until=None):
    """What a list shows of a finished run: one number (`headline`) and its main curve (`picture`, see pictures.run). until: see summaries.get()."""
    path = os.path.join(folder, 'results.json')
    found = summaries.get(path, lambda: made(folder, job, read_json(path, {})), until)
    empty = {'headline': None, 'picture': None}
    return {**empty, 'pending': True} if found is summaries.PENDING else found or empty


def headline(folder, job):
    """One number that sums the run up."""
    return summary(folder, job)['headline']
