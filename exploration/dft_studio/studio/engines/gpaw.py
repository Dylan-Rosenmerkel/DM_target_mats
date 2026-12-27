"""GPAW: writes one readable, self-contained Python script per job. The script needs GPAW and ASE only (phonopy for phonons) and can be
copied to any machine. What the interface previews is exactly what runs."""

import os
import re

from .. import config, own_calculations, stm
from .. import methods as M
from ..files import read_json
from . import (
    gpaw_adsorb,
    gpaw_barrier,
    gpaw_conduct,
    gpaw_dots,
    gpaw_dynamics,
    gpaw_excited,
    gpaw_facets,
    gpaw_goals,
    gpaw_gw,
    gpaw_heat,
    gpaw_magnetic,
    gpaw_migdal,
    gpaw_plasmon,
    gpaw_ribbon,
    gpaw_stability,
    gpaw_stm,
    gpaw_topology,
    gpaw_transport,
    wannier,
)
from .gpaw_script import Script

BODY = {
    'scf': gpaw_goals.scf,
    'relax': gpaw_goals.relax,
    'bands': gpaw_goals.bands,
    'dos': gpaw_goals.dos,
    'converge': gpaw_goals.converge,
    'eos': gpaw_goals.eos,
    'optics': gpaw_goals.optics,
    'phonons': gpaw_goals.phonons,
    'elastic': gpaw_goals.elastic,
    'slab': gpaw_goals.slab,
    'interface': gpaw_goals.interface,
    'defect': gpaw_goals.defect,
    'barrier': gpaw_barrier.barrier,
    'dynamics': gpaw_dynamics.dynamics,
    'tddft': gpaw_excited.tddft,
    'wannier': gpaw_excited.wannier,
    'edges': gpaw_excited.wannier,
    'berry': gpaw_excited.wannier,
    'gw': gpaw_gw.gw,
    'topology': gpaw_topology.topology,
    'magnetic': gpaw_magnetic.magnetic,
    'stability': gpaw_stability.stability,
    'facets': gpaw_facets.facets,
    'stm': gpaw_stm.stm,
    'adsorb': gpaw_adsorb.adsorb,
    'migdal': gpaw_migdal.migdal,
    'transport': gpaw_transport.transport,
    'plasmon': gpaw_plasmon.plasmon,
    'ribbon': gpaw_ribbon.ribbon,
    'dots': gpaw_dots.dots,
    'heat': gpaw_heat.heat,
    'conduct': gpaw_conduct.conduct,
}


def script(job):
    """(the text of calc.py, what the steps after it need to know)"""
    x = Script(job)
    return x.text(gpaw_goals.own if job['goal'].startswith('own_') else BODY[job['goal']]), x.plan


MODULES = {  # name in the folder of a job: file of Studio
    'bonds': '../planewave/bonds.py',
    'downhill': 'downhill.py',
    'flow': '../planewave/flow.py',
    'learned_forces': 'learned.py',
    'learned_search': 'learned_search.py',
    'states': '../states.py',
    'thin': 'thin.py',
    'tunnel': 'tunnel.py',
    'winding': '../planewave/winding.py',
}


def modules(text):
    """The modules of Studio that a script imports, for the folder of the job: {file: text}. Each needs numpy, scipy and ASE only."""
    out = {}
    for name, own in MODULES.items():
        if f'from {name} import' in text:
            with open(os.path.join(os.path.dirname(__file__), *own.split('/')), encoding='utf-8') as f:
                t = f.read()
            for other, path in MODULES.items():
                module = path.split('/')[-1][:-3]
                t = re.sub(rf'from \.+(planewave\.)?{module} import', f'from {other} import', t)
            out[name + '.py'] = t
            out.update(modules(t))
    return out


def build(job):
    text, plan = script(job)
    files = {'calc.py': text}
    if job['goal'].startswith('own_'):
        about = own_calculations.read(job['extra']['source'])
        files.update({'calculation.py': job['extra']['source'], **own_calculations.helpers(about['earlier'])})
    files.update(modules(text))
    steps = [{'name': 'calc', 'label': 'GPAW', 'cmd': [config.PY, 'calc.py'], 'out': 'gpaw.txt', 'mpi': True}]
    if "'band': 1" in text:  # the processes share out the k-points and nothing else
        steps[0]['each_k'] = True
    if job['goal'] in M.WANNIER:
        files['overlaps.py'] = gpaw_excited.overlaps(job, plan, 'inner_shells()' in text)
        steps += [
            wannier.step('neighbours', 'Neighbours of every k-point', ['-pp']),
            {
                'name': 'overlaps',
                'label': 'Overlaps between k-points',
                'cmd': [config.PY, 'overlaps.py'],
                'out': 'overlaps.out',
                'kind': 'script',
            },
            wannier.step('wannier', 'Localising the orbitals'),
        ]
        if plan['keep']:
            files['symmetry.py'], again = wannier.symmetry(job, plan['grid'])
            steps.append(again)
    if job['goal'] == 'conduct':
        more, step = gpaw_conduct.second(job['params'], job['structure'], job['params'].get('options') or {})
        files.update(more)
        steps.append(step)
    meta = {'plan': plan} if plan else {}
    if job['goal'].startswith('own_') and about['earlier']:
        meta['copies'] = own_calculations.copies(own_calculations.basis(job['extra']), about)
    return {'files': files, 'steps': steps, 'meta': meta}


def collect(folder, job):
    r = read_json(os.path.join(folder, 'results.json'), {})
    if job['goal'] == 'stm' and r.get('stm') and not r.get('pictures'):
        r['pictures'] = stm.summary(r, folder)
    if r.get('conduct'):
        r['conduct'].update(read_json(os.path.join(folder, 'conduct.json'), {}))
    if job['goal'] in M.WANNIER and r.get('bands'):
        b = dict(r['bands'], e=r['bands']['e'][0])
        x = wannier.collect(folder, job['structure'], b, r.get('window'), job['meta']['plan']['first'])
        if x:
            r['wannier'] = x
    return r
