"""Quantum ESPRESSO: which question is answered by which function. A job with several geometries (convergence, equation of state, vibrations, elastic
constants, interfaces) is a list of runs of pw.x in one folder, each with its own prefix.

qe_input.py writes the input files, qe_output.py reads what the programs wrote, upf.py knows the pseudopotentials."""

from .. import methods as M
from . import qe_adsorb, qe_coupling, qe_facets, qe_goals, qe_response, qe_stm
from .qe_input import Deck
from .qe_output import band_edges, exchange_grid, relaxation, stored  # noqa: F401  (runs that still go on: relaxation)

# question: (adds the steps to a Deck and returns what the reader must know, reads the results)
SIMPLE = {
    'scf': (qe_goals.scf, qe_goals.read_scf),
    'bands': (qe_goals.bands, qe_goals.read_bands),
    'dos': (qe_goals.dos, qe_goals.read_dos),
    'relax': (qe_goals.relax, qe_goals.read_relax),
    'converge': (qe_goals.converge, qe_goals.read_converge),
    'eos': (qe_goals.eos, qe_goals.read_eos),
    'elastic': (qe_goals.elastic, qe_goals.read_elastic),
    'phonons': (qe_goals.phonons, qe_goals.read_phonons),
    'slab': (qe_goals.slab, qe_goals.read_slab),
    'interface': (qe_goals.interface, qe_goals.read_interface),
}
SPECIAL = {
    'facets': (qe_facets.build, qe_facets.collect),
    'stm': (qe_stm.build, qe_stm.collect),
    'adsorb': (qe_adsorb.build, qe_adsorb.collect),
    **dict.fromkeys(M.WANNIER, (qe_response.build_wannier, qe_response.collect_wannier)),
    'dfpt': (qe_response.build_dfpt, qe_response.collect_dfpt),
    'tddft': (qe_response.build_tddft, qe_response.collect_tddft),
    'tc': (qe_coupling.build, qe_coupling.collect),
}


def build(job):
    goal, D = job['goal'], Deck(job)
    if goal in SIMPLE:
        meta = SIMPLE[goal][0](D)
    elif goal in SPECIAL:
        meta = SPECIAL[goal][0](D, job)
    else:
        raise ValueError(f'Quantum ESPRESSO does not support the goal {goal} in Studio')
    if D.turn is not None:
        meta['turn'] = D.turn.tolist()
    about = ('file', 'z_valence', 'rel', 'type', 'xc', 'so')
    meta.update(
        nel=D.nel(D.s['atoms']),
        soc=D.soc,
        spin=D.spin,
        missing=D.missing,
        pseudos={e: q['path'] for e, q in D.pp.items()},
        pseudo_info={e: {k: q[k] for k in about} for e, q in D.pp.items()},
    )
    return {'files': D.files, 'steps': D.steps, 'meta': meta, 'missing': D.missing}


def collect(folder, job):
    """Everything readable so far, in the common results format."""
    goal = job['goal']
    if goal in SIMPLE:
        out = SIMPLE[goal][1](qe_goals.Output(folder, job))
    else:
        out = SPECIAL[goal][1](folder, job)
    if goal == 'converge':  # there every step has its own grid
        return out
    if not out.get('gap'):  # the first step of each goal
        turn = (job.get('meta') or {}).get('turn')
        x = next(filter(None, (stored(folder, name, turn) for name in ('studio', 'v0', 's0p', 'd0'))), None)
        metal = x and band_edges(x)['metal']
        if metal is not None:
            out['metal'] = metal
    if M.functional_of(job['params']).get('hybrid') and (grid := exchange_grid(folder)):
        out['exchange_grid'] = grid
    return out
