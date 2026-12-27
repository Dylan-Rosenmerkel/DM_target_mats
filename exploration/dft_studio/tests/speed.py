"""How fast is Studio's own code, and did a change make it slower or wrong?

    python tests/speed.py                    everything, about two minutes
    python tests/speed.py Si 'Al vacancy'    some of it
    python tests/speed.py --save             take today's numbers as the ones to beat

Two things are measured. `work` is counted, so it is the same on every computer: products with the Hamiltonian for the built-in engine, questions to DFT for
searches with learned forces. `time` is processor time on one core, divided by the time of a fixed piece of arithmetic, so that numbers from different
computers can be compared roughly. Energies must stay what they were. The references are in speed_reference.json; the exit code is 1 if anything got worse.

Crystals need the PseudoDojo files (see INSTALL.md or the page Engines). Without them their lines are left out."""

import json
import os
import sys
import tempfile
import time

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(name, '1')  # must be set before numpy is loaded
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.dirname(HERE)]

import numpy as np  # noqa: E402
from ase.build import bulk  # noqa: E402
from ase.calculators.emt import EMT  # noqa: E402

from studio import advisor, barrier  # noqa: E402
from studio.engines.learned_search import Search  # noqa: E402
from studio.engines.upf import choose_pseudos  # noqa: E402
from studio.planewave import calculation, scf  # noqa: E402

REFERENCE = os.path.join(HERE, 'speed_reference.json')
HARTREE = 27.211386245988  # eV
MORE_WORK, MORE_TIME = 1.05, 1.4  # what counts as worse
ENERGY, SEARCHED = (
    2e-5,
    0.003,
)  # eV: change of the energy per atom of a crystal, and of the result of a search, that is allowed

# crystal, k-points, smearing (eV)
CRYSTALS = {
    'Si': (bulk('Si', 'diamond', 5.43), (8, 8, 8), 0),
    'GaAs': (bulk('GaAs', 'zincblende', 5.653), (6, 6, 6), 0),
    'NaCl': (bulk('NaCl', 'rocksalt', 5.64), (4, 4, 4), 0),
    'MgO': (bulk('MgO', 'rocksalt', 4.21), (6, 6, 6), 0),
    'Al': (bulk('Al', 'fcc', 4.05), (12, 12, 12), 0.1),
    'Cu': (bulk('Cu', 'fcc', 3.61), (12, 12, 12), 0.05),
}


class Missing(Exception):
    """A file that the case needs is not on this computer."""


def ground_state(name):
    """(energy in eV, products with the Hamiltonian) of a crystal with PBE and Studio's standard cutoff."""
    at, kpts, smearing = CRYSTALS[name]
    files, missing = choose_pseudos(list(dict.fromkeys(at.get_chemical_symbols())), False, None)
    if missing:
        raise Missing(f'no pseudopotential for {", ".join(missing)}')
    cutoff = advisor.advise(at, 'scf', 'standard', 1.0)['cutoffs']['qe']
    atoms = [(s, *x) for s, x in zip(at.get_chemical_symbols(), at.get_scaled_positions())]
    run = calculation.Calculation(
        at.cell[:].tolist(), atoms, {k: v['path'] for k, v in files.items()}, 'PBE', cutoff, kpts, smearing
    )
    run.say = lambda text: None
    work, search = [], scf.lowest

    def counted(*a, **k):
        out = search(*a, **k)
        work.append(out[2])
        return out

    scf.lowest = counted
    try:
        energy = run.solve(run.crystal())['energy']
    finally:
        scf.lowest = search
    return energy * HARTREE / len(at), sum(work)


def asker(calls):
    calc = EMT()

    def ask(at):
        calls.append(1)
        at = at.copy()
        at.calc = calc
        return at.get_potential_energy(), at.get_forces()

    return ask


def hop(symbol):
    """The pass of a vacancy, with a fast model of the metal in the place of DFT: (height in eV, questions)."""
    from test_barrier import search

    calls = []

    class Counted(EMT):
        def calculate(self, *a):
            calls.append(1)
            super().calculate(*a)

    cell, x, _, _ = barrier.hop(bulk(symbol, cubic=True), {'kind': 'vacancy', 'index': 0, 'length': 7})
    r = search(cell, x['moves'], Counted, True, FMAX=0.03)
    assert r['settled']
    return barrier.Path(r['barrier']).forward, len(calls)


def rest(make):
    """A crystal far from rest relaxes until no force is above 0.01 eV/A: (energy per atom in eV, questions)."""
    at, calls = make(), []
    energy, _, done = Search(asker(calls), sorted(set(at.get_chemical_symbols())), 0.01).rest(at, 0.01)
    assert done
    return energy / len(at), len(calls)


def alloy():
    at = bulk('Cu', cubic=True) * (2, 2, 2)
    at.numbers[np.random.default_rng(0).permutation(32)[:10]] = 79
    return at


def squeezed():
    at = bulk('Al', cubic=True) * (2, 2, 2)
    at.append('Cu')
    at.positions[-1] = [2.025, 0.3, 0.2]
    return at


CASES = {
    **{name: (lambda name=name: ground_state(name)) for name in CRYSTALS},
    'Al vacancy': lambda: hop('Al'),
    'Cu vacancy': lambda: hop('Cu'),
    'Cu-Au alloy': lambda: rest(alloy),
    'Cu squeezed into Al': lambda: rest(squeezed),
}


def unit():
    """Processor time (s) of transforms and matrix products of the size that a small crystal needs. The best of three."""
    random = np.random.default_rng(0)
    a = random.normal(size=(16, 40, 40, 40)).astype('c8')
    b = random.normal(size=(2000, 60)) + 0j
    best = np.inf
    for _ in range(3):
        t = time.process_time()
        for _ in range(4):
            np.fft.ifftn(np.fft.fftn(a, axes=(1, 2, 3)), axes=(1, 2, 3))
            for _ in range(20):
                b.conj().T @ b
        best = min(best, time.process_time() - t)
    return best


def measure(name, one):
    t = time.process_time()
    energy, work = CASES[name]()
    t = time.process_time() - t
    return {'energy': round(float(energy), 7), 'work': int(work), 'time': round(t / one, 1)}, t


def judge(name, new, old):
    """What got worse against the reference: a list of words."""
    out = []
    # a search may stop anywhere within its limit of the forces
    if abs(new['energy'] - old['energy']) > (ENERGY if name in CRYSTALS else SEARCHED):
        out.append(f'energy off by {1000 * (new["energy"] - old["energy"]):+.3f} meV')
    if new['work'] > max(MORE_WORK * old['work'], old['work'] + 1):
        out.append('more work')
    if new['time'] > MORE_TIME * old['time']:
        out.append('slower')
    return out


def main(argv):
    save, names = '--save' in argv, [a for a in argv if not a.startswith('-')]
    unknown = [n for n in names if n not in CASES]
    if unknown:
        sys.exit(f'Not known: {", ".join(unknown)}. There are: {", ".join(CASES)}')
    try:
        with open(REFERENCE) as f:
            reference = json.load(f)
    except FileNotFoundError:
        reference = {}
    one, worse = unit(), False
    print(
        f'{"":22}{"work":>8}{"before":>8}{"seconds":>9}{"time":>8}{"before":>8}   (time in units of {one:.2f} s)'
    )
    with tempfile.TemporaryDirectory() as folder:
        os.chdir(folder)  # the engine writes its results where it runs
        for name in names or CASES:
            try:
                new, seconds = measure(name, one)
            except Missing as e:
                print(f'{name:22}left out: {e}')
                continue
            old = reference.get(name)
            bad = judge(name, new, old) if old else []
            worse = worse or bool(bad)
            before = (old['work'], old['time']) if old else ('', '')
            print(
                f'{name:22}{new["work"]:8}{before[0]:>8}{seconds:9.1f}{new["time"]:8}{before[1]:>8}   {", ".join(bad) or ("as before or better" if old else "new")}',
                flush=True,
            )
            reference[name] = new
        os.chdir(HERE)
    if save:
        with open(REFERENCE, 'w') as f:
            json.dump(reference, f, indent=1)
            f.write('\n')
    sys.exit(1 if worse and not save else 0)


if __name__ == '__main__':
    main(sys.argv[1:])
