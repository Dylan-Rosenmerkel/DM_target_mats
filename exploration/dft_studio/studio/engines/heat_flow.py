"""How well the vibrations of a crystal carry heat. Runs in the folder of a job, by itself:   python heat_flow.py REACH MINUTES CORES

It reads the vibrations (phonopy.yaml) and the forces in crystals with all atoms shaken at once (shaken.npz). From both follow the forces between three
atoms at a time (package symfc), from these how often two vibrations merge or one splits, and from that the flow of heat (package phono3py). Atoms
farther apart than REACH (Angstrom) do not take part in a collision.

The answer is found twice. The simple solution lets every collision stop its vibration. The exact solution of the Boltzmann equation knows that many
collisions only pass the heat on; it takes much longer. Their ratio hardly depends on the mesh of momenta, so it comes from coarse meshes, and the simple
solution from finer and finer ones, until what they lead to (see limit) stays or MINUTES are over. Numbers go to conduct.json."""

import json
import os
import sys
import time

if __name__ == '__main__':  # before numpy starts its threads
    for name in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ[name] = sys.argv[3] if len(sys.argv) > 3 else '1'

import numpy as np

T = [50, 60, 75, 100, 125, 150, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000]  # K
ROOM = T.index(300)
# How strongly vibrations collide does not depend on the temperature and takes nearly all the time, so absolute zero comes along for nothing
WITH_ZERO = [0, *T]
# Angstrom: a crystal of this size holds the vibrations that are summed
LENGTHS = (20, 28, 40, 56, 80, 112, 160)
ENOUGH = 0.04  # stop when a finer mesh changes the limit at room temperature by less
SAME = 0.01  # the ratio of the two solutions is known when a finer mesh changes it by less
MEMORY = 2e9  # bytes for the matrix of all collisions
LOST = -0.1  # THz: a crystal with slower vibrations than this falls out of its shape
MEV = 4.135667696  # meV of 1 THz
NEVER = 1e-20  # THz: a smaller rate of collisions is a zero with rounding errors


def progress(label, left=1):
    """Shown by Studio. calc.py counted this program as the last of its steps."""
    try:
        with open('progress.json', encoding='utf-8') as f:
            last = json.load(f)
    except (OSError, ValueError):
        last = {'total': 1}
    with open('progress.tmp', 'w', encoding='utf-8') as f:
        json.dump(dict(last, done=last['total'] - left, label=label, time=time.time()), f)
    os.replace('progress.tmp', 'progress.json')
    print(label, flush=True)


def write(out):
    with open('conduct.tmp', 'w', encoding='utf-8') as f:
        json.dump(out, f)
    os.replace('conduct.tmp', 'conduct.json')


def three_atoms(ph, shaken, reach):
    """The forces between two and three atoms that explain the shaken crystals best: a phono3py object."""
    from phono3py import Phono3py

    p = Phono3py(
        ph.unitcell, supercell_matrix=np.diag(shaken['supercell']), primitive_matrix='P', log_level=0
    )
    if np.abs(p.supercell.positions - shaken['positions']).max() > 1e-4:
        raise SystemExit('The atoms of shaken.npz are not in the order of phono3py.')
    p.dataset = {'displacements': shaken['displacements'], 'forces': shaken['forces']}
    p.produce_fc3(fc_calculator='symfc', fc_calculator_options=f'cutoff={reach}')
    return p


def fit(p):
    """Rms force in the shaken crystals (eV/Angstrom), and what is left of it after the springs and after the forces between three atoms."""
    from phono3py.phonon3.fc3 import compact_fc3_to_full_fc3
    from phonopy.harmonic.force_constants import compact_fc_to_full_fc

    u, f = (np.asarray(p.dataset[k]) for k in ('displacements', 'forces'))
    two, three, n = np.array(p.fc2), np.array(p.fc3), len(u[0])
    two = two if len(two) == n else compact_fc_to_full_fc(p.primitive, two)
    three = three if len(three) == n else compact_fc3_to_full_fc3(p.primitive, three)
    springs = f + np.einsum('ijab,njb->nia', two, u)
    # one crystal after the other: all at once needs too much memory
    bent = [np.einsum('ijab,jb->ia', np.einsum('ijkabc,kc->ijab', three, x), x) / 2 for x in u]
    return [float(np.sqrt(np.mean(x**2))) for x in (f, springs, springs + np.array(bent))]


def with_springs(ph, found):
    """The forces between three atoms as found, those between two from the crystals with one displaced atom, where they are more accurate."""
    from phono3py import Phono3py

    p = Phono3py(
        ph.unitcell,
        supercell_matrix=found.supercell_matrix,
        phonon_supercell_matrix=ph.supercell_matrix,
        primitive_matrix='P',
        log_level=0,
    )
    p.fc3, p.fc2 = found.fc3, ph.force_constants
    # which triples lie within REACH: phono3py forgets it with every new fc3, and would then sum all the zeros in every collision
    near = getattr(found, 'fc3_nonzero_indices', None)  # older versions do not know it
    if near is not None:
        p.fc3_nonzero_indices = near
    return p


def halves(ph, shaken, reach):
    """The simple solution at room temperature on a coarse mesh, xx yy zz, from each half of the shaken crystals: what errors of the forces do."""
    n, out = len(shaken['forces']) // 2, []
    for part in (slice(0, n), slice(n, 2 * n)):
        some = dict(shaken, **{k: shaken[k][part] for k in ('displacements', 'forces')})
        p = with_springs(ph, three_atoms(ph, some, reach))
        p.mesh_numbers = float(LENGTHS[0])
        out.append(simple_solution(solve(p, False, [T[ROOM]]), False)[0, :3].tolist())
    return out


def solve(p, exact, temperatures=T):
    """The solution of phono3py on the present mesh."""
    p.init_phph_interaction()
    p.run_thermal_conductivity(is_LBTE=exact, temperatures=temperatures, is_isotope=True)
    return p.thermal_conductivity


def rates(k):
    """How often every vibration collides, as half the width of its line, THz [temperature, momentum, band]. 0 for one that finds no partner on this mesh."""
    rate = np.array(k.gamma)[0] + np.array(k.gamma_isotope)[0]
    return np.where(rate > NEVER, rate, 0)


def lifetimes(k, i):
    """Mean time between the collisions of every vibration at temperature number i, ps; 0 for one that never collides."""
    rate = rates(k)[i]
    return np.where(rate > 0, 1 / (4 * np.pi * np.where(rate > 0, rate, 1)), 0)


def simple_solution(k, exact):
    """xx yy zz yz xz xy at every temperature, W/(m K). phono3py leaves out vibrations without any collision, but not those whose zero carries a
    rounding error: a single one of them conducts 1e30 W/(m K)."""
    parts = np.array(k.mode_kappa_RTA if exact else k.mode_kappa)[0]
    return np.where(rates(k)[..., None] > 0, parts, 0).sum((1, 2)) / np.prod(k.mesh_numbers)


def modes(k):
    """Every vibration: energy, time between collisions at room temperature and at absolute zero, way between them, its share of the flow of heat.
    k: the simple solution at the temperatures WITH_ZERO."""
    room = WITH_ZERO.index(300)
    life = lifetimes(k, room)
    part = np.where(life[..., None] > 0, np.array(k.mode_kappa)[0, room][:, :, :3], 0)
    way = np.linalg.norm(np.array(k.group_velocities), axis=2) * life / 10  # nm
    e = np.array(k.frequencies) * MEV
    return {
        'e_meV': e.ravel().round(4).tolist(),
        'time_ps': life.ravel().round(5).tolist(),
        'cold_ps': lifetimes(k, 0).ravel().round(5).tolist(),
        'path_nm': way.ravel().round(5).tolist(),
        'share': (part.reshape(-1, 3) / np.maximum(part.sum((0, 1)), 1e-30))
        .round(9)
        .tolist(),  # along x, y, z
        'weight': np.repeat(np.array(k.grid_weights), e.shape[1]).tolist(),
    }


def corrected(simple, ratio):
    """The simple solution xx yy zz yz xz xy, turned into the exact one with the ratios along x, y, z; a tensor stays a tensor."""
    s = np.sqrt(ratio)
    return simple * np.concatenate([ratio, s[:, [1, 0, 0]] * s[:, [2, 2, 1]]], axis=1)


def usable(ratio):
    """Whether an exact solution can be true. Collisions only ever slow the flow down, so it must be positive in every direction and at every
    temperature. With few collisions on a coarse mesh the matrix of them can turn out otherwise, and the solution is worthless."""
    ratio = np.asarray(ratio, float)
    return bool(np.isfinite(ratio).all() and (ratio > 0).all())


def conductivity(simple, ratios):
    """[mesh, temperature, component], W/(m K): the simple solutions of all meshes with what the exact solutions of the first ones say. A mesh
    without a usable one gets the ratio of the closest coarser mesh, or else of the next finer one. Without any the simple solution has to do."""
    good = [i for i, r in enumerate(ratios) if usable(r)]
    out = []
    for i, s in enumerate(simple):
        nearest = max((j for j in good if j <= i), default=good[0] if good else None)
        out.append(np.array(s) if nearest is None else corrected(np.array(s), np.array(ratios[nearest])))
    return np.array(out)


def limit(meshes, kappa):
    """What the conductivity becomes on an infinitely fine mesh, and its error, from the last two meshes. kappa[mesh][temperature][component].

    A mesh leaves out the longest waves, those with momenta below half its step. Each piece of momentum below that carries the same heat, because
    the lifetime of a long wave grows with the square of its length. So what is missing falls with the step, and two meshes give the rest: in a model
    of silicon it is 14 % for 18 x 18 x 18 momenta, and the limit is right within 2 %."""
    kappa = np.asarray(kappa)
    n = [float(np.prod(m)) ** (1 / 3) for m in meshes]
    known = [i for i in range(len(n) - 1) if n[-1] > 1.2 * n[i]]
    if not known:
        return kappa[-1], None
    i = known[-1]
    step = (kappa[-1] - kappa[i]) / (n[-1] / n[i] - 1)
    return kappa[-1] + step, np.maximum(np.abs(step), np.abs(kappa[-1] - kappa[i])) / 2


def main(reach, minutes):
    import phonopy
    from phonopy.phonon.grid import get_ir_grid_points

    start = time.time()
    ph = phonopy.load('phonopy.yaml', log_level=0, primitive_matrix='P', symmetrize_fc=False)
    shaken = dict(np.load('shaken.npz'))
    ph.run_mesh([8, 8, 8], is_gamma_center=True)
    slowest = float(np.min(ph.mesh.frequencies))
    out = {'snapshots': len(shaken['forces']), 'reach': reach, 'slowest_meV': slowest * MEV, 'T': T}
    if slowest < LOST:
        write(dict(out, lost=True))
        progress('The crystal does not hold its shape, so there is no flow of heat to compute', left=0)
        return
    progress('Forces between three atoms')
    found = three_atoms(ph, shaken, reach)
    out['fit'] = fit(found)
    if len(shaken['forces']) >= 4:
        out['halves'] = halves(ph, shaken, reach)
    p = with_springs(ph, found)

    out.update(meshes=[], simple=[], ratio=[], kappa=[])
    took, settled = {}, False

    def affordable(exact):
        """Whether the time allows the next mesh. Collisions grow with the square of the number of momenta, the matrix of all of them faster."""
        if exact not in took:
            return True
        n, seconds = took[exact]
        more = (
            1.5 if exact else 1
        )  # after the exact solution the simple one follows, for the list of vibrations
        return time.time() - start + more * seconds * (points / n) ** (2.6 if exact else 1.8) < 60 * minutes

    for length in LENGTHS:
        p.mesh_numbers = float(length)
        mesh, points = [int(n) for n in p.mesh_numbers], int(np.prod(p.mesh_numbers))
        if out['meshes'] and mesh == out['meshes'][-1]:
            continue
        different = len(get_ir_grid_points(p.grid)[0])  # momenta that no symmetry turns into each other
        matrix = (different * 9 * len(ph.primitive)) ** 2 * 8 * len(T)
        exact = not settled and matrix < MEMORY and affordable(True)
        if not (exact or affordable(False)):
            break
        progress(f'Collisions of the vibrations on {" x ".join(map(str, mesh))} momenta')
        begun = time.time()
        k, whole = solve(p, exact, T if exact else WITH_ZERO), exact
        took[exact] = points, time.time() - begun
        simple = simple_solution(k, exact)[-len(T) :]
        if exact:
            out['ratio'].append((np.array(k.kappa)[0][:, :3] / simple[:, :3]).tolist())
            last = out['ratio'][-2:]
            settled = (
                len(last) == 2 and all(map(usable, last)) and np.abs(np.subtract(*last)[ROOM]).max() < SAME
            )
        out['meshes'].append(mesh)
        out['simple'].append(simple.tolist())
        out['kappa'] = conductivity(out['simple'], out['ratio']).tolist()
        write(out)
        if len(out['kappa']) > 2:
            new, old = (
                limit(out['meshes'][:n], out['kappa'][:n])[0][ROOM][:3]
                for n in (len(out['kappa']), len(out['kappa']) - 1)
            )
            if np.abs(new - old).max() < ENOUGH * np.abs(new).max():
                break
    p.mesh_numbers = out['meshes'][-1]
    if whole:  # the vibrations are listed with the simple solution
        progress('The life of every vibration')
        k = solve(p, False, WITH_ZERO)
    out['modes'] = modes(k)
    out['seconds'] = round(time.time() - start, 1)
    write(out)
    progress('Finished', left=0)


if __name__ == '__main__':
    main(float(sys.argv[1]), float(sys.argv[2]))
