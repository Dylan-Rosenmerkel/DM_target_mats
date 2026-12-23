"""GPAW job script for topological invariants of non-magnetic insulators, with spin-orbit coupling.

Two independent routes. With a centre of inversion: the parity of the filled states at the momenta that are their own opposite
(Fu and Kane, Phys. Rev. B 76, 045302 (2007)), which also gives the Z4 index (Khalaf et al., Phys. Rev. X 8, 031070 (2018)).
For any crystal: how the centres of the Wannier functions move across half the Brillouin zone (Soluyanov and Vanderbilt,
Phys. Rev. B 83, 235401 (2011)).

topology() returns the part of calc.py that follows the shared header (see gpaw.py)."""

import numpy as np

from .. import structures as S
from .gpaw_gw import SPIN_ORBIT


def layer_axis(s, kpts):
    """The direction with empty space of a single layer sampled by one k-point along it, or None for a crystal."""
    axis = S.vacuum_axis(S.from_dict(s))
    return axis if axis is not None and int(kpts[axis]) == 1 else None


def centred(s):
    """The structure with a centre of inversion at the origin, if it has one: parities are then +1 or -1 without a phase."""
    c = S.inversion_centre(S.from_dict(s))
    if c is None:
        return s
    return dict(s, atoms=[[a[0], *((np.array(a[1:4], float) - c) % 1).tolist(), *a[4:]] for a in s['atoms']])


SETUP = """
# ---- with spin-orbit coupling: energies on the whole grid
nocc = int(round(nel))                                        # filled states once spin is counted
if nocc % 2:
    raise ValueError('an odd number of electrons per cell: this is a metal, and the invariants are not defined')
BZ = calc.get_bz_k_points()
H = spin_orbit(calc, NUSE)
eb = np.array([e[0, i, :NUSE] for i in calc.wfs.kd.bz2ibz_k])
E = np.linalg.eigvalsh(H + np.array([np.diag(np.repeat(x, 2)) for x in eb]))
apart = E[:, nocc] - E[:, nocc - 1]
out = {'layer': LAYER, 'direct_gap': float(apart.min()), 'k_direct_gap': BZ[int(np.argmin(apart))].tolist(),
       'gap': float(E[:, nocc].min() - E[:, nocc - 1].max())}
save(gap_scalar=gap, gap=edges(E[None], BZ, nel, fermi_level(calc), 1))
"""

PARITY = '''
# ---- route 1: parities at the momenta that are their own opposite, k = -k
def inversion(ik):
    """How inversion acts on the bands at k-point ik: P psi_n = sum_m psi_m D[m, n]. The smooth waves transform like the full ones."""
    u = [calc.get_pseudo_wave_function(band=n, kpt=ik, periodic=True) for n in range(NUSE)]
    D = np.empty((NUSE, NUSE), complex)
    if world.rank == 0:
        u = np.array(u)
        r = np.stack(np.meshgrid(*[np.arange(n) / n for n in u.shape[1:]], indexing='ij'), -1)
        back = np.ix_(*[-np.arange(n) % n for n in u.shape[1:]])                            # the grid point at -r
        phase = np.exp(-2j * np.pi * (r @ np.round(2 * k[ik])))
        mirrored = np.array([x[back] * phase for x in u]).reshape(NUSE, -1)
        D[:] = np.linalg.lstsq(u.reshape(NUSE, -1).T, mirrored.T, rcond=None)[0]
    world.broadcast(D, 0)
    return D


def levels(bands, coupling, D):
    """Energies of the states with spin, the parity of each, and how close the parities of the filled ones are to +1 or -1."""
    energy, c = np.linalg.eigh(np.diag(np.repeat(bands, 2)) + coupling)
    P = np.kron(D, np.eye(2))
    q = np.linalg.eigvals(c[:, :nocc].conj().T @ P @ c[:, :nocc])
    parity = np.zeros(len(energy))
    first = 0
    for n in range(1, len(energy) + 1):                       # states of equal energy are mixed: sort them out together
        if n == len(energy) or energy[n] - energy[n - 1] > 2e-3:
            Q = c[:, first:n].conj().T @ P @ c[:, first:n]
            parity[first:n] = np.linalg.eigvalsh((Q + Q.conj().T) / 2)
            first = n
    return energy, np.sign(parity), int(round((nocc - q.real.sum()) / 2)), float(np.abs(q).min())


progress(1, STEPS, 'Parities of the filled states')
own = [K for K, q in enumerate(BZ) if np.allclose(2 * q, np.round(2 * q), atol=1e-6) and (LAYER is None or abs(q[LAYER]) < 1e-6)]
if len(own) != (8 if LAYER is None else 4):
    raise ValueError('the k-point grid must have even numbers, so that it holds every momentum with k = -k')
kd = calc.wfs.kd
points, STRENGTH = {}, [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5]
for ik in sorted({int(kd.bz2ibz_k[K]) for K in own}):
    D, coupling = inversion(ik), H[kd.ibz2bz_k[ik]]
    energy, parity, odd, pure = levels(e[0, ik, :NUSE], coupling, D)
    # the smallest shift that would exchange a filled and an empty pair of opposite parity, and so change the sign of this point
    flip = [energy[j] - energy[i] for i in range(max(0, nocc - 20), nocc, 2) for j in range(nocc, min(len(energy), nocc + 20), 2) if parity[i] != parity[j]]
    sweep = []
    for x in STRENGTH:
        a = levels(e[0, ik, :NUSE], x * coupling, D)
        sweep.append([float(a[0][nocc] - a[0][nocc - 1]), a[2]])
    near = range(max(0, nocc - 8), min(len(energy), nocc + 8), 2)
    points[ik] = {'odd': odd, 'sign': -1 if (odd // 2) % 2 else 1, 'pure': pure, 'gap': float(energy[nocc] - energy[nocc - 1]), 'flip': float(min(flip)) if flip else None,
                  'levels': [[float(energy[i] - energy[nocc - 1]), int(parity[i])] for i in near], 'sweep': sweep}
trim = [dict(points[int(kd.bz2ibz_k[K])], k=np.round(BZ[K] % 1, 6).tolist(), kind=int(kd.bz2ibz_k[K])) for K in own]


def product(signs):
    return int(np.prod(signs) < 0)


out.update(points=trim, strength=STRENGTH, nu=[product([t['sign'] for t in trim])], inversion=True)
if LAYER is None:
    out['nu'] += [product([t['sign'] for t in trim if abs(t['k'][i] - 0.5) < 1e-6]) for i in range(3)]
    out['z4'] = int(round(sum(nocc - 2 * t['odd'] for t in trim) / 4)) % 4
out['nu_strength'] = [product([-1 if (t['sweep'][i][1] // 2) % 2 else 1 for t in trim]) for i in range(len(STRENGTH))]
save(topology=out)
'''

FLOW = '''
# ---- route 2: centres of the Wannier functions along one direction, followed across half of a plane in the Brillouin zone
from gpaw.mpi import serial_comm

spos = atoms.get_scaled_positions()
own_atom = np.repeat(np.arange(len(atoms)), [setup.ni for setup in calc.setups])
dO = np.zeros((len(own_atom), len(own_atom)))                 # PAW part of the overlaps, one block per atom
for a, setup in enumerate(calc.setups):
    dO[np.ix_(own_atom == a, own_atom == a)] = setup.dO_ii
calc.write('ground.gpw')
world.barrier()
alone = GPAW('ground.gpw', txt=None, communicator=serial_comm)


def centres(lines, loop):
    """Wannier centres (fractions of the cell) for lines of k-points along the direction `loop`: lines[line, point, 3].
    Also the smallest gap on the way, and the smallest overlap between neighbouring points (1: the states hardly change).
    Every core works on lines of its own."""
    n = lines.shape[1]
    mine = list(range(world.rank, len(lines), world.size))
    found, least, overlap = np.zeros((len(lines), nocc)), np.inf, 1.0
    if mine:
        b = alone.fixed_density(kpts=lines[mine].reshape(-1, 3), symmetry='off', nbands=NFLOW + 8, convergence={'bands': NFLOW, 'eigenstates': 1e-5}, txt=None)
        H = spin_orbit(b, NFLOW)
    step = np.eye(3)[loop]
    glue = dO * np.exp(-2j * np.pi * (spos[own_atom] @ step) / n)
    for i, line in enumerate(mine):
        W, before = np.eye(nocc), None
        for j in range(n):
            q = i * n + j
            u = np.array([b.get_pseudo_wave_function(band=m, kpt=q, periodic=True) for m in range(NFLOW)])
            energy, c = np.linalg.eigh(H[q] + np.diag(np.repeat(b.get_eigenvalues(kpt=q)[:NFLOW], 2)))
            least = min(least, energy[nocc] - energy[nocc - 1])
            volume, P, c = atoms.get_volume() / u[0].size, b.wfs.collect_projections(q, 0)[:NFLOW], c[:, :nocc]
            now = [u.reshape(NFLOW, -1), P, c]
            if j == 0:                                        # the line closes on its first point, moved by a reciprocal vector
                r = np.stack(np.meshgrid(*[np.arange(m) / m for m in u.shape[1:]], indexing='ij'), -1)
                end = [(u * np.exp(-2j * np.pi * (r @ step))).reshape(NFLOW, -1), P, c]
            for left, right in ([(before, now)] if j else []) + ([(now, end)] if j == n - 1 else []):
                M = left[0].conj() @ right[0].T * volume + left[1].conj() @ glue @ right[1].T
                a, s, d = np.linalg.svd(left[2].conj().T @ np.kron(M, np.eye(2)) @ right[2])
                W, overlap = W @ a @ d, min(overlap, s.min())
            before = now
        found[line] = np.sort(np.angle(np.linalg.eigvals(W)) / (2 * np.pi) % 1)
    world.sum(found)
    return found, float(world.min_scalar(least)), float(world.min_scalar(overlap))


def widest(x):
    """Middle and width of the widest space between the centres on the circle 0 ... 1."""
    d = np.diff(np.r_[x, x[0] + 1])
    return float((x[d.argmax()] + d.max() / 2) % 1), float(d.max())


def plane(axis, value, label):
    """Follow the centres on the plane k[axis] = value. The index is odd if the widest space jumps over an odd number of centres."""
    rest = [i for i in range(3) if i != axis]
    loop = min(rest, key=lambda i: atoms.cell.reciprocal().lengths()[i])        # lines along the shorter reciprocal vector
    move = sum(rest) - loop
    n = max(8, int(np.ceil(2 * np.pi * atoms.cell.reciprocal().lengths()[loop] / SPACING)))
    X, gap, overlap, todo = {}, np.inf, 1.0, np.linspace(0, 0.5, 9)
    for turn in range(5):
        lines = np.zeros((len(todo), n, 3))
        lines[:, :, axis], lines[:, :, move], lines[:, :, loop] = value, todo[:, None], np.arange(n) / n
        new, g, s = centres(lines, loop)
        X.update(zip(todo.tolist(), new))
        gap, overlap = min(gap, g), min(overlap, s)
        at = sorted(X)
        room = [np.abs((X[b] - widest(X[a])[0] + 0.5) % 1 - 0.5).min() / widest(X[a])[1] for a, b in zip(at, at[1:])]
        todo = np.array([(a + b) / 2 for a, b, r in zip(at, at[1:], room) if r < 0.2])      # a centre came close to the middle: look closer
        if not len(todo):
            break
    jumps = 0
    for a, b in zip(at, at[1:]):
        low, high = sorted((widest(X[a])[0], widest(X[b])[0]))
        jumps += int(((X[b] > low) & (X[b] < high)).sum())
    return {'axis': axis, 'value': value, 'along': loop, 'across': move, 'k': at, 'centres': [X[a].tolist() for a in at], 'odd': jumps % 2, 'gap': gap, 'overlap': overlap,
            'room': float(min(room)), 'lines': n}


out.setdefault('inversion', False)
out['planes'] = []
todo = [(LAYER, 0.0)] if LAYER is not None else [(2, 0.0), (0, 0.5), (1, 0.5), (2, 0.5)]
for i, (axis, value) in enumerate(todo):
    progress(STEPS - len(todo) + i, STEPS, f'Following the Wannier centres, plane {i + 1} of {len(todo)}')
    out['planes'].append(plane(axis, value, i))
    save(topology=out)
odd = [x['odd'] for x in out['planes']]
flow = odd if LAYER is not None else [(odd[0] + odd[3]) % 2, *odd[1:]]
out['nu_flow'] = flow
out.setdefault('nu', flow)
save(topology=out)
'''


def topology(p, s, o, f, c):
    kpts = [int(x) for x in p['kpts']]
    layer = layer_axis(s, kpts)
    parity = S.inversion_centre(S.from_dict(s)) is not None and o.get('route') != 'flow'
    flow = not parity or o.get('route') == 'both'
    steps = 1 + parity + flow * (1 if layer is not None else 4)
    settings = (
        f'\n\n# ---- topology settings\nLAYER = {layer}                                 # direction with empty space of a single layer; None: a crystal\n'
        f'STEPS = {steps}\nNUSE = int(np.ceil(nel / 2)) + {c["nsoc"] - 6}                   # bands that take part in the spin-orbit coupling\n'
    )
    if flow:
        settings += (
            f'NFLOW = int(np.ceil(nel / 2)) + {max(16, c["nsoc"] // 2)}                  # the same for the lines of k-points\n'
            f'SPACING = {float(o.get("spacing") or 0.15):g}                             # largest step along a line, 1/Angstrom\n'
        )
    text = c['ground'](str(steps), forces=False) + settings + SPIN_ORBIT + SETUP
    return text + (PARITY if parity else '') + (FLOW if flow else '')
