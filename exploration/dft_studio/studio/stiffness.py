"""How stiff a crystal is along every direction: Young's modulus, shear, squeezing under pressure and sound, from the 6 x 6 matrix of elastic constants.

With the compliance S = 1/C as a tensor and a unit vector n:
    Young's modulus            1 / E = S_ijkl n_i n_j n_k n_l
    shortening under pressure      b = S_ijkk n_i n_j                       (its sum over three perpendicular directions is 1 / K)
    shear of planes normal to n 1/G(m) = 4 S_ijkl n_i m_j n_k m_l,  m in the plane; the softest and stiffest m are eigenvectors of a 2 x 2 matrix
    sound                    rho v^2 = eigenvalues of C_ijkl n_j n_l"""

import itertools
import os

import numpy as np

from .files import read_json

VOIGT = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
RINGS, STEPS = 46, 90  # directions from pole to pole and around


def tensor(M, compliance=False):
    """The 6 x 6 matrix as a tensor [3, 3, 3, 3]. The matrix of a compliance holds the shears twice."""
    T = np.empty((3, 3, 3, 3))
    for a, (i, j) in enumerate(VOIGT):
        for b, (k, l) in enumerate(VOIGT):
            x = M[a][b] / ((1 + (a > 2)) * (1 + (b > 2)) if compliance else 1)
            for p, q in ((i, j), (j, i)):
                T[p, q, k, l] = T[p, q, l, k] = x
    return T


def directions():
    """Unit vectors [RINGS + 1, STEPS + 1, 3]; the last of a ring repeats its first."""
    t, p = np.linspace(0, np.pi, RINGS + 1), np.linspace(0, 2 * np.pi, STEPS + 1)
    return np.stack(
        [
            np.outer(np.sin(t), np.cos(p)),
            np.outer(np.sin(t), np.sin(p)),
            np.outer(np.cos(t), np.ones_like(p)),
        ],
        -1,
    )


def along(C, density, n):
    """Everything above for unit vectors n[..., 3]. C in GPa, density in kg/m^3 -> {name: values}: moduli in GPa, shortening in 1/TPa, sound in km/s."""
    C = np.array(C, float)
    S, stiff = tensor(np.linalg.inv(C), True), tensor(C)
    young = 1 / np.einsum('ijkl,...i,...j,...k,...l', S, n, n, n, n)
    press = 1000 * np.einsum('ijkk,...i,...j', S, n, n)
    sound = np.linalg.eigvalsh(np.einsum('ijkl,...j,...l->...ik', stiff, n, n))
    sound = np.sqrt(np.maximum(sound, 0) * 1e9 / density) / 1000
    # two unit vectors in the plane normal to n
    other = np.where(np.abs(n[..., :1]) < 0.8, [1.0, 0, 0], [0, 1.0, 0])
    u = np.cross(n, other)
    u /= np.linalg.norm(u, axis=-1, keepdims=True)
    m = np.stack([u, np.cross(n, u)], -2)
    ways = 4 * np.einsum('ijkl,...i,...aj,...k,...bl->...ab', S, n, m, n, m)
    soft = np.linalg.eigvalsh(ways)
    return {
        'young': young,
        'shear_min': 1 / soft[..., 1],
        'shear_max': 1 / soft[..., 0],
        'squeeze': press,
        'fast': sound[..., 2],
        'slow': sound[..., 0],
    }


SHOWN = {  # name, unit, what it says
    'young': ("Young's modulus", 'GPa', 'Pull along a direction: the longer the body reaches that way, the harder the crystal is to stretch.'),
    'shear_min': ('Softest shear', 'GPa', 'Slide planes that face this way over each other, along their easiest direction. Crystals glide where this is small.'),
    'squeeze': ('Shortening under pressure', '1/TPa', 'How much a length in this direction shrinks when the crystal is pressed evenly from all sides. Large across the layers of a layered crystal.'),
    'fast': ('Fastest sound', 'km/s', 'Compression waves. Heat and phonons made by dark matter travel at this speed at most.'),
    'slow': ('Slowest sound', 'km/s', 'The softer of the two shear waves.'),
}  # fmt: skip


def extremes(value, n, v, axes):
    """Where the values v at the unit vectors n are smallest and largest: {low, high: {value, along}}. value(n) works them out for other vectors; axes:
    of the conventional cell, Cartesian rows. The direction gets its simplest name [uvw] if no other on the grid beats it."""
    hkl = np.array([u for u in itertools.product(range(-3, 4), repeat=3) if any(u) and np.gcd.reduce(u) == 1])
    named = hkl @ axes
    named = value(named / np.linalg.norm(named, axis=1, keepdims=True))
    out = {}
    for end, sign in (('low', -1), ('high', 1)):
        i = np.unravel_index((sign * v).argmax(), v.shape)
        best = v[i]
        good = np.flatnonzero(sign * (named - best) >= -1e-4 * abs(best))
        if len(good):
            j = min(good, key=lambda k: (np.abs(hkl[k]).sum(), (hkl[k] < 0).sum(), *-hkl[k]))
            best = max(best, named[j]) if sign > 0 else min(best, named[j])
            name = '[' + ''.join(f'{x}' if x >= 0 else f'{-x}\u0305' for x in hkl[j]) + ']'
        else:
            name = '(' + ', '.join(f'{x:.2f}' for x in n[i] + 0.0) + ')'
        out[end] = {'value': float(best), 'along': name}
    return out


def view(folder):
    """The bodies for the 3D view of a finished run: {kinds: [{id, name, unit, text, values[ring][step], low, high}], rings, steps, axes}."""
    from . import analysis, plasmons
    from . import structures as S

    job, r = (read_json(os.path.join(folder, f)) for f in ('job.json', 'results.json'))
    at = S.from_dict(job['structure'])
    E = analysis.elastic(r['elastic_raw'], at)
    if not E or not E['stable']:
        raise ValueError(
            'These elastic constants do not describe a stable crystal, so there is nothing to draw.'
        )
    if E.get('layer'):
        raise ValueError(
            'These bodies are drawn for crystals. A layer has its stiffness within the plane only.'
        )
    axes = plasmons.conventional(at) @ at.cell[:]
    n = directions()
    x = along(E['C'], E['density'], n)
    kinds = []
    for k, (name, unit, text) in SHOWN.items():
        v = x[k]
        kinds.append(
            {
                'id': k,
                'name': name,
                'unit': unit,
                'text': text,
                'values': [[float(f'{y:.4g}') for y in ring] for ring in v],
                **extremes(lambda q, k=k: along(E['C'], E['density'], q)[k], n, v, axes),
            }
        )
    return {'kinds': kinds, 'rings': RINGS, 'steps': STEPS, 'axes': np.round(axes, 5).tolist()}
