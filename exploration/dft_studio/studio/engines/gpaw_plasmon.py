"""GPAW job script for plasmons: the loss function at long wavelength and along straight lines of growing momentum. It shares the response of
gpaw_excited.py; what the spectra mean is decided in studio/plasmons.py."""

import math

import numpy as np

from .. import plasmons
from .. import structures as S
from . import gpaw_excited as X

QMAX = 3.0  # 1/A: no plasmon lives beyond

LINES = """
# ---- the same at growing momentum, along straight lines through the points of the k-point grid. Beyond the edge of the zone q + G continues them
LINES = {lines}          # name: reciprocal cell vectors to add up, number of steps to the end of this vector
QMAX = {qmax:g}                            # per Angstrom
TRUNCATION = {truncation!r}                      # '2D': a single layer, whose copies above and below must not take part
b = 2 * np.pi * np.linalg.inv(atoms.cell[:]).T
names = [n for n in KERNELS if n in ('RPA', 'ALDA')]
todo, lines, done = sum(n // 2 for _, _, n in LINES), [], 0
for name, d, n in LINES:
    line = {{'name': name, 'step': d, 'q': [], 'loss': {{k: [] for k in names}}}}
    unit = np.array(d) @ b / np.linalg.norm(np.array(d) @ b)
    for j in range(1, n // 2 + 1):
        progress(2 + done, STEPS, f'Loss function at momentum {{done + 1}} of {{todo}}')
        chi0 = df.get_chi0([j * x / n for x in d])
        Q = chi0.qpd.get_reciprocal_vectors(add_q=True) / 0.529177210903
        on = np.flatnonzero((np.linalg.norm(Q - np.outer(Q @ unit, unit), axis=1) < 1e-6) & (abs(Q @ unit) < QMAX))
        new = []
        for i in on:
            q = float(abs(Q[i] @ unit))
            if not any(abs(q - x) < 1e-6 for x in line['q']):   # at the edge of the zone q and -q both appear
                new.append(i)
                line['q'].append(q)
        for k in names:
            loss = -respond(chi0, k, truncation=TRUNCATION).imag[:, new]
            if TRUNCATION:                 # per layer instead of per cell: the potential of a charged sheet is 2 pi / q
                qL = np.array(line['q'][len(line['q']) - len(new):]) * {height:.8f}
                loss *= qL / (2 * (1 - np.exp(-qL / 2)))
            line['loss'][k] += np.round(loss.T, 6).tolist()
        done += 1
        save(plasmon={{'lines': lines + [line]}})
    lines.append(line)
"""


def plan(p, s, o):
    """[(name, direction, steps)]: the lines of a run."""
    out = []
    for d, name in plasmons.directions(S.from_dict(s), None):
        n = math.gcd(*[int(p['kpts'][i]) for i in range(3) if d[i]])  # every step must join two k-points
        if n > 1:
            out.append((name, d.tolist(), n))
    return out[: max(1, min(3, int(o.get('lines') or 2)))]


def plasmon(p, s, o, f, c):
    from .gpaw import _cubic

    flat = S.vacuum_axis(S.from_dict(s))
    eta, top = float(o.get('eta') or 0.2), float(o.get('omegamax') or 60)
    ecut, omega2, memory = X.response_size(s, o, eta, top, False)
    q = math.sqrt(ecut / X.PLANE)
    lines = plan(p, s, o)
    cell = np.array(s['cell'], float)
    height = (
        1.0
        if flat is None
        else abs(np.linalg.det(cell)) / np.linalg.norm(np.cross(cell[flat - 1], cell[flat - 2]))
    )
    text = (
        ''
        if flat is None
        else f'atoms.pbc = {[i != flat for i in range(3)]}   # one layer: at finite momentum it must not feel the copies of it above and below\n'
    )
    text += c['ground']('1', forces=False)
    text += f'\n\nNBANDS, STEPS = {c["nbands"]}, {2 + sum(n // 2 for _, _, n in lines)}\n'
    text += X.RESPONSE.format(
        kernels=['RPA', 'ALDA'],
        scissor='SCISSOR = 0',
        eta=eta,
        omegamax=top,
        omega2=omega2,
        nblocks='world.size' if memory > 0.8 else 1,
        memory=memory,
        ecut=ecut,
        qmax=q,
        qkev=q * 1.97327,
        molecule=False,
        alpha=0.0,
        axes=['x'] if _cubic(s) else ['x', 'y', 'z'],
    )
    return text + LINES.format(
        lines=lines, qmax=min(QMAX, q), truncation=None if flat is None else '2D', height=height
    )
