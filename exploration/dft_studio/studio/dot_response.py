"""What a quantum dot takes from a passing particle: the steps between its levels at finite momentum, as a loss function for the Rate Lab (dm.py).

A particle that hands over the momentum q and the energy w lifts an electron from the level i to the empty level f with the probability |<f| exp(i q r) |i>|^2.
In a dot of volume V these steps make the loss function

    W0(q, w) = (4 pi^2 e^2 / q^2 V)  sum_if |<f| exp(i q r) |i>|^2  delta(w - w_f + w_i),        e^2 = 14.4 eV A,

averaged over the directions of q. The run computes the matrix elements with the full waves around the nuclei (engines/gpaw_dots.py). The other electrons of the
dot move too and weaken the push: W = W0 / eps(q)^2, with the model dielectric function of the crystal that the dot was cut from (Cappellini et al., PRB 47,
9892 (1993)). In a small dot fewer electrons can do that, so the rate comes out too low rather than too high.

The levels of a run end at some energy. Above it one oscillator stands for the dot, as in dm.estimate()."""

import math

import numpy as np

from dmtargets import constants as C

from . import structures as S
from .response import HBARC, bilinear

E2 = 14.3996448  # e^2 in eV A
KINETIC = 7.61996424  # hbar^2 / m_e in eV A^2
WIDTH = 0.05  # eV: the width of a line of light absorption in the picture and for absorbed dark matter


def screening(q, density, eps):
    """Static dielectric function of a semiconductor at the momentum q (1/A). density: outer electrons per A^3; eps: its value at zero momentum."""
    q = np.asarray(q, float)
    bohr = KINETIC / E2
    fermi = (3 * math.pi**2 * density) ** (1 / 3)
    thomas = 4 * fermi / (math.pi * bohr)  # the square of the Thomas-Fermi wave number
    plasma = 4 * math.pi * E2 * KINETIC * density  # the square of the plasma energy
    return 1 + 1 / (1 / (eps - 1) + 1.563 * q**2 / thomas + (KINETIC * q**2) ** 2 / (4 * plasma))


def body(job):
    """(volume in A^3 that the atoms of the dot take up in the crystal, its density in g/cm^3 with everything that closes the surface)"""
    crystal, at = S.from_dict(job['extra']['crystal']), S.from_dict(job['structure'])
    volume = job['extra']['info']['inner'] * crystal.get_volume() / len(crystal)
    return volume, at.get_masses().sum() * 1.66053907 / volume


def bare(job, x):
    """(q in 1/A, w in eV, W0[q, w]) from what the run stored: `square`, the sum over all steps of |<f|exp(iqr)|i>|^2 / q^2 in A^2, in slices of `step` eV."""
    w = (x['first'] + np.arange(len(x['square'][0]))) * x['step']
    W = 4 * math.pi**2 * E2 / body(job)[0] * np.array(x['square']) / x['step']
    use = w < x['complete']
    return np.array(x['q']), w[use], W[:, use]


def picture(job, x):
    """W0 on an even grid for the page of the run: momentum in keV, energy in eV. reach: the largest energy (eV) that dark matter of our galaxy can hand over with
    each keV of momentum, however heavy it is."""
    q, w, W = bare(job, x)
    even, grid = np.linspace(0, 4, 61), np.arange(max(0, w[0] - 0.5), x['complete'], WIDTH)
    line = np.exp(-0.5 * ((grid[:, None] - w) / WIDTH) ** 2) * x['step'] / (WIDTH * math.sqrt(2 * math.pi))
    wide = W @ line.T
    z = np.array([np.interp(even, q, row) for row in wide.T]).T
    return {
        'q': np.round(even * HBARC / 1000, 5).tolist(),
        'w': np.round(grid, 4).tolist(),
        'z': np.round(z, 5).tolist(),
        'reach': 1000 * (C.vE + C.vesc),
    }


def source(job, r, estimate, electrons, eps=None):
    """The response of a single dot as the Rate Lab wants it. estimate: dm.estimate; electrons: outer electrons of the dot; eps: dielectric constant of the
    crystal, by default from the rule of Moss with its gap, the measured one if it is known."""
    x, info = r['dots']['momentum'], job['extra']['info']
    volume, density = body(job)
    crystal = r['dots']['crystal'].get('gap_soc') or r['dots']['crystal']['gap']
    wide = info.get('gap_exp') or crystal.get('gap') or 0.05
    eps = eps or max(1.5, math.sqrt(95.0 / max(wide, 0.05)))
    gap = r['gap_soc' if x.get('soc') else 'gap'].get('gap') or 0.0
    q, w, W0 = bare(job, x)
    # the first step lies at the gap itself, where the integrals over the energy begin: it moves up by a slice or two, so that they take in all of it
    start = max(0, math.ceil(gap / x['step'] - 1e-6) + 1 - x['first'])
    W0[:, start] += W0[:, :start].sum(axis=1)
    W0[:, :start] = 0
    above = estimate(gap, density, electrons, volume, eps)
    end = float(x['complete'])
    # bands of light: every line gets a width, and nothing falls below the gap
    line = np.exp(-0.5 * ((w[:, None] - w) / WIDTH) ** 2)
    light = W0[0] @ (line / line.sum(axis=0)).T
    high = above['w0'] > end
    inside = bilinear(np.r_[0, q] * HBARC, w, np.vstack([W0[:1], W0]))

    def loss(k, e):
        k, e = np.broadcast_arrays(np.asarray(k, float), np.asarray(e, float))
        dressed = inside(k, e) / screening(k / HBARC, electrons / volume, eps) ** 2
        return np.where(e < end, dressed, above['W'](k, e))

    return {
        'W': loss,
        'gap': gap,
        'density': density,
        'name': job['name'],
        'w0': np.r_[w, above['w0'][high]],
        'elf0': np.r_[light / eps**2, above['elf0'][high]],
        'eps2': np.r_[light, above['eps2'][high]],
        'grid': np.r_[w, above['w0'][high][::4]],
        'full': True,
        'complete': end,
        'eps_inf': eps,
        'quality': f'Computed from the levels of this dot at every momentum, for energies up to {end:.1f} eV; screened with a model of the crystal (dielectric constant {eps:.1f}). '
        f'Above {end:.1f} eV one oscillator stands for the dot. Rates are per kg of dots, without what lies between them.',
    }
