"""Rules for GPAW where there are hardly any electrons: around molecules, layers and dots, and in pores. A job whose functional needs them gets a copy
of this file (thin.py) and calls steady().

Density n, its slope and the kinetic energy density t are interpolated between grids, and far from the atoms only rounding errors and ripples are left.
What a functional makes of them depends on its kind.

Exchange that grows with the slope without end (B88 in BLYP and B3LYP, and the one of vdW-DF2, vdW-DF-cx and relatives) turns ripples into deep wells.
The lowest empty level of a benzene film came out 1.1 eV too low with vdW-DF-cx at a cutoff of 400 eV. Below 1e-6 electrons per bohr^3 the slope therefore
counts as zero, the rule of pw.x. The gap is then 4.59 eV, against 4.58 eV from Studio's own engine and 4.63 eV from pw.x. PBE and its relatives, whose
exchange is limited, do not need this.

Meta-GGAs depend on t as well, and at some points t is impossible:

- The ratio of two rounding errors jumps from step to step, so points with less than 1e-6 electrons per bohr^3 are left out. This moves the energy of water by
  0.05 meV.
- t cannot be smaller than |grad n|^2 / 8n, but after the interpolation it is at some points, even inside a molecule. TPSS never settles then, and M06-L runs
  away to 1e40 eV. Such points get the smallest t allowed, and the derivatives follow this rule, so that forces fit the energy. The functionals of the SCAN family
  apply the bound themselves.

Forces then agree with energy differences to 0.2 % (water, TPSS and M06-L). What no rule cures: in M06-L the derivative to t falls below -1/2 at some points,
and an electron there gains energy by moving faster, without limit. A limit on the derivative lets the CH3 radical settle but makes the forces on water wrong by
0.2 eV/A, so there is none, and advisor.validate() refuses M06-L with two spin directions around empty space.

Around the nuclei GPAW calls the same function, so both parts of its energy obey the same rules."""

import numpy as np
from gpaw.xc.libxc import LibXC

EMPTY = 1e-6  # electrons / bohr^3


def steady(name):
    """Make GPAW follow these rules in this job. name: the functional."""
    plain, bound = LibXC.calculate, 'SCAN' not in name.upper()
    endless = {}

    def grows(kernel, spins):
        """Whether the energy goes on growing with the slope: is it larger at a reduced slope of 10,000 than at 100?"""
        if kernel not in endless:
            n = np.full((spins, 2), 1e-3 / spins)
            slope = 2 * (3 * np.pi**2) ** (1 / 3) * 1e-3 ** (4 / 3) * np.array([1e2, 1e4])
            parts = 2 * spins - 1  # up-up, up-down, down-down
            e, v, d = np.zeros(2), np.zeros((spins, 2)), np.zeros((parts, 2))
            plain(kernel, e, n, v, np.tile(slope**2 / spins**2, (parts, 1)), d)
            endless[kernel] = bool(abs(e[1]) > 1.1 * abs(e[0]))
        return endless[kernel]

    def without_slope(self, e, n, v, sigma, dsigma):
        """A GGA. Points where a spin direction has hardly any electrons count as flat for it."""
        low = n < EMPTY / len(n)
        flat = np.array([low[0]] if len(n) == 1 else [low[0], low[0] | low[1], low[1]])
        plain(self, e, n, v, np.where(flat, 0, sigma), dsigma)
        dsigma[flat] = 0

    def calculate(self, e, n, v, sigma=None, dsigma=None, tau=None, dtau=None):
        if tau is None:
            if sigma is not None and grows(self, len(n)):
                without_slope(self, e, n, v, sigma, dsigma)
            else:
                plain(self, e, n, v, sigma, dsigma, tau, dtau)
            return
        before = v.copy()  # GPAW adds this potential to what is there
        some = np.maximum(n, 1e-12)
        least = sigma[::2] / (8 * some)
        under = (tau < least) & bound
        plain(self, e, n, v, sigma, dsigma, np.where(under, least, tau), dtau)
        moved = np.where(
            under, dtau, 0
        )  # the energy depends on tau through `least` there, which depends on n and sigma
        v -= moved * least / some
        dsigma[::2] += moved / (8 * some)
        dtau[under | (n < EMPTY / 2)] = 0
        empty = n.sum(axis=0) < EMPTY
        e[empty] = 0
        v[:, empty] = before[:, empty]
        dsigma[:, empty] = 0
        dtau[:, empty] = 0

    LibXC.calculate = calculate
