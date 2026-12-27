"""Exchange and correlation of a density without spin.

The functionals in FUNCTIONALS are written out here, with their derivatives by the density n and by sigma, the square of its slope. The tests compare
each with the energy as it stands in the paper and derivatives that carry no rounding error. All others come from the library libxc (library.py), by
the names of their parts."""

import numpy as np

from .team import ALONE

CX = -0.75 * (3 / np.pi) ** (1 / 3)
GAMMA = (1 - np.log(2)) / np.pi**2
FEW = 1e-10  # below this density nothing is left to correlate
# Points at a time: few enough for the fast memory, and enough for threads not to disturb each other
PIECE = 2**16


def perdew_wang(third):
    """Correlation energy per electron of the uniform gas (Perdew and Wang 1992) and n times its derivative by n. third: n^(1/3). The constant a is the
    one of the paper and of Quantum ESPRESSO; libxc's PBE has 0.0310907, which changes silicon by 1e-6 Ha."""
    a, a1, b1, b2, b3, b4 = 0.031091, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294
    s = (3 / (4 * np.pi)) ** (1 / 6) / np.sqrt(third)  # the square root of r_s
    q = 2 * a * s * (b1 + s * (b2 + s * (b3 + s * b4)))
    slope = 2 * a * (b1 + s * (2 * b2 + s * (3 * b3 + s * 4 * b4)))
    log, front = np.log1p(1 / q), 1 + a1 * s * s
    by_s = -2 * a * (2 * a1 * s * log - front * slope / (q * (q + 1)))
    return -2 * a * front * log, -s / 6 * by_s


def enhancement(kind, mu=0.2195149727645171, kappa=0.804):
    """Exchange of a slowly varying density over that of the uniform gas, as a function of s^2, and its derivative."""

    def rpbe(s2):
        x = np.exp(-mu / kappa * s2)
        return 1 + kappa * (1 - x), mu * x

    def pbe(s2):
        x = 1 / (1 + mu / kappa * s2)
        return 1 + kappa - kappa * x, mu * x * x

    return {'rpbe': rpbe, 'pbe': pbe}[kind]


def gga(F, beta, part=1.0):
    """part: how much of the exchange; the rest is for the exact one."""

    def energy(n, sigma):
        """Energy per volume and its derivatives by n and by sigma."""
        third = np.cbrt(n)
        s2_by = 1 / (2 * (3 * np.pi**2) ** (1 / 3) * third * n) ** 2  # s^2 = sigma * s2_by, and t^2 alike
        s2 = sigma * s2_by
        f, slope = F(s2)
        ex = part * CX * third
        ec, ec_by = perdew_wang(third)
        t2_by = np.pi / (16 * (3 * np.pi**2) ** (1 / 3)) / (third * n * n)
        t2 = sigma * t2_by
        # H = gamma log(1 + beta / gamma R), R = t^2 (1 + x) / (1 + x + x^2), x = A t^2
        wide = np.expm1(-ec / GAMMA)
        A = beta / GAMMA / wide
        x = A * t2
        below = 1 / (1 + x * (1 + x))
        R = t2 * (1 + x) * below
        H = GAMMA * np.log1p(beta / GAMMA * R)
        front = beta / (1 + beta / GAMMA * R)
        by_x = -t2 * x * (2 + x) * below * below
        by_t2 = (1 + x) * below + A * by_x
        by_ec = t2 * by_x * A * (wide + 1) / (wide * GAMMA)
        return (
            n * (ex * f + ec + H),
            ex * (4 * f - 8 * s2 * slope) / 3 + ec + H + ec_by + front * (by_ec * ec_by - 7 / 3 * t2 * by_t2),
            n * (ex * slope * s2_by + front * by_t2 * t2_by),
        )

    return energy


def lda(n, sigma):
    third = np.cbrt(n)
    ec, by = perdew_wang(third)
    return n * (CX * third + ec), 4 / 3 * CX * third + ec + by, np.zeros_like(n)


def exact(n, sigma):
    """Nothing: exact exchange alone."""
    return np.zeros((3, *n.shape))


BETA = 0.06672455060314922
FUNCTIONALS = {
    'LDA': lda,
    'PBE': gga(enhancement('pbe'), BETA),
    'PBEsol': gga(enhancement('pbe', mu=10 / 81), 0.046),
    'revPBE': gga(enhancement('pbe', kappa=1.245), BETA),
    'RPBE': gga(enhancement('rpbe'), BETA),
    'PBE0': gga(enhancement('pbe'), BETA, part=0.75),
    'EXX': exact,
}
# exact exchange that belongs to them: of the full Coulomb repulsion, of its short range, and the inverse length that divides the two (1/bohr)
SHARES = {'PBE0': (0.25, 0.0, 0.0), 'EXX': (1.0, 0.0, 0.0)}


class Written:
    """A functional of the density and its slope that is written out here. energy: its energy per volume and the two derivatives."""

    tau = False  # does not need the kinetic energy of the electrons

    def __init__(self, energy, share=None):
        self.energy, self.share = energy, share

    def by_grid(self):
        """As library.Library.by_grid: the grid of the density is enough."""
        return [(1, self)]

    def __call__(self, rho, sigma, tau=None, cell=None, team=ALONE):
        """Energy per volume and its derivatives by the density, by sigma and by the kinetic energy (None), on arrays of any shape."""
        return *(x.reshape(rho.shape) for x in team.points(self._at, rho.ravel(), sigma.ravel())), None

    def _at(self, rho, sigma):
        out = np.zeros((3, len(rho)))
        for i in range(0, len(rho), PIECE):
            n = rho[i : i + PIECE]
            use = np.flatnonzero(n > FEW)
            if len(use):
                out[:, i + use] = self.energy(n[use], sigma[i : i + PIECE][use])
        return out


class Nothing:
    """Exact exchange alone, in a magnet: the density itself has no energy of exchange and correlation."""

    tau, share = False, SHARES['EXX']

    def by_grid(self):
        return [(1, self)]

    def __call__(self, rho, sigma, tau=None, cell=None, team=ALONE):
        return np.zeros(rho.shape[1:]), np.zeros(rho.shape), np.zeros(sigma.shape), None


# The same ones in libxc. It builds PBE on a fit to the even electron gas with more digits than Perdew and Wang printed, which are those used here and in
# other programs. The difference is 0.03 meV in a cell of silicon: little, but energies with and without magnetism must be comparable
PRINTED = '+LDA_C_PW+-1*LDA_C_PW_MOD'
ELSEWHERE = {
    'LDA': 'LDA_X+LDA_C_PW',
    'PBE': 'GGA_X_PBE+GGA_C_PBE' + PRINTED,
    'PBEsol': 'GGA_X_PBE_SOL+GGA_C_PBE_SOL' + PRINTED,
    'revPBE': 'GGA_X_PBE_R+GGA_C_PBE' + PRINTED,
    'RPBE': 'GGA_X_RPBE+GGA_C_PBE' + PRINTED,
    'PBE0': 'HYB_GGA_XC_PBEH' + PRINTED,
}


def functional(name, polarised=False):
    """'PBE' or another one from this file, or parts of libxc with a plus between them: 'GGA_X_WC+GGA_C_PBE', '0.5*GGA_X_PBE+GGA_C_PBE'. polarised: for two
    densities, one for each direction of the spin, see library.Polarised."""
    if polarised and name == 'EXX':
        return Nothing()
    if polarised:
        from .library import Polarised

        return Polarised(ELSEWHERE.get(name, name))
    if name in FUNCTIONALS:
        return Written(FUNCTIONALS[name], SHARES.get(name))
    from .library import Library

    return Library(name)
