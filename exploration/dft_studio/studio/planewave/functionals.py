"""Exchange and correlation of a density without spin.

The functionals in FUNCTIONALS are written out here. Their derivatives come from a complex step: f'(x) = Im f(x + ih) / h has no rounding error, so
that each needs only its energy, as it stands in the paper. All others come from the library libxc (library.py), by the names of their parts."""

import numpy as np

STEP = 1e-30
CX = -0.75 * (3 / np.pi) ** (1 / 3)
GAMMA = (1 - np.log(2)) / np.pi**2
FEW, FLAT = 1e-10, 1e-20  # below this density (and squared slope) nothing is left to correlate


def perdew_wang(rho):
    """Correlation energy per electron of the uniform gas (Perdew and Wang 1992). The constant a is the one of the paper and of Quantum ESPRESSO;
    libxc's PBE has 0.0310907, which changes silicon by 1e-6 Ha."""
    a, a1, b1, b2, b3, b4 = 0.031091, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294
    s = (3 / (4 * np.pi * rho)) ** (1 / 6)
    return -2 * a * (1 + a1 * s * s) * np.log(1 + 1 / (2 * a * s * (b1 + s * (b2 + s * (b3 + s * b4)))))


def enhancement(kind, mu=0.2195149727645171, kappa=0.804):
    """Exchange of a slowly varying density over that of the uniform gas, as a function of s^2."""
    if kind == 'rpbe':
        return lambda s2: 1 + kappa * (1 - np.exp(-mu * s2 / kappa))
    return lambda s2: 1 + kappa - kappa / (1 + mu * s2 / kappa)


def gga(F, beta, part=1.0):
    """part: how much of the exchange; the rest is for the exact one."""

    def energy(rho, sigma):
        """Energy per volume. sigma: |grad rho|^2."""
        kf = (3 * np.pi**2 * rho) ** (1 / 3)
        s2 = sigma / (2 * kf * rho) ** 2
        exchange = part * CX * rho ** (4 / 3) * F(s2)
        ec = perdew_wang(rho)
        t2 = sigma * np.pi / (16 * kf * rho**2)
        A = beta / GAMMA / (np.exp(-ec / GAMMA) - 1)
        x = A * t2
        return exchange + rho * (ec + GAMMA * np.log(1 + beta / GAMMA * t2 * (1 + x) / (1 + x + x * x)))

    return energy


def lda(rho, sigma):
    return CX * rho ** (4 / 3) + rho * perdew_wang(rho)


BETA = 0.06672455060314922
FUNCTIONALS = {
    'LDA': lda,
    'PBE': gga(enhancement('pbe'), BETA),
    'PBEsol': gga(enhancement('pbe', mu=10 / 81), 0.046),
    'revPBE': gga(enhancement('pbe', kappa=1.245), BETA),
    'RPBE': gga(enhancement('rpbe'), BETA),
    'PBE0': gga(enhancement('pbe'), BETA, part=0.75),
    'EXX': lambda rho, sigma: 0 * rho,
}
# exact exchange that belongs to them: of the full Coulomb repulsion, of its short range, and the inverse length that divides the two (1/bohr)
SHARES = {'PBE0': (0.25, 0.0, 0.0), 'EXX': (1.0, 0.0, 0.0)}


class Written:
    """A functional of the density and its slope that is given by its energy per volume."""

    tau = False  # does not need the kinetic energy of the electrons

    def __init__(self, energy, share=None):
        self.energy, self.share = energy, share

    def by_grid(self):
        """As library.Library.by_grid: the grid of the density is enough."""
        return [(1, self)]

    def __call__(self, rho, sigma, tau=None, cell=None):
        """Energy per volume and its derivatives by the density, by sigma and by the kinetic energy (None), on arrays of any shape."""
        out = np.zeros((3, *rho.shape))
        use = rho > FEW
        n, s = rho[use].astype(complex), np.maximum(sigma[use], FLAT).astype(complex)
        e = self.energy(n + 1j * STEP, s)
        out[0][use], out[1][use] = e.real, e.imag / STEP
        if self.energy is not lda:
            out[2][use] = self.energy(n, s + 1j * STEP).imag / STEP
        return *out, None


def functional(name):
    """'PBE' or another one from this file, or parts of libxc with a plus between them: 'GGA_X_WC+GGA_C_PBE', '0.5*GGA_X_PBE+GGA_C_PBE'."""
    if name in FUNCTIONALS:
        return Written(FUNCTIONALS[name], SHARES.get(name))
    from .library import Library

    return Library(name)
