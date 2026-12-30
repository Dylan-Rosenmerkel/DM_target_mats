"""The correlation between distant electrons in rVV10 (Sabatini, Gorni and de Gironcoli 2013), a revision of the functional of Vydrov and Van Voorhis (2010):

    E = b0 N + 1/2 int int  T(r) T(r') phi(q(r), q(r'), |r - r'|) ,    phi = -3/2 / ((q R^2 + 1) (q' R^2 + 1) (q R^2 + q' R^2 + 2))

with T = n / k^(3/2), q = w / k, w^2 = 4 pi n / 3 + C |grad n / n|^4 and k = b 3 pi / 2 (n / 9 pi)^(1/6). b sets how short the distances are that take
part, and differs from one partner functional to the next.

As in the method of Roman-Perez and Soler (2009), phi is interpolated between fixed values of q. The double integral becomes a sum over plane waves:
phi in reciprocal space follows from that of 1/(R^2 + a), which is 2 pi^2 exp(-G sqrt(a)) / G, by partial fractions. No table is needed.

Quantum ESPRESSO takes 20 values of q and a table of phi that ends at 100 bohr. In silicon this makes 0.26 meV per atom; with the same choices here
the two programs agree within 0.02 meV."""

import numpy as np
from scipy.interpolate import CubicSpline

FEW = 1e-10  # electrons per bohr^3: below that nothing is left to correlate
LEAST, MOST, NODES = 1e-3, 10.0, 32  # range of q (1/bohr^2) and how many values of it
ORDER = 12  # how sharply q stops growing at MOST


def kernel(G, q):
    """phi [value of q, value of q, wave] at the lengths G."""

    def f(a):  # of 1 / (R^2 + a), without the part 2 pi^2 / G that cancels in the differences
        return -2 * np.pi**2 * _over(G, np.sqrt(a))

    a = 1 / q
    out = np.empty((len(q), len(q), len(G)))
    at = [f(x) for x in a]
    for i in range(len(q)):
        for j in range(i + 1):
            if i == j:  # all three are equal: half of the second derivative by a
                r = np.sqrt(a[i])
                y = np.pi**2 * np.exp(-G * r) * (1 + G * r) / (4 * r**3)
            else:
                c = 2 / (q[i] + q[j])
                y = ((at[i] - f(c)) / (a[i] - c) - (at[j] - f(c)) / (a[j] - c)) / (a[i] - a[j])
            out[i, j] = out[j, i] = -1.5 * y / (q[i] * q[j] * (q[i] + q[j]))
    return out


def _over(G, r):
    """(1 - exp(-G r)) / G."""
    x = G * r
    return r * np.where(x < 1e-8, 1.0, -np.expm1(-x) / np.where(x < 1e-8, 1.0, x))


class RVV10:
    """The functional with the constants b and C. Like library.Distant it needs the whole grid."""

    tau, nonlocal_, share, finer = False, True, (0.0, 0.0, 0.0), 1

    def __init__(self, **constants):
        known = {'b': 6.3, 'C': 0.0093}
        if wrong := constants.keys() - known.keys():
            raise ValueError(f'RVV10 has no constant {wrong.pop()}. It has: b, C')
        self.b, self.C = (known | constants).values()
        self.nodes = np.geomspace(LEAST, MOST, NODES)
        self.shape = CubicSpline(np.log(self.nodes), np.eye(NODES), bc_type='natural')
        self.known = None, None

    def _phi(self, shape, cell):
        """phi for the waves of a grid."""
        key = (*shape, *np.ravel(cell))
        if self.known[0] != key:
            m = np.meshgrid(
                *[np.fft.fftfreq(n, 1 / n) for n in shape[:2]], np.arange(shape[2] // 2 + 1), indexing='ij'
            )
            G = np.linalg.norm(np.stack(m, -1).reshape(-1, 3) @ np.linalg.inv(cell).T, axis=1) * 2 * np.pi
            lengths, back = np.unique(np.round(G, 9), return_inverse=True)
            self.known = key, (kernel(lengths, self.nodes), back.ravel())
        return self.known[1]

    def __call__(self, rho, sigma, cell):
        """(energy of the cell, derivatives by density and sigma for one volume element) on a grid [n1, n2, n3]."""
        shape, element = rho.shape, abs(np.linalg.det(cell)) / rho.size
        n, s = np.maximum(rho.ravel(), FEW), np.maximum(sigma.ravel(), 0)
        k = self.b * 1.5 * np.pi * (n / (9 * np.pi)) ** (1 / 6)
        slope = self.C * (s / n**2) ** 2
        w = np.sqrt(4 * np.pi * n / 3 + slope)
        q = w / k
        q_n = (4 * np.pi / 3 - 4 * slope / n) / (2 * w * k) - q / (6 * n)
        q_s = self.C * s / n**4 / (w * k)
        # q grows without limit where the density ends. It stops smoothly at MOST
        x = np.minimum(q / MOST, 50)
        powers = np.cumprod(np.broadcast_to(x, (ORDER, len(x))), axis=0)
        stop = np.exp(-(powers / np.arange(1, ORDER + 1)[:, None]).sum(axis=0))
        bend = stop * (1 + powers[:-1].sum(axis=0))
        held = np.maximum(MOST * (1 - stop), LEAST)
        bend = np.where(held > LEAST, bend, 0)
        T = n * k**-1.5
        P, dP = self.shape(np.log(held)).T, self.shape(np.log(held), 1).T / held
        waves = np.fft.rfftn((T * P).reshape(-1, *shape), axes=(1, 2, 3)).reshape(len(P), -1)
        phi, back = self._phi(shape, cell)
        felt = np.empty_like(waves)
        for i in range(len(P)):
            felt[i] = (phi[i][:, back] * waves).sum(axis=0)
        u = np.fft.irfftn(felt.reshape(len(P), *shape[:2], -1), s=shape, axes=(1, 2, 3)).reshape(len(P), -1)
        own = (u * P).sum(axis=0)
        turned = T * (u * dP).sum(axis=0) * bend
        base = (3 / self.b**2) ** 0.75 / 32
        energy = element * (T * own).sum() / 2 + base * element * rho.sum()
        # T goes with n^(3/4)
        return (
            energy,
            (0.75 * T / n * own + turned * q_n + base).reshape(shape),
            (turned * q_s).reshape(shape),
        )
