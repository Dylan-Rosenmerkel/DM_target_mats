"""Standard Halo Model velocity integrals."""
import numpy as np
from scipy.special import erf
from . import constants as C


def eta(vmin, v0=C.v0, vE=C.vE, vesc=C.vesc):
    """Mean inverse speed eta(vmin) = int d^3v f(v)/v Theta(v-vmin)  [units 1/c].

    Truncated Maxwellian boosted by vE (Lewin & Smith / Savage et al. closed form).
    """
    vmin = np.asarray(vmin, dtype=float)
    x, y, z = vmin / v0, vE / v0, vesc / v0
    Nesc = erf(z) - 2.0 / np.sqrt(np.pi) * z * np.exp(-z**2)
    out = np.zeros_like(vmin)
    a = x < np.abs(y - z)
    b = (x >= np.abs(y - z)) & (x < y + z)
    if z > y:
        out[a] = (erf(x[a] + y) - erf(x[a] - y) - 4.0 / np.sqrt(np.pi) * y * np.exp(-z**2)) / (2 * Nesc * vE)
    else:  # z < y: only possible for exotic params
        out[a] = 1.0 / (v0 * y)
    out[b] = (erf(z) - erf(x[b] - y) - 2.0 / np.sqrt(np.pi) * (y + z - x[b]) * np.exp(-z**2)) / (2 * Nesc * vE)
    return out


def vmax(vE=C.vE, vesc=C.vesc):
    return vE + vesc
