"""Products of the three components of a momentum, for fits."""

import numpy as np


def terms(n):
    """The exponents (a, b, c) of the products in powers()."""
    return [(a, b, c) for a in range(n + 1) for b in range(n + 1 - a) for c in range(n + 1 - a - b)]


def powers(k, n):
    """All products kx^a ky^b kz^c with a + b + c <= n, [momentum, product], and their slopes [direction, momentum, product]."""
    a = np.array(terms(n))
    x = np.ones((n + 2, *k.shape))
    for i in range(1, n + 1):
        x[i] = x[i - 1] * k
    each = [x[a[:, d], :, d].T for d in range(3)]
    slopes = []
    for d in range(3):
        y = a[:, d] * x[np.maximum(a[:, d] - 1, 0), :, d].T
        slopes.append(y * each[(d + 1) % 3] * each[(d + 2) % 3])
    return each[0] * each[1] * each[2], np.array(slopes)
