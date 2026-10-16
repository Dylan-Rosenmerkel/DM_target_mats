"""k-point paths for SrSn2As2 (seekpath hR1 convention, crystal coords of the primitive reciprocal lattice)."""
import numpy as np
import qeio

PTS = {'G': [0, 0, 0], 'T': [0.5, 0.5, 0.5], 'H2': [0.821, 0.179, 0.5], 'H0': [0.5, -0.179, 0.179],
       'L': [0.5, 0, 0], 'S0': [0.3395, -0.3395, 0.0], 'S2': [0.6605, 0, 0.3395], 'F': [0.5, 0, 0.5]}
SEGMENTS = [('G', 'T'), ('T', 'H2'), ('H0', 'L'), ('L', 'G'), ('G', 'S0'), ('S2', 'F'), ('F', 'G')]


def path(npts_per_invA=60, atoms=None):
    at = qeio.structure() if atoms is None else atoms
    B = at.cell.reciprocal()[:] * 2 * np.pi          # rows: b_i in 1/Angstrom
    ks, labels, x, x0 = [], [], [], 0.0
    for a, b in SEGMENTS:
        ka, kb = np.array(PTS[a], float), np.array(PTS[b], float)
        L = np.linalg.norm((kb - ka) @ B)
        n = max(int(L * npts_per_invA), 8)
        for i in range(n + 1):
            k = ka + (kb - ka) * i / n
            ks.append(k); x.append(x0 + L * i / n)
        labels.append((x0, a)); labels.append((x0 + L, b)); x0 += L
    return np.array(ks), np.array(x), labels


def cart_to_crystal(kcart_invA, atoms=None):
    """Cartesian k (1/Angstrom) -> crystal coordinates of primitive reciprocal lattice."""
    at = qeio.structure() if atoms is None else atoms
    B = at.cell.reciprocal()[:] * 2 * np.pi
    return np.asarray(kcart_invA) @ np.linalg.inv(B)


def fine_lines(center_crystal=(0, 0, 0), kmax=0.12, n=49, atoms=None):
    """Lines through a k point along Cartesian x (in-plane), y (in-plane) and z (along c)."""
    at = qeio.structure() if atoms is None else atoms
    B = at.cell.reciprocal()[:] * 2 * np.pi
    c0 = np.asarray(center_crystal, float) @ B
    t = np.linspace(-kmax, kmax, n)
    out = {}
    for name, d in [('x', [1, 0, 0]), ('y', [0, 1, 0]), ('z', [0, 0, 1])]:
        kc = c0[None, :] + t[:, None] * np.array(d, float)[None, :]
        out[name] = (t, cart_to_crystal(kc, at))
    return out
