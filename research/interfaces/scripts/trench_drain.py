"""Do holes get out of the silicon between the trenches (the ribs)?

Plain ribs. The film on the walls conducts (n-type), so both walls have the same potential and the field of the CCD ends about one rib width inside: a hole has to diffuse down the rib.
time L^2 / (2 D), touches with the walls = time x v / (2 width). At each touch it can be caught (chance P, contact_capture.py) by the hole level bound at the contact, 0.165 eV deep, which gives it back
only after 1e-13 s exp(et / kT), i.e. seconds at 60 K. The film's electrons are right next to it: the field at the contact is far too weak to push them away (`push`), and light emission alone, B n, ends the hole within
~1e-7 s (n = 1e17 per cm3, B = 1e-10 cm3/s, a usual value for a direct transition; any other path only adds). So a caught hole is a lost hole. A flat film has one touch, plain ribs have thousands.

Boron in the ribs. Electrons of the film fill the acceptors; their negative charge makes the middle of the rib the best place for holes: U(middle) - U(wall) = - q N w^2 / (8 eps).
2D Poisson at the foot of the rib shows whether the holes also get out into the wafer; the boron may go on `extra` um below the trench floor. Time from the closed end (across the rib in equilibrium):
    tau = int dz e^(G/kT) int_0^z dz' e^(-G/kT) / D,   G(z) = - kT ln int dx e^(-U/kT)
times (1 + N_B 4 / Nv e^(0.045/kT)), the share of time a hole spends on a boron atom.
Assumed: film = one potential, level contact step unchanged by the boron, donors of the wafer (1e11 to 1e12) left out.     python scripts/trench_drain.py    -> results/trench_drain.md"""
import os
import sys

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import contact_capture as K  # noqa: E402

KB, QEPS = 8.617e-5, 1.602e-19 / (11.7 * 8.854e-14)           # eV/K; V cm


def mobility(T):
    return min(1.35e8 * T ** -2.2, 8000.)                      # cm2/Vs, pure silicon, capped


def plain(T, depth, width):
    """(diffusion time s, touches) for a hole from the closed end; depth and width in um."""
    t = (depth * 1e-4) ** 2 / (2 * mobility(T) * KB * T); return t, t * 1.076e7 * np.sqrt(T / 300 / .4) / (2 * width * 1e-4)


def survive(touches, P=.12):
    return (1 - P) ** touches


def push(F=5e3, n=1e17, eps=25.):
    """Potential (V) that the field F (V/cm in the silicon) drops in a film with n electrons per cm3."""
    s = F / QEPS / 1.; return 1.602e-19 * s ** 2 / (2 * n * eps * 8.854e-14)


def solve(N, width, pitch, extra, F, up=6., down=8., h=.05):
    """Hole energy U (eV) on (z, x): rib foot, `up` um of rib above the trench floor (z = 0) and `down` um of wafer. F: pull of the CCD far below (V/cm). x = 0 is the middle of the rib."""
    nx, nu, nd = int(round(pitch / 2 / h)) + 1, int(round(up / h)), int(round(down / h)); nw = int(round(width / 2 / h)); nz = nu + nd + 1; z = (np.arange(nz) - nu) * h
    I = np.arange(nz * nx).reshape(nz, nx); r, c, v = [], [], []; b = np.zeros(nz * nx); film = np.zeros((nz, nx), bool); film[:nu + 1, nw:] = True
    q = QEPS * N * (h * 1e-4) ** 2 * (z <= extra + 1e-9)
    for j in range(nz):
        for i in range(nx):
            k = I[j, i]
            if film[j, i]:
                r.append(k); c.append(k); v.append(1.); continue
            b[k] = q[j]; diag = 0.
            for a in (i - 1, i + 1):                                                       # mirror planes at both sides
                a = 1 if a < 0 else nx - 2 if a >= nx else a; r.append(k); c.append(I[j, a]); v.append(1.); diag -= 1
            for a in (j - 1, j + 1):
                if a < 0:
                    a = 1
                elif a >= nz:
                    a = nz - 2; b[k] += 2 * F * h * 1e-4                                   # slope -F at the bottom
                r.append(k); c.append(I[a, i]); v.append(1.); diag -= 1
            r.append(k); c.append(k); v.append(diag)
    U = spsolve(sp.csr_matrix((v, (r, c)), shape=(nz * nx,) * 2), b).reshape(nz, nx); return z, np.arange(nx) * h, np.where(film, np.inf, U)


def drain(z, U, T, depth, N, h=.05):
    """(hill at the foot in eV, time in s from the closed end). The straight part of the rib is added on top."""
    kT = KB * T; m = np.where(np.isfinite(U), U, 1e3); lo = m.min(1); G = lo - kT * np.log((np.exp(-(m - lo[:, None]) / kT)).sum(1) * h)
    add = int(round((depth - (-z[0])) / h)); G = np.r_[np.full(max(add, 0), G[0]), G]; D = mobility(T) * kT
    hill = max(G - np.minimum.accumulate(G)); a = np.logaddexp.accumulate(-G / kT); lt = G / kT + a; t = np.exp(np.logaddexp.reduce(lt)) * (h * 1e-4) ** 2 / D
    return hill, t * (1 + N * 4 / nv(T) * np.exp(.045 / kT))


def nv(T):
    return 3.1e19 * (T / 300) ** 1.5 * .5                      # per cm3; .5: lighter valence band at low temperature


def table():
    L = [f'A field of 5 kV/cm moves the electrons of a film with 1e17 per cm3 by only {1e3 * push():.1f} meV (kT at 55 K: 4.7 meV): they stay at the contact, and a caught hole is lost.', '',
         '| plain ribs | touches at 55 K | holes that get out |', '|---|---|---|']
    for d, p, o in ((50, 2., .5), (20, .5, .2), (5, 2., .5), (1.5, 2., .5)):
        n = plain(55, d, p - o)[1]; L.append(f'| {d} um deep, every {p} um | {n:.0f} | {100 * survive(n):.0f} % |')
    L += ['', '| ribs with boron | boron per cm3 | below the floor | pull of the CCD | middle against wall | hill at the foot | chance to touch a wall at 60 K | time to drain, 50 K / 60 K |', '|---|---|---|---|---|---|---|---|']
    s = lambda t: '%.0f us' % (1e6 * t) if t < 1e-3 else '%.0f ms' % (1e3 * t) if t < 1 else '%.0f s' % t if t < 1e4 else 'blocked'
    for d, p, o, N in ((50, 2., .5, 2e14), (50, 2., .5, 5e14), (50, 2., .5, 8e14), (20, .5, .2, 5e15)):
        for ex, F in ((0., 1e3), (0., 3e3), (.5, 1e3), (1., 1e3)):
            h = .05 if p > 1 else .025; z, x, U = solve(N, p - o, p, ex, F, h=h); a, b = (drain(z, U, T, d, N, h) for T in (50, 60)); well = U[0, 0]
            L.append(f'| {d} um deep, every {p} um | {N:.0e} | {ex} um | {F / 1e3:.0f} kV/cm | {well:.2f} eV | {1e3 * b[0]:.0f} meV | {np.exp(well / KB / 60):.0e} | {s(a[1])} / {s(b[1])} |')
    return '\n'.join(L) + '\n'


if __name__ == '__main__':
    t = '# Holes leaving the silicon between trenches (scripts/trench_drain.py)\n\n' + table(); open(os.path.join(HERE, '..', 'results', 'trench_drain.md'), 'w').write(t); print(t)
