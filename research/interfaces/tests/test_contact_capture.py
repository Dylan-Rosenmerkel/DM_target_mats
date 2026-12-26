import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import contact_capture as C


def test_bound_level_matches_a_numerical_solution():
    from scipy.linalg import eigh_tridiagonal
    u, _, rho = C.bound(0.31, 0.19, 4.0); d = 0.05; z = np.arange(-120, 200, d) + d / 2; t = C.H2M / C.MZ / d**2
    V = np.where(z < 0, 0.19, np.where(z > 4.0, 0.0, -u))
    e = eigh_tridiagonal(2 * t + V, np.full(len(z) - 1, -t), select='i', select_range=(0, 0))[0][0]
    assert abs(e + 0.31) < 0.01 and abs(rho.sum() * 0.05 - 1) < 1e-6


def test_flux_is_conserved_and_symmetric():
    z = np.arange(-3000, 0, 0.05)
    f2, T = C.scatter(0.02, 1.5, 0.19, 4.0, z, 'film'); r = (np.sqrt(f2.max()) - 1)**2      # standing wave: |f|max = 1 + |r|
    assert abs(r + T - 1) < 1e-3
    assert abs(T - C.scatter(0.21, 1.5, 0.19, 4.0, z, 'si')[1]) < 1e-9                       # same total energy, other direction


def test_no_capture_without_a_phonon():
    assert C.capture(0.02, 0.0, e_film=0.02, e_si=0.01)['total'] == 0.0


def test_level_as_stepping_stone():
    a = [C.t_max(e, 0.24) for e in (0.01, 0.06, 0.12, 0.18, 0.23)]                          # worst in the middle of the step, harmless near the edges
    assert min(a) == a[2] and C.t_max(0.25, 0.24) == C.t_max(None, 0.24) >= max(a)
    r = np.log(C.dark_steps(0.15, 0.24, 41.) / C.dark_steps(0.15, 0.24, 40.)) / (1 / (8.617e-5 * 40) - 1 / (8.617e-5 * 41))
    assert abs(r - 0.15) < 0.01                                                              # activation energy = the larger step


def test_defects_cannot_be_worse_than_a_perfect_trap_at_half_height():
    T, e = C.t_defects(0.31); assert abs(e - 0.155) < 0.03 and T < C.t_max(0.20, 0.31) < C.t_max(None, 0.31)
    assert all(T <= C.t_max(x, 0.31, P=p) + 1e-6 for x in (0.05, 0.12, 0.17, 0.25) for p in (0.01, 1.0))
