"""Item g scaffold: full-band Monte Carlo (momentum-conserving collisions) and electron-phonon rate tables."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from dmtargets.fullband_mc import FullBandMC
from dmtargets.eph import deformation_potential_tables, golden_rule_rates, energy_tables


def _bands(N, Eg=1.0, A=32.0):
    i = np.fft.fftfreq(N) * N
    kx, ky, kz = np.meshgrid(i, i, i, indexing='ij')
    k2 = (kx ** 2 + ky ** 2 + kz ** 2) / N ** 2
    return np.concatenate([(-A * k2)[..., None], (Eg + A * k2)[..., None]], axis=3)   # 1 valence, 1 conduction band


def _mc(first):
    E = _bands(14)
    grid = np.linspace(0, 6, 200)
    gee = {0: (grid, np.where(grid >= 1.0, 1e14, 0.0)), 1: (grid, np.where(grid >= 1.0, 1e14, 0.0))}
    ph = {k: (grid, np.full_like(grid, 2e13), np.zeros_like(grid), np.full_like(grid, 0.05)) for k in (0, 1)}
    return FullBandMC(E, 1, 1.0, gee, ph, recip=2 * np.pi * np.eye(3) / 5.0, q0=0.5, de=0.05, emax=3.0, first=first, seed=1)


def test_no_second_pair_below_momentum_conserving_threshold():
    mc = _mc('heavy')
    n = mc.pairs(2.2, 60)                    # carriers carry at most 1.2 Eg < momentum-conserving threshold (~1.5 Eg)
    assert np.all(n == 1)


def test_second_pairs_well_above_threshold():
    mc = _mc('heavy')
    n = mc.pairs(6.0, 40)
    assert n.max() >= 2 and n.mean() > 1.2


def test_deformation_tables_and_golden_rule_shapes():
    E = np.linspace(0, 3, 301); g = np.sqrt(E)
    t = deformation_potential_tables(E, g, g, 7.65e8, 0.063, 40.0, 2.33, T_K=150.0)
    assert t[0][1][E > 0.1].min() > 0 and t[0][2].max() > 0          # emission and (T > 0) absorption
    # golden rule on a 2-point toy: one band, constant |g|, phonon matching the energy difference -> emission only from the upper state
    k = np.array([[0, 0, 0], [0.5, 0, 0]]); eps = np.array([[0.0], [0.05]])
    g = np.ones((2, 2, 1, 1, 1)) * 0.01; w = np.full((2, 1), 0.05); q = k.copy()
    r = golden_rule_rates(eps, k, g, w, q, T_K=0.0, sigma=0.005, N=2)
    assert r['em'][1, 0] > 0 and r['em'][0, 0] < 1e-3 * r['em'][1, 0] and np.all(r['ab'] == 0)
    tab = energy_tables(np.concatenate([eps - 1.0, eps + 1.0], axis=1), 1, dict(em=np.concatenate([r['em'], r['em']], 1),
                        ab=np.concatenate([r['ab'], r['ab']], 1), hw_em=np.concatenate([r['hw_em'], r['hw_em']], 1)), de=0.01, emax=0.2)
    assert len(tab[0][0]) > 0 and len(tab[1][0]) > 0
