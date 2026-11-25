"""PCC background in n_e space: the bulk feed matches the analytic estimate B(k) ~ R eps (w/d) ln(E_hi/E_lo) for 1 << k << n."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from dmtargets.pcc_background import pcc_ne_spectrum, k_distribution


def test_binomial_thinning_mean():
    P = k_distribution(375.0, [0.2], kmax=60)[0]                 # n ~ 100, eta 0.2 -> <k> ~ 20
    assert abs((np.arange(61) * P).sum() - 20.0) < 0.3


def test_bulk_feed_matches_analytic():
    s = pcc_ne_spectrum([dict(kind='bulk', rate_per_kg_year_keV=1.0, E_lo_eV=2000.0, E_hi_eV=20000.0)], w_um=5.0, nE=60)
    est = 1.0 * 3.75e-3 * (5.0 / 669.0) * np.log(10.0)            # counts per kg-year per k
    mid = s['total'][3:15]
    assert np.all(np.abs(mid / est - 1) < 0.15)


def test_surface_dead_layer_kills_feed():
    s0 = pcc_ne_spectrum([dict(kind='surface', rate_per_kg_year=100.0, lambda_um=1.0, E_lo_eV=1000.0, E_hi_eV=5000.0)], nE=30)
    s1 = pcc_ne_spectrum([dict(kind='surface', rate_per_kg_year=100.0, lambda_um=1.0, E_lo_eV=1000.0, E_hi_eV=5000.0)], dead_um=20.0)
    assert s0['total'][1:21].sum() > 1.0 and s1['total'][1:21].sum() < 1e-6 * s0['total'][1:21].sum() + 1e-12
