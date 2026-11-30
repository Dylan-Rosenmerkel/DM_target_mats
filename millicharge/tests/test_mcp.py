"""Tests for the halo millicharge module (run: python -m pytest millicharge/tests)."""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, tempfile
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, '..'), os.path.join(HERE, '..', '..', 'src'), dmt_expand('~/work/ccd_build/src/python')]
from mcp.rates import load_response, dRdomega, sigma_e_equivalent, energy_grid      # noqa: E402
from mcp import abundance as A                                                      # noqa: E402

SI = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
FREEZE = dmt_expand('~/work/ccd_build/src/data/previous_limits/light_mediator/Freeze_in_limit.csv')


def test_rutherford_limit_free_electrons():
    """Analytic check (independent of any dielectric code): for a dilute gas of free electrons at rest, Im[-1/eps] ~ Im eps =
    (4 pi^2 alpha n_e / q^2) delta(omega - q^2/2m_e), and the module's rate must reduce to Rutherford scattering:
    dR/domega = (n_e n_chi / rho_T) 2 pi alpha^2 Q^2 / (m_e omega^2) eta(v_min = sqrt(omega / 2 m_e))   (m_chi >> m_e)."""
    from mcp.rates import response_from_arrays, eta_shm, halo_c
    from mcp.constants import ALPHA, ME, HBARC_EV_A, CM, GRAM, KG, YEAR, RHO_DM_GEV_CM3
    n_e_cm3, rho = 1e20, 2.33
    n_e = n_e_cm3 / CM ** 3
    qg = np.geomspace(500.0, 8000.0, 1500)                    # eV
    wg = np.linspace(0.2, 60.0, 3000)
    Qg, Wg = np.meshgrid(qg, wg, indexing='ij')
    w0 = Qg ** 2 / (2 * ME); s = 0.02 * w0                    # delta -> narrow Gaussian
    W = 4 * np.pi ** 2 * ALPHA * n_e / Qg ** 2 * np.exp(-0.5 * ((Wg - w0) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    resp = response_from_arrays(qg / HBARC_EV_A, wg, W, 0.0, rho)
    m, Q = 1e9, 1e-10
    om = np.array([3.0, 8.0, 20.0])
    got = dRdomega(resp, om, m, Q, nq=4000)
    v0, vE, vesc = halo_c()
    n_chi = RHO_DM_GEV_CM3 * 1e9 / CM ** 3 / m; rho_T = rho * GRAM / CM ** 3
    want = n_e * n_chi / rho_T * 2 * np.pi * ALPHA ** 2 * Q ** 2 / (ME * om ** 2) * eta_shm(np.sqrt(om / (2 * ME)), v0, vE, vesc) * KG * YEAR
    assert np.allclose(got, want, rtol=0.05), (got, want)


@pytest.mark.skipif(not os.path.exists(FREEZE), reason='needs the CCDarkSens freeze-in curve')
def test_freeze_in_abundance_matches_published_line():
    rows = [l.split(',') for l in open(FREEZE) if l[0] != '#']
    mf, sf = np.array([float(r[0]) for r in rows]), np.array([float(r[1]) for r in rows])
    for m in (0.03, 1.0, 30.0):
        Qpub = np.sqrt(np.exp(np.interp(np.log(m), np.log(mf), np.log(sf))) / sigma_e_equivalent(1.0, m * 1e6))
        assert 0.6 < A.Q_relic(m * 1e6) / Qpub < 1.6


def test_freeze_in_scaling_and_fraction():
    m = 10e6
    assert np.isclose(A.omega_h2(m, 2e-11), 4 * A.omega_h2(m, 1e-11))
    qr = A.Q_relic(m)
    assert np.isclose(A.abundance_fraction(qr / 10, m, 'freeze_in', Qrel=qr), 1e-2)
    assert A.abundance_fraction(10 * qr, m, 'freeze_in', Qrel=qr) == 1.0


def test_massive_dark_photon_limits():
    """m_A' -> 0 reproduces the millicharge rate; m_A' >> q gives the heavy-mediator m_A'^-4 scaling."""
    from mcp.rates import response_from_arrays
    qg = np.geomspace(1e-4, 30.0, 300); wg = np.linspace(0.0, 60.0, 601)
    W = np.exp(-((wg[None, :] - 15.0) / 4.0) ** 2) * np.ones((len(qg), 1))
    resp = response_from_arrays(qg, wg, W, 1.0, 2.33)
    m, om = 30e6, np.array([5.0, 15.0])
    r0 = dRdomega(resp, om, m)
    assert np.allclose(dRdomega(resp, om, m, m_med_eV=1e-3), r0, rtol=1e-6)
    r1, r2 = dRdomega(resp, om, m, m_med_eV=1e6), dRdomega(resp, om, m, m_med_eV=2e6)
    assert np.all(r1 < 1e-3 * r0) and np.allclose(r1 / r2, 16.0, rtol=0.02)
