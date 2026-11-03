"""Tests for the halo millicharge module (run: python -m pytest millicharge/tests)."""
import os, sys, tempfile
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, '..'), os.path.join(HERE, '..', '..', 'src'), os.path.expanduser('~/work/ccd_build/src/python')]
from mcp.rates import load_response, dRdomega, sigma_e_equivalent, energy_grid      # noqa: E402
from mcp import abundance as A                                                      # noqa: E402

SI = os.path.expanduser('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
FREEZE = os.path.expanduser('~/work/ccd_build/src/data/previous_limits/light_mediator/Freeze_in_limit.csv')


@pytest.mark.skipif(not os.path.exists(SI), reason='needs the Si dmchain package')
def test_identity_with_ultralight_mediator_rate():
    """The Lindhard MCP rate equals the CCDarkSens elf-backend light-mediator rate at sigma_e(Q) (an identity, not a fit)."""
    from ccdarkphys.elf.entry import compute_dRdE
    resp = load_response(SI)
    for m in (2.0, 30.0):
        Q = 1e-10
        r = compute_dRdE(None, 'light', m * 1e6, sigma_e_equivalent(Q, m * 1e6), dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0),
                         binsize_eV=0.05, elf_h5=SI)
        E, R = r['E_eV'][2:], r['dRdE_kg_year_eV'][2:]
        ours = dRdomega(resp, E, m * 1e6, Q)
        k = R > 1e-3 * R.max()
        assert np.allclose(ours[k], R[k], rtol=0.02)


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
