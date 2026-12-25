"""HSE check of the contact level: inputs and bookkeeping (no pw.x)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import contact_hse as H                                         # noqa: E402


def test_inputs_share_mesh_and_bands():
    t = H.inputs(['Si'] * 8, [(0, 0, i / 8) for i in range(8)], 11.0, 60, 16)
    for x in t.values():
        assert '2 2 1 0 0 0' in x and 'nbnd=22' in x and "disk_io='low'" in x
    assert "input_dft='hse', nqx1=2, nqx2=2, nqx3=1" in t['hse'] and 'x_gamma_extrapolation=.false.' in t['hse'] and "startingpot='file'" in t['hse'] and 'hse' not in t['pbe']


def test_film_without_pbe_gap_uses_smearing():
    t = H.inputs(['Si'] * 8, [(0, 0, i / 8) for i in range(8)], 11.0, 60, 16, smear=True)
    assert all("occupations='smearing'" in x and 'degauss=0.002' in x for x in t.values())
    c, sym, frac = H.M.cell('InAs', 'III', 6.926, 9, 9, 'GaP', False, 'GaP', True)
    assert len(sym) == 40 and sym[20:24] == ['P', 'P', 'Ga', 'In'] and sym[24:26] == ['As', 'As'] and sym[-2:] == ['Si', 'Ga'] and sum(H.C.ZV[x] for x in sym) % 2 == 0


def test_pair_undoes_a_swap():
    r = np.eye(5) + 0.01
    assert list(H.pair(r, r[[0, 2, 1, 3, 4]])) == [0, 2, 1, 3, 4]


def test_compare_uses_silicon_states_below_the_level():
    ep = np.array([-2, -1.0, -0.9, -0.8, 0.2, 0.2, 1.0]); eh = ep - 0.4; eh[4:6] += 0.1                  # nocc = 6; state 3 lives in the film
    c = H.compare(ep, eh, [0.1, 0.9, 0.8, 0.2, 0.5, 0.5, 0.5], 6, 0)
    assert c['silicon_states'] == [2, 1] and abs(c['above_silicon_pbe'] - 1.15) < 1e-9 and abs(c['shift'] - 0.1) < 1e-9
