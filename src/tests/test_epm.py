"""Local EPM (Cohen & Bergstresser 1966 form factors, 113 plane waves): textbook numbers.
Note: with the converged 113-PW basis the Si indirect gap is 0.82 eV (min at 0.855 X), below the ~1.1 eV often quoted for
this model; a 27-PW basis gives 0.98 eV. The 1966 form factors were fitted with a smaller (Loewdin-perturbed) basis, so
the gap is basis-dependent at the 0.2-0.3 eV level. The direct gap at Gamma (3.4 eV) and valence width are stable."""
import numpy as np
from dmtargets.epm import EPM, FORM_FACTORS


def test_form_factor_table():
    assert FORM_FACTORS['Si'][1:4] == (-0.21, 0.04, 0.08)
    assert FORM_FACTORS['GaAs'] == (5.64, -0.23, 0.01, 0.06, 0.07, 0.05, 0.01)
    assert len(EPM('Si').G) == 113


def test_si():
    c = EPM('Si').critical_points()
    assert abs(c['G'][4] - 3.42) < 0.1                    # Gamma25' -> Gamma15 direct gap ~3.4 eV
    assert 0.80 < c['Delta_min']['k_over_X'] < 0.90       # CBM on Delta near 0.85 X
    assert 0.7 < c['Delta_min']['E'] < 1.2                # indirect gap (0.82 eV with this basis)
    assert abs(c['G'][0] + 12.6) < 0.4                    # valence-band width (expt 12.5)
    assert np.allclose(c['G'][1:4], 0, atol=1e-8)         # threefold VBM


def test_ge_l_valley_and_gaas_direct():
    ge = EPM('Ge').critical_points()
    assert ge['L'][4] < min(ge['G'][4], ge['Delta_min']['E'])  # Ge: indirect, CBM at L (0.96 eV; Delta 1.02, Gamma2' 1.22)
    ga = EPM('GaAs').critical_points()
    assert ga['G'][4] < ga['L'][4] < ga['X'][4]            # GaAs: direct gap at Gamma
    assert abs(ga['G'][4] - 1.42) < 0.15
