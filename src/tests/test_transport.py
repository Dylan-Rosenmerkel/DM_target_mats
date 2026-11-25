import math
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from dmtargets.transport import TransportCard, SI_DAMICM


def test_si_reproduces_ccdarksens_defaults():
    assert abs(SI_DAMICM.A_um2() / 803.25 - 1) < 0.01
    assert abs(SI_DAMICM.b_umInv() / 6.5e-4 - 1) < 0.02
    assert SI_DAMICM.fully_depleted()


def test_full_depletion_threshold_consistent():
    c = TransportCard('x', eps_r=12.0, Eg_eV=1.0, N_net_cm3=1e12, V_bias=50.0, thickness_um=300.0)
    nmax = c.N_max_cm3()
    c2 = TransportCard('x', eps_r=12.0, Eg_eV=1.0, N_net_cm3=nmax, V_bias=50.0, thickness_um=300.0)
    assert abs(c2.V_full_depletion() / 50.0 - 1) < 1e-9


def test_survival_limits():
    long = TransportCard('x', eps_r=11.7, Eg_eV=1.1, N_net_cm3=2e10, V_bias=24, tau_s=1e3)
    short = TransportCard('x', eps_r=11.7, Eg_eV=1.1, N_net_cm3=2e10, V_bias=24, tau_s=1e-15)
    assert long.mean_survival() > 0.9999
    assert short.mean_survival() < 0.01
    # survival = exp(-t/tau) with t = sigma^2/(2D): check at one depth against the drift time computed directly
    z = 400.0
    s2 = long.sigma_um(z) ** 2 * 1e-8                      # cm^2
    t = s2 / (2 * long.D_cm2s())
    assert abs(long.survival(z) - math.exp(-t / long.tau_s)) < 1e-12


def test_dark_current_falls_with_gap_and_temperature():
    a = TransportCard('a', eps_r=12, Eg_eV=1.1, T_K=140)
    b = TransportCard('b', eps_r=12, Eg_eV=0.5, T_K=140)
    assert b.dark_current_per_pix_day() > 1e6 * a.dark_current_per_pix_day()
    T = b.T_for_dark_current(1e-3)
    assert abs(math.log10(b.dark_current_per_pix_day(T)) + 3) < 1e-3


def test_vsub_rule_and_pcc():
    from dmtargets.transport import inverse_b_um, pcc_efficiency, depth_survival
    import numpy as np
    # user's empirical rule 1/b = 10.4 um/V * V + 334.5 um follows from uniform doping with d = 669 um, N = 9.3e10 cm^-3
    for V in (35.0, 45.0, 70.0):
        assert abs(inverse_b_um(V, 9.29e10, 669.0) - (10.4 * V + 334.5)) < 1.0
    assert pcc_efficiency(669.0, 669.0, 5.0) == 0.0 and pcc_efficiency(664.0, 669.0, 5.0) == 1.0
    assert abs(pcc_efficiency(666.5, 669.0, 5.0) - 0.5) < 1e-12
    p = depth_survival(238.0, 1.32e-3, 669.0, 0.0, nz=669, pcc_w_um=5.0)
    assert abs((1 - p.mean()) - 2.5 / 669.0) < 2e-3          # mean loss = (w/2)/d for a linear ramp
