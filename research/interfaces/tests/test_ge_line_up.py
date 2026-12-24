import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import ge_line_up as G
import site_deform as D


def test_volume_strain_and_one_element_stack():
    assert abs(G.volume_strain(G.S.C.A_SI / 4, G.S.C.A_SI)) < 1e-12 and G.volume_strain(1.485, 5.764) < -0.05
    c, sym, frac = D.cell('Ge', 5.764, 5.764, 0.02); assert sym == ['Ge'] * 16
