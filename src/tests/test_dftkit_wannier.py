import pytest
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dftkit.wannier import WannierTB, toy_two_band_chain, win_file, count_wann


def test_toy_chain_gap_and_velocity():
    tb = toy_two_band_chain(t=1.0, delta=0.3)
    # H(k) = [[d, 2t cos 2pi k],[2t cos 2pi k, -d]] -> E = +-sqrt(d^2 + 4 t^2 cos^2(2 pi k)); min gap 2d at k=1/4
    g = tb.find_gap(nocc=1, ngrid=16)
    assert abs(g['direct'] - 0.6) < 1e-5 and abs(g['indirect'] - 0.6) < 1e-5
    assert abs(g['k_direct'][0] % 0.5 - 0.25) < 1e-3
    # velocity at gap minimum along x: dE/dk -> 0 at k=1/4 for both bands
    v = tb.velocity([0.25, 0, 0], band=1)
    assert abs(v[0]) < 1e-3


def test_hr_roundtrip(tmp_path):
    tb = toy_two_band_chain()
    p = tmp_path / "toy_hr.dat"
    with open(p, "w") as f:
        f.write("toy\n2\n3\n1 1 1\n")
        for r, H in zip(tb.R.astype(int), tb.H):
            for n in range(2):
                for m in range(2):
                    f.write(f"{r[0]} {r[1]} {r[2]} {m+1} {n+1} {H[m,n].real:.8f} {H[m,n].imag:.8f}\n")
    tb2 = WannierTB.from_hr_dat(str(p), cell=np.eye(3) * 3)
    k = np.random.rand(5, 3)
    assert np.allclose(tb.eig(k), tb2.eig(k))


def test_win_file_srsn2as2():
    pytest.importorskip("ase")   # needs the dft layer (pip install -e .[dft])
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "dft", "SrSn2As2"))
    import qeio
    at = qeio.structure()
    assert count_wann(at, {'Sn': ['s', 'p'], 'As': ['p']}) == 28
    txt = win_file(at, ['Sn:s;p', 'As:p'], (4, 4, 4), 28, 40, dis_win=(5, 18), dis_froz=(9, 11.5))
    assert 'num_wann = 28' in txt and txt.count('\n  0.') >= 64
