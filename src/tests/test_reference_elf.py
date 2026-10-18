import os, sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dmtargets.reference_elf import ReferenceELF, DARKELF_DATA, HBARC_EV_A
from dmtargets import rates as R


def _write_table(tmp_path, om, kk, e1f, e2f, target="X"):
    d = tmp_path / target
    d.mkdir()
    rows = [(o, k, e1f(o, k), e2f(o, k)) for o in om for k in kk]   # k fastest, as in DarkELF files
    with open(d / f"{target}_test.dat", "w") as f:
        f.write("citation line\n")
        for r in rows:
            f.write("%.10e %.10e %.10e %.10e\n" % r)
    (d / f"{target}.yaml").write_text("rhoT : 2.5  # g/cm^3\nE_gap : 1.0\ne0 : 3.0\natoms: ['X']\n")
    return ReferenceELF.from_darkelf(target, f"{target}_test.dat", datadir=str(tmp_path))


def test_synthetic_table_units_and_interpolation(tmp_path):
    om = np.array([0.0, 1.0, 2.5, 5.0])
    kk = np.array([0.0, 1000.0, 3000.0])                  # eV
    e1f = lambda o, k: 10.0 - o + k / 1000.0             # linear in both -> interpolation exact
    e2f = lambda o, k: 0.5 * o
    ref = _write_table(tmp_path, om, kk, e1f, e2f)
    assert ref.eps1.shape == (4, 3) and ref.meta["rhoT"] == 2.5 and ref.meta["E_gap"] == 1.0
    Q, W = np.array([500.0, 2000.0]), np.array([1.7, 3.3])
    e1, e2 = e1f(W, Q), e2f(W, Q)
    assert np.allclose(ref(Q, W), e2 / (e1**2 + e2**2))
    # q in 1/A helper
    assert np.allclose(ref.elf_invA(Q / HBARC_EV_A, W), ref(Q, W))
    # outside the grid: eps -> 1 + 0i, ELF -> 0 (DarkELF fill values)
    assert ref(np.array([4000.0]), np.array([2.0]))[0] == 0.0
    assert ref(np.array([500.0]), np.array([6.0]))[0] == 0.0


@pytest.mark.skipif(not os.path.exists(os.path.join(DARKELF_DATA, "Si", "Si_gpaw_withLFE.dat")),
                    reason="DarkELF data not available")
def test_darkelf_si_table_and_rate_regression():
    ref = ReferenceELF.from_darkelf("Si")
    assert ref.eps1.shape == (96, 2094)
    assert abs(ref.kmax - 22545.0) < 1 and abs(ref.eps1[0, 0] - 9.1353) < 1e-3   # eps_inf(GPAW, LFE) ~ 9.1 at q->0
    # rates.py on the DarkELF ELF vs DarkELF itself (git 2f01cd5, DarkELF set to our SHM 220/232/544 km/s, 0.3 GeV/cm^3,
    # sigma_e 1e-37 cm^2, omega > 1.11 eV, m_chi 10 MeV): R_electron = 4.809e4 (heavy), 7901 (light) /kg/yr
    # (data/benchmarks/darkelf_rate_check.json). Agreement 0.6% / 0.9%; tolerance 3%.
    for med, de in [("heavy", 4.809e4), ("light", 7901.0)]:
        r = R.scatter_rate_per_sigma(ref, 1e7, ref.meta["rhoT"], med, E_th=ref.meta["E_gap"]) * 1e-37
        assert abs(r / de - 1) < 0.03, (med, r, de)
