"""Structure sources typed into the spec (manual, materials_project cache, calculate) and the transport stage's value resolution."""
import json, os, sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from dmchain import spec as S          # noqa: E402

REPO = S.REPO


def test_manual_spacegroup_matches_cif():
    pytest.importorskip("ase")   # needs the dft layer (pip install -e .[dft])
    from ase.io import read
    m = dict(spacegroup=63, cellpar=[3.9797, 14.470, 13.676, 90, 90, 90],
             sites=[['Zr', 0, 0.316, 0.25], ['Te', 0, 0.663, 0.25], ['Te', 0, 0.934, 0.151], ['Te', 0, 0.209, 0.434]],
             source='literature (as dft/ZrTe5/ZrTe5_expt.cif)')
    a = S.manual_structure(m)
    b = read(os.path.join(REPO, 'dft', 'ZrTe5', 'ZrTe5_expt.cif'))
    assert a.get_chemical_formula() == b.get_chemical_formula() == 'Te20Zr4'
    assert abs(a.get_volume() - b.get_volume()) < 1e-3


def test_manual_full_site_list_si():
    pytest.importorskip("ase")   # needs the dft layer (pip install -e .[dft])
    a = 5.431
    m = dict(lattice=[[0, a / 2, a / 2], [a / 2, 0, a / 2], [a / 2, a / 2, 0]], sites=[['Si', 0, 0, 0], ['Si', 0.25, 0.25, 0.25]])
    at = S.manual_structure(m)
    d = at.get_distance(0, 1, mic=True)
    assert abs(d - a * np.sqrt(3) / 4) < 1e-6


def test_materials_project_needs_cache_or_key(tmp_path, monkeypatch):
    pytest.importorskip("ase")   # needs the dft layer (pip install -e .[dft])
    monkeypatch.delenv('MP_API_KEY', raising=False)
    with pytest.raises(RuntimeError, match='structure.manual'):
        S.mp_structure({'id': 'mp-000000', 'cache': str(tmp_path / 'none.cif')}, 'X')
    from ase.build import bulk
    from ase.io import write
    write(tmp_path / 'mp.cif', bulk('Si', 'diamond', a=5.431), format='cif')
    at = S.mp_structure({'id': 'mp-149', 'cache': str(tmp_path / 'mp.cif')}, 'Si')
    assert len(at) == 2


def test_calculate_turns_on_relaxation(tmp_path):
    p = tmp_path / 's.yaml'
    p.write_text("name: X\nstructure: {bulk: {name: Si, crystalstructure: diamond, a: 5.43}, calculate: {mode: z}}\n")
    sp = S.load(str(p))
    assert sp['relax']['enabled'] and sp['relax']['mode'] == 'auto'
    assert sp['relax']['auto']['mode'] == 'z' and sp['relax']['auto']['prefer'][0] == 'r2scan-d4'


def test_transport_stage_manual_and_calculated(tmp_path):
    from dmchain import stages as ST
    ws = str(tmp_path)
    np.savez(os.path.join(ws, 'response.npz'), q_c=np.array([[0.01, 0, 0], [0.1, 0, 0]]), eps_lf_0=np.array([[11.9 + 0j]]), egap=1.12)
    # parabolic DOS with m = 0.5 m_e (per spin per cell, V = 40 A^3)
    V, m = 40.0, 0.5
    E = np.linspace(0, 1, 2001); g = V / (4 * np.pi ** 2) * (m / 3.80998) ** 1.5 * np.sqrt(E)
    np.savez(os.path.join(ws, 'dos_pbe_x.npz'), Ec=E, gc=g, Ev=E, gv=2 * g, volume_A3=V)
    sp = {'name': 'X', 'response': {'gap_target_eV': None}, 'validate': {},
          'transport': dict(S.DEFAULTS['transport'], enabled=True, N_net_cm3=2e10, V_bias=30.0, mu_cm2Vs=2000.0,
                            mu_cm2Vs_source='measured (test)')}
    out = ST.run_transport(sp, ws)
    r = json.load(open(os.path.join(ws, 'transport.json')))
    assert abs(r['card']['eps_r'] - 11.9) < 1e-9 and abs(r['card']['Eg_eV'] - 1.12) < 1e-9
    assert abs(r['card']['m_dos_e'] - 0.5) < 0.01 and abs(r['card']['m_dos_h'] - 0.5 * 2 ** (2 / 3)) < 0.01
    assert r['sources']['mu_cm2Vs'] == 'measured (test)' and r['sources']['eps_r'].startswith('calculated')
    assert out['fully_depleted'] and r['ccdarksens_block']['diffusion']['A_um2'] > 0
    sp['transport']['tau_s'] = 'calculate'
    with pytest.raises(ValueError, match='sample property'):
        ST.run_transport(sp, ws)
