import json, os, sys
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dmchain import spec as S, stages as ST


def _spec(tmp_path, text):
    p = tmp_path / 'x.yaml'
    p.write_text(text)
    return S.load(str(p))


def test_stage_order_and_dependencies():
    # every stage depends on itself and on everything it reads; large_q sits between package and ccdarksens
    assert ST.STAGES.index('package') < ST.STAGES.index('large_q') < ST.STAGES.index('ccdarksens') < ST.STAGES.index('limits')
    for st in ST.STAGES:
        assert st in ST.DEPENDS[st] and st in ST.RUN
    assert 'large_q' in ST.DEPENDS['ccdarksens'] and 'ionization' in ST.DEPENDS['limits']


def test_profile_new_material_and_overrides(tmp_path):
    sp = _spec(tmp_path, "name: X\nprofile: new_material\nstructure: {cif: x.cif}\nvalidate: {functionals: [pbe]}\n")
    assert sp['relax']['enabled'] and sp['relax']['mode'] == 'auto' and 'r2scan-d4' in sp['relax']['auto']['functionals']
    assert sp['validate']['enabled'] and sp['validate']['functionals'] == ['pbe']        # explicit spec wins over the profile
    assert sp['response']['gap_target_eV'] == 'auto'
    plain = _spec(tmp_path, "name: Y\nstructure: {cif: x.cif}\n")
    assert not plain['relax']['enabled'] and plain['ionization']['enabled'] and plain['large_q']['enabled']


def test_gap_target_auto(tmp_path):
    sp = _spec(tmp_path, "name: X\nprofile: new_material\nstructure: {cif: x.cif}\n")
    ws = str(tmp_path)
    with pytest.raises(ValueError):
        ST.resolve_gap_target(sp, ws)                                  # no measured gap, no validation yet
    json.dump({'gaps': {'r2scan': {'indirect': 0.4}, 'tb09': {'indirect': 0.7}, 'hse06': {'indirect': -0.01}}},
              open(os.path.join(ws, 'validation.json'), 'w'))
    assert ST.resolve_gap_target(sp, ws) == 0.7                        # HSE06 not gapped -> TB09 alone
    json.dump({'gaps': {'tb09': {'indirect': 1.56}, 'hse06': {'indirect': 1.24}}}, open(os.path.join(ws, 'validation.json'), 'w'))
    assert abs(ST.resolve_gap_target(sp, ws) - 1.40) < 1e-9          # both gapped -> their mean (GaAs)
    sp['validate']['expt_gap_eV'] = 0.63
    assert ST.resolve_gap_target(sp, ws) == 0.63                       # a measured gap always wins


def test_binding_levels_sources(tmp_path):
    sp = _spec(tmp_path, "name: X\nstructure: {cif: x.cif}\nlarge_q: {binding_eV: {'Cd 4d': 11.0}}\n")
    table, src = ST.binding_levels(sp, {'Sr', 'Cd', 'Sb'})
    assert table['Cd 4d'] == 11.0 and src['Cd 4d'].startswith('spec')
    assert src['Sb 4d'].startswith('SEMICORE_EB') and 'Ge 3d' not in table   # only elements of this material


def test_threshold_table_gap_rows(tmp_path):
    """P(n_e|E) handed to CCDarkSens: zero just below the gap, exactly one pair from E_g to 2 E_g (linear interpolation between
    0.05 eV nodes otherwise ramps P(1|E) and loses the 1e- signal of the lightest DM masses)."""
    import sys, os
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'integrations', 'ccdarksens'))
    from run_cpp_trial import threshold_table
    src = tmp_path / 't.csv'
    src.write_text(''.join(f'{e:.2f},{p1},{p2}\n' for e, p1, p2 in ((0.6, 0, 0), (0.65, 0.9, 0), (1.3, 0.8, 0.2), (2.0, 0.5, 0.5))))
    rows = [list(map(float, l.split(','))) for l in open(threshold_table(str(src), str(tmp_path / 'o.csv'), 0.63))]
    E = [r[0] for r in rows]
    assert E == sorted(E)
    at = rows[E.index(0.63)]; below = rows[E.index(0.6299)]
    assert at[1:] == [1.0, 0.0] and below[1:] == [0.0, 0.0]
    assert rows[E.index(0.65)][1:] == [1.0, 0.0]          # inside [Eg, 2Eg): forced to one pair
    assert rows[E.index(1.3)][1:] == [0.8, 0.2]           # above 2 Eg: untouched
