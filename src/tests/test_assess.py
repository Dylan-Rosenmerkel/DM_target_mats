"""dmchain.assess: the gap-trust rules reproduce the benchmark verdicts (trusted materials within their uncertainty, failures flagged)."""
import glob
import json
import os

import pytest

from dmchain.assess import assess_gap, ordering_swapped

REPO = os.path.join(os.path.dirname(__file__), '..', '..')


def _bench():
    out = {}
    for f in glob.glob(os.path.join(REPO, 'data', 'benchmarks', 'bench_*_*.json')):
        m, xc = os.path.basename(f)[6:-5].rsplit('_', 1)
        d = json.load(open(f))
        out.setdefault(m, [d['eg_expt'], {}])[1][xc] = {'indirect': d['signed_gap'], 'signed_gap': d['signed_gap']}
    return out


BENCH = _bench()
TRUSTED = {'Si', 'GaAs', 'Ge', 'GaSb'}


@pytest.mark.parametrize('mat', sorted(BENCH))
def test_benchmark_verdicts(mat):
    eg, gaps = BENCH[mat]
    r = assess_gap(gaps)
    if mat in TRUSTED:
        assert r['decision'] == 'dft' and not r['flags']
        assert abs(r['gap_target_eV'] - eg) <= r['uncertainty_eV']          # measured gap inside the stated uncertainty
    else:
        assert r['run_gw'] and r['flags'], (mat, r)


def test_explicit_and_measured_skip_gw():
    gaps = {'pbe': {'indirect': 0.08}, 'r2scan': {'indirect': 0.10}}
    assert assess_gap(gaps, explicit_target=0.025)['decision'] == 'given'
    assert not assess_gap(gaps, expt_gap=0.025)['run_gw']
    zr = assess_gap(gaps)                                                     # ZrTe5 blind: narrow gap -> GW
    assert zr['run_gw'] and 'small_gap' in zr['flags']


def test_gw_result_used_and_disabled_gw():
    gaps = {'r2scan': {'indirect': 0.10}, 'tb09': {'indirect': 0.59}}
    assert assess_gap(gaps, gw_result={'gap_eV': 0.45})['gap_target_eV'] == 0.45
    r = assess_gap(gaps, gw_mode=False)
    assert r['decision'] == 'dft_flagged' and not r['run_gw'] and r['uncertainty_eV'] >= 0.49


def test_ordering_swap():
    a = {'vbm': {'Te-p': 0.9, 'Zr-d': 0.1}, 'cbm': {'Te-p': 0.2, 'Zr-d': 0.8}}
    b = {'vbm': {'Te-p': 0.2, 'Zr-d': 0.8}, 'cbm': {'Te-p': 0.9, 'Zr-d': 0.1}}
    assert ordering_swapped(a, b) and not ordering_swapped(a, a)
    gaps = {'pbe': {'indirect': 0.5, 'edge_char': a}, 'tb09': {'indirect': 0.6, 'edge_char': b}}
    assert 'ordering' in assess_gap(gaps)['flags']


def test_pbe_only_is_not_trusted():
    r = assess_gap({'pbe': {'indirect': 0.61}})
    assert r['run_gw'] and 'no_trusted_functional' in r['flags'] and r['gap_target_eV'] == 0.61
