"""'x better than Si' for every target, against two Si reference curves (2026-11-25, open item: switch the Si reference to the measured yield).

Si reference limits (CCDarkSens C++, 1 kg yr, same analyses as the targets):
  p100K     : CCDarkSens' p100K ionization table (fitted to Canfield's 300 K photon data) -> cpp_scan_Si_<med>_lq[_ne20].json
              (identical to cpp_scan_Si_<med>_<an>_p100K_v2026-11-25.json);
  lewis2025 : the measured Si yield (Lewis et al. 2025, 163 K p1/p2 below ~8 eV, blended to p100K by 10 eV; card variant 'lewis2025')
              -> cpp_scan_Si_<med>_<an>_lewis2025_v2026-11-25.json. Now the default Si reference.
Targets: our chain limits (limits.json, key '<an>|<med>|cascade_mc', the first-principles cascade yield of each target).
Ratio = sigma_UL(Si) / sigma_UL(target) at fixed masses (log-log interpolation; > 1 means the target is better).
Output: data/benchmarks/better_than_si.json and a printed table.
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
W = dmt_expand('~/work'); I = os.path.join(ROOT, 'data', 'benchmarks', 'integration')
CEIL = 1e-21
MASSES = [0.5, 1.0, 2.0, 5.0, 10.0, 100.0]
AN = {'pattern_lowdc': ('lq', 'pattern'), 'ne20_dc1e3': ('lq_ne20', 'ne20')}
TARGETS = {'SrCd2Sb2': f'{W}/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100_soc/limits.json',
           'SrCd2As2': f'{W}/dmchain/SrCd2As2/newmat/limits.json',
           'GaAs': f'{W}/dmchain/GaAs/newmat/limits.json',
           'SrSn2Sb2': f'{W}/dmchain/SrSn2Sb2/densek_kp/limits.json',
           'SrSn2As2': f'{W}/dmchain/SrSn2As2/densek_wan/limits.json'}


def curve(r, ceil=CEIL):
    m, s = np.asarray(r['mchi_MeV'], float), np.asarray(r['sigma_UL_cm2'], float)
    ok = np.isfinite(s) & (s > 0) & (s < ceil)
    return m[ok], s[ok]


def at(c, m):
    x, y = c
    if not len(x) or m < x.min() or m > x.max():
        return None
    return float(np.exp(np.interp(np.log(m), np.log(x), np.log(y))))


out = dict(masses_MeV=MASSES, ratios={})
for an, (lq, an2) in AN.items():
    for med in ('heavy', 'light'):
        si = {'p100K': curve(json.load(open(f'{I}/cpp_scan_Si_{med}_{lq}.json'))['result'], 0.99e-26),           # grid top = no limit
              'lewis2025': curve(json.load(open(f'{I}/cpp_scan_Si_{med}_{an2}_lewis2025_v2026-11-25.json'))['result'], 0.99e-26)}
        for t, path in TARGETS.items():
            try:
                r = json.load(open(path))['limits'][f'{an}|{med}|cascade_mc']
            except (FileNotFoundError, KeyError):
                continue
            if not r:
                continue
            c = curve(r)
            row = {}
            for ref, sc in si.items():
                row[ref] = []
                for m in MASSES:
                    a, b = at(sc, m), at(c, m)
                    row[ref].append(None if (a is None or b is None) else a / b)
            out['ratios'][f'{t}|{an}|{med}'] = row
            fmt = lambda v: '   -  ' if v is None else f'{v:6.2f}'
            print(f'{t:9s} {an:13s} {med:5s} p100K    ' + ' '.join(fmt(v) for v in row['p100K']))
            print(f'{"":9s} {"":13s} {"":5s} lewis2025' + ' '.join(fmt(v) for v in row['lewis2025']))
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'better_than_si.json'), 'w'), indent=1)
print('masses (MeV):', MASSES)
