"""Validate the adaptive coupling windows (ldm/ccdarksens.scan_windowed) against the stored full-grid limits.

For each configuration: spectra at coupling 1, a windowed scan into its own work directory ($DMT_WORK/ldm/<config>/winval_<analysis>),
and the ratio windowed / full-grid for the Asimov limit ('<config>|<analysis>@<variant>') and the classical one ('..._classical').
Couplings are points of the same grid, so the ratios should be 1 wherever both have a limit. Nothing is written to limits.json.
Output: audit/window_validation.json. Run: python audit/window_validation.py [config,...]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, '..'), os.path.join(HERE, '..', 'scripts')]
import run_limits as RL          # noqa: E402
from ldm import core, ccdarksens as C   # noqa: E402

AN, VAR = 'pattern_lowdc', 'p100K'
names = sys.argv[1].split(',') if len(sys.argv) > 1 else ['elastic_heavy', 'idm_exo10', 'anapole', 'vec_abs', 'fabs', 'hp_heavy_phonon_qmeas']
L = json.load(open(os.path.join(HERE, '..', 'results', 'limits.json')))
L = L.get('limits', L)
outf = os.path.join(HERE, 'window_validation.json')
def _k(m):  # limits.json stores masses to 6 decimals: match on log10(m)
    return round(float(np.log10(m)), 4)


out = json.load(open(outf)) if os.path.exists(outf) else {}
resps = {}
for n in names:
    c = RL.CONFIGS[n]
    rk = c.get('resp', 'default')
    resps.setdefault(rk, core.RESPONSES[rk]())
    masses, gs, ml = c.get('masses', RL.MASSES), c.get('gs', RL.GS), c.get('mass_label', 1.0)
    t = time.time()
    spectra = {float(m * ml): c['spec'](m, resps[rk]) for m in masses}
    t_spec = time.time() - t
    wd = os.path.join(RL.W, n, f'winval_{AN}_{VAR}')
    o = C.scan_windowed(C.SI_CARD, f'{n}_winval', c['tag'], masses * ml, gs, spectra, os.path.join(RL.W, n, 'rates'), wd,
                        analysis=AN, variant=VAR, note=c['desc'])
    t_scan = time.time() - t - t_spec
    res = {}
    RL.add_classical_multi(res, n, AN, o['mass_root'], c, VAR)
    rows = {}
    for kind, key_w, key_f in (('asimov', None, f'{n}|{AN}@{VAR}'), ('classical', f'{n}|{AN}_classical', f'{n}|{AN}@{VAR}_classical')):
        full = L.get(key_f)
        if not full:
            rows[kind] = 'no stored full-grid result'
            continue
        fm = {_k(m): u for m, u in zip(full['mchi_MeV'], full['UL'])}
        if kind == 'asimov':
            wm = {_k(m / ml): u for m, u in zip(o['mchi_MeV'], o['UL'])}
        else:
            wm = {_k(m): u for m, u in zip(res[key_w]['mchi_MeV'], res[key_w]['UL'])} if key_w in res else {}
        r, only_full, only_win = [], [], []
        for m in sorted(set(fm) | set(wm)):
            a, b = wm.get(m), fm.get(m)
            if a and b:
                r.append(a / b)
            elif b and not a:
                only_full.append(m)
            elif a and not b:
                only_win.append(m)
        rows[kind] = dict(n_both=len(r), ratio_min=min(r) if r else None, ratio_max=max(r) if r else None,
                          masses_only_full=only_full, masses_only_windowed=only_win)
    n_full = len(masses) * len(gs)
    out[n] = dict(groups=o['groups'], edge_rescanned=o['edge_rescanned'], files_written_now=o['files_written'],
                  files_window=sum(g['n'] * len(g['masses']) for g in o['groups']), files_full_grid=n_full,
                  t_spectra_s=round(t_spec, 1), t_scans_s=round(t_scan, 1), **rows)
    print(n, json.dumps({k: v for k, v in out[n].items() if k != 'groups'}), flush=True)
    json.dump(out, open(outf, 'w'), indent=1)
print('DONE')
