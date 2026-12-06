"""90% CL projected limits for the models of research/ldm_models through CCDarkSens (C++ profile likelihood, full Si response).

Each configuration = (model, fixed parameters) -> rate grid over (m_chi, coupling) -> scan -> coupling_UL(m_chi). Also the
background-free "ideal" limit (n_e >= 2, 1 kg-yr, step ionization model) for a transparent cross-check.
Output: research/ldm_models/results/limits.json (keyed '<config>|<analysis>'), rate grids and ROOT files in $DMT_WORK/ldm.

Usage: python research/ldm_models/scripts/run_limits.py --configs idm_exo10,idm_endo3 [--analyses pattern_lowdc,ne20_dc1e3]
       python research/ldm_models/scripts/run_limits.py --list
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
sys.path.insert(0, ROOT)
from ldm import core, inelastic as I, ccdarksens as C        # noqa: E402

W = core.dmt_expand('~/work/ldm')
MASSES = np.geomspace(0.001, 1000.0, 31)          # MeV, 5 per decade
GS = np.geomspace(1e-48, 1e-26, 22 * 6 + 1)        # coupling grid (cm^2), 6 per decade


def cfg_inelastic(delta):
    def spec(m_MeV, resp):
        return I.spectrum(resp, m_MeV * 1e6, delta)
    tag = f"iDM{'exo' if delta < 0 else 'endo'}{abs(delta):g}"
    return dict(tag=tag, spec=spec, coupling='f_in*sigma_e [cm^2]',
                desc=f'pseudo-Dirac DM, heavy dark photon, delta = {delta:+g} eV ({"exothermic" if delta < 0 else "endothermic"})')


CONFIGS = {f'idm_exo{d}': cfg_inelastic(-float(d)) for d in (2, 5, 10, 20, 50)}
CONFIGS.update({f'idm_endo{d}': cfg_inelastic(float(d)) for d in (1, 3, 10)})
CONFIGS['elastic_heavy'] = dict(tag='heavy', spec=lambda m, r: core.spectrum(r, m * 1e6), coupling='sigma_e [cm^2]',
                                desc='elastic heavy mediator (reference, compare to the standard DAMIC-M analysis)')


def register(name, cfg):
    CONFIGS[name] = cfg


def run(names, analyses, variant='cascade_mc', ideal=True):
    resp = core.si_response()
    res_f = os.path.join(ROOT, 'results', 'limits.json')
    res = json.load(open(res_f)) if os.path.exists(res_f) else {}
    for n in names:
        c = CONFIGS[n]
        t = time.time()
        rates = os.path.join(W, n, 'rates')
        info = C.write_rate_grid(lambda m: c['spec'](m, resp), 'Si', c['tag'], MASSES, GS, rates, note=c['desc'])
        if ideal:
            n_ul = core.poisson_ul(0)
            ul = []
            for m in MASSES:
                E, R = c['spec'](m, resp)
                cnt = core.counts_above(E, R, 2, 1.0)
                ul.append(n_ul / cnt if cnt > 0 else None)
            res[f'{n}|ideal_ne2'] = dict(mchi_MeV=list(MASSES), UL=ul, desc=c['desc'], coupling=c['coupling'])
        for an in analyses:
            out = C.scan(C.SI_CARD, f'{n}_{an}', c['tag'], MASSES, GS, rates, os.path.join(W, n, an), analysis=an, variant=variant)
            ul = [u if u < 0.9 * GS[-1] else None for u in out['UL']]
            res[f'{n}|{an}'] = dict(mchi_MeV=out['mchi_MeV'], UL=ul, desc=c['desc'], coupling=c['coupling'], variant=variant)
            json.dump(res, open(res_f, 'w'), indent=1)
            ok = [(m, u) for m, u in zip(out['mchi_MeV'], ul) if u]
            print(f'{n}|{an}: {len(ok)} masses, best {min(u for _, u in ok):.2e}' if ok else f'{n}|{an}: no limit',
                  f'({time.time() - t:.0f} s)', flush=True)
        json.dump(res, open(res_f, 'w'), indent=1)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--configs', default='')
    ap.add_argument('--analyses', default='pattern_lowdc')
    ap.add_argument('--list', action='store_true')
    a = ap.parse_args()
    if a.list:
        for k, v in CONFIGS.items():
            print(k, ':', v['desc'])
        sys.exit()
    run([s for s in a.configs.split(',') if s], [s for s in a.analyses.split(',') if s])
