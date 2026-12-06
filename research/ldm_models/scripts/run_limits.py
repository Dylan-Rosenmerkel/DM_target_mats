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
from ldm import core, inelastic as I, higgs_portal as H, fermionic_absorption as FA, ccdarksens as C        # noqa: E402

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


def hp_spectrum(m_MeV, resp, m_phi_eV=np.inf, channels=('migdal', 'nuclear', 'electron'), dE=0.05):
    """Higgs portal at sigma_n = 1 cm^2: Migdal (electronic energy) + quenched nuclear recoils + DM-electron scattering (with the
    fixed Higgs-portal ratio sigma_e/sigma_n), summed on one electron-equivalent energy grid."""
    m = m_MeV * 1e6
    E = np.arange(resp['E_gap_eV'], 50.0 + 0.5 * dE, dE)
    R = np.zeros_like(E)
    if 'migdal' in channels:
        Em, Rm = H.migdal_spectrum(resp, m, 1.0, m_phi_eV, dE=dE)
        if len(Em):
            R += np.interp(E, Em, Rm, left=0.0, right=0.0)
    if 'nuclear' in channels:
        En, Rn = H.nuclear_ee_spectrum(m, 1.0, m_phi_eV, dE=dE)
        R += np.interp(E, En, Rn, left=0.0, right=0.0)
    if 'electron' in channels:
        mphi = m_phi_eV if np.isfinite(m_phi_eV) else 1e12
        Ee, Re = core.spectrum(resp, m, dE=dE, sigma_e_cm2=H.sigma_e_over_sigma_n(m, mphi), m_med_eV=m_phi_eV)
        if len(Ee):
            R += np.interp(E, Ee, Re, left=0.0, right=0.0)
    keep = R > 0
    if not keep.any():
        return np.array([]), np.array([])
    i1 = np.where(keep)[0][-1] + 1
    return E[:i1], R[:i1]


CONFIGS['hp_heavy'] = dict(tag='HPheavy', spec=lambda m, r: hp_spectrum(m, r), coupling='sigma_n [cm^2]',
                           desc='Higgs portal, heavy scalar: Migdal + nuclear recoil (Lindhard) + electron scattering')
CONFIGS['hp_migdal_only'] = dict(tag='HPmig', spec=lambda m, r: hp_spectrum(m, r, channels=('migdal',)), coupling='sigma_n [cm^2]',
                                 desc='Higgs portal, heavy scalar: Migdal only (comparison with DAMIC-M 2025 Migdal)')


CONFIGS['edm'] = dict(tag='EDM', coupling='sigma_e [cm^2] (F_DM = alpha m_e / q)',
                      spec=lambda m, r: core.spectrum(r, m * 1e6, extra_q_weight=lambda q: (core.Q0 / q) ** 2),
                      desc='electric-dipole DM: |F_DM|^2 = (alpha m_e/q)^2 (photon exchange with a dipole vertex)')


CONFIGS['fabs'] = dict(tag='FAbs', coupling='sigma_e = m^2/(4 pi Lambda^4) [cm^2]', masses=np.geomspace(1.2e-3, 20e-3, 13),
                       gs=np.geomspace(1e-56, 1e-38, 18 * 6 + 1), spec=lambda m, r: FA.spectrum(r, m * 1e6),
                       desc='fermionic absorption chi e -> nu e (vector operator), keV DM')


def register(name, cfg):
    CONFIGS[name] = cfg


def save(res_f, new):
    """Merge into the results file (re-read first, so several runs can share it)."""
    cur = json.load(open(res_f)) if os.path.exists(res_f) else {}
    cur.update(new)
    json.dump(cur, open(res_f + '.tmp', 'w'), indent=1)
    os.replace(res_f + '.tmp', res_f)


def run(names, analyses, variant='cascade_mc', ideal=True):
    resp = core.si_response()
    res_f = os.path.join(ROOT, 'results', 'limits.json')
    res = {}
    for n in names:
        c = CONFIGS[n]
        t = time.time()
        rates = os.path.join(W, n, 'rates')
        masses, gs = c.get('masses', MASSES), c.get('gs', GS)
        info = C.write_rate_grid(lambda m: c['spec'](m, resp), 'Si', c['tag'], masses, gs, rates, note=c['desc'])
        if ideal:
            n_ul = core.poisson_ul(0)
            ul = []
            for m in masses:
                E, R = c['spec'](m, resp)
                cnt = core.counts_above(E, R, 2, 1.0)
                ul.append(n_ul / cnt if cnt > 0 else None)
            res[f'{n}|ideal_ne2'] = dict(mchi_MeV=list(masses), UL=ul, desc=c['desc'], coupling=c['coupling'])
        for an in analyses:
            out = C.scan(C.SI_CARD, f'{n}_{an}', c['tag'], masses, gs, rates, os.path.join(W, n, an), analysis=an, variant=variant)
            ul = [u if u < 0.9 * gs[-1] else None for u in out['UL']]
            res[f'{n}|{an}'] = dict(mchi_MeV=out['mchi_MeV'], UL=ul, desc=c['desc'], coupling=c['coupling'], variant=variant)
            save(res_f, res)
            ok = [(m, u) for m, u in zip(out['mchi_MeV'], ul) if u]
            print(f'{n}|{an}: {len(ok)} masses, best {min(u for _, u in ok):.2e}' if ok else f'{n}|{an}: no limit',
                  f'({time.time() - t:.0f} s)', flush=True)
        save(res_f, res)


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
