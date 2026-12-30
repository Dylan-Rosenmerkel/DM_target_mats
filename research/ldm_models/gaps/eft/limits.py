"""Gap A: magnetic-dipole and anapole limits before / after the electron-current correction and the large-q tail (ldm/eft.py options).

Configurations (vperp_mode, q_tail):
    before   ('dm', 'none')          the report's current numbers (audit/eft_models.py 'dm'; results/limits.json mdm/anapole @p100K)
    tail     ('dm', 'ia')            large-q IA tail only
    current  ('qedark', 'none')      QEdark-EFT-calibrated current responses only
    after    ('qedark', 'ia')        both (recommended)
    low      ('qedark_lo', 'ia')     lower rate bracket (smallest K variant - 10 %)
    high     ('qedark_hi', 'ia_slope')  upper rate bracket (largest K variant + 10 %, slope-continuous tail)
Data: DAMIC-M 2025 and SENSEI@SNOLAB 2023 recasts (audit/validation_recasts.py, audit/sensei_models.py; DAMIC-M halo).
Projection: CCDarkSens 1 kg-yr pattern_lowdc, ionization variant p100K (as scripts/run_limits.py run(); default halo), own workdir
$DMT_WORK/ldm/gaps/eft/<model>_<config>; never touches results/limits.json.
Output: gaps/eft/limits.json (+ spectra cache in the workdir).   Run (tmux): python gaps/eft/limits.py [--stage spectra|data|proj|all]
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
RM = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, RM); sys.path.insert(0, os.path.join(RM, 'audit'))
sys_argv, sys.argv = sys.argv, sys.argv[:1]
from ldm import eft, core, ccdarksens as C   # noqa: E402
import validation_recasts as V   # noqa: E402
import sensei_models as S   # noqa: E402
sys.argv = sys_argv

CONFIGS = dict(before=('dm', 'none'), tail=('dm', 'ia'), current=('qedark', 'none'), after=('qedark', 'ia'),
               low=('qedark_lo', 'ia'), high=('qedark_hi', 'ia_slope'))
MODELS = dict(magnetic_dipole='MDM', anapole='ANA')
HEAD = [3.0, 5.0, 10.0, 15.0, 30.0, 100.0, 1000.0]
M_DATA = np.unique(np.round(np.concatenate([np.geomspace(0.5, 1000.0, 19), HEAD]), 6))
M_PROJ = np.geomspace(0.001, 1000.0, 31)[15:]            # scripts/run_limits.py MASSES above 0.6 MeV (lighter: no rate)
GS = np.geomspace(1e-48, 1e-26, 22 * 6 + 1)
W = os.path.join(core.dmt_expand('~/work'), 'ldm', 'gaps', 'eft')
OUT = os.path.join(HERE, 'limits.json')


def spec_file(kind, model, cfg, m):
    return os.path.join(W, 'spectra', f'{kind}_{model}_{cfg}_{m:.6f}.npz')


def _one(args):
    kind, model, cfg, m = args
    f = spec_file(kind, model, cfg, m)
    if os.path.exists(f):
        return f
    vm, qt = CONFIGS[cfg]
    resp = _RESP[0]
    halo = V.DAMICM_HALO if kind == 'data' else None
    E, R = eft.spectrum_sigma(resp, m * 1e6, model, 1.0, halo=halo, vperp_mode=vm, q_tail=qt)
    np.savez(f, E=E, R=R)
    return f


_RESP = [None]


def _init():
    _RESP[0] = eft.attach_unscreened(core.default_response())


def stage_spectra(nproc=4):
    from multiprocessing import Pool
    os.makedirs(os.path.join(W, 'spectra'), exist_ok=True)
    jobs = [(k, mo, c, m) for k, ms in (('data', M_DATA), ('proj', M_PROJ)) for mo in MODELS for c in CONFIGS for m in ms[::-1]]
    t = time.time()
    with Pool(nproc, initializer=_init) as p:
        for i, _ in enumerate(p.imap_unordered(_one, jobs)):
            if i % 25 == 0:
                print(f'spectra {i}/{len(jobs)} {time.time() - t:.0f} s', flush=True)


def load(kind, model, cfg, m):
    d = np.load(spec_file(kind, model, cfg, m))
    return d['E'], d['R']


def to_coupling(model, sig, m):
    if sig is None:
        return None
    G = eft.coupling_from_sigma(model, sig, m * 1e6)
    return float(G * (1e9 if model == 'magnetic_dipole' else 1e18))      # GeV^-1 (g/Lambda) or GeV^-2 (g/Lambda^2)


def stage_data(res):
    for model in MODELS:
        for cfg in CONFIGS:
            for exp, fn in (('damicm2025', lambda E, R: V.damicm_limit(V.bin_rates(E, R, V.rk_probs(E)))), ('snolab2023', S.snolab)):
                sig = []
                for m in M_DATA:
                    E, R = load('data', model, cfg, m)
                    if len(E) < 2 or not np.any(R > 0):
                        sig.append(None); continue
                    u = fn(E, R)
                    u = u[0] if isinstance(u, (tuple, list, np.ndarray)) else u
                    sig.append(None if u is None else float(u))       # rate computed at sigma_e-bar = 1 cm^2 -> limit on sigma
                res[f'{model}|{cfg}|{exp}'] = dict(mchi_MeV=M_DATA.tolist(), sigma_bar=sig, coupling=[to_coupling(model, s, m) for s, m in zip(sig, M_DATA)])
                print(model, cfg, exp, 'done', flush=True)
                json.dump(res, open(OUT, 'w'), indent=1)


def stage_proj(res):
    for model, tag in MODELS.items():
        for cfg in CONFIGS:
            t = time.time()
            wd = os.path.join(W, f'{model}_{cfg}')
            rates = os.path.join(wd, 'rates')
            C.write_rate_grid(lambda m: load('proj', model, cfg, m), 'Si', tag, M_PROJ, GS, rates, note=f'gaps/eft {model} {cfg}')
            out = C.scan(C.SI_CARD, f'gapA_{model}_{cfg}_p100K', tag, M_PROJ, GS, rates, os.path.join(wd, 'pattern_lowdc_p100K'),
                         analysis='pattern_lowdc', variant='p100K')
            ul = [u if u < 0.9 * GS[-1] else None for u in out['UL']]
            ms = out['mchi_MeV']
            cl = C.classical_limits(out['root_file']) if out.get('root_file') and os.path.exists(out['root_file']) else None
            ulc = [u if (u and f in ('ok', 'poor_fit')) else None for u, f in zip(cl['UL'], cl['flag'])] if cl else None
            res[f'{model}|{cfg}|proj_p100K'] = dict(mchi_MeV=ms, sigma_bar=ul, coupling=[to_coupling(model, s, m) for s, m in zip(ul, ms)])
            if ulc:
                res[f'{model}|{cfg}|proj_p100K_classical'] = dict(mchi_MeV=cl['mchi_MeV'], sigma_bar=ulc,
                                                                  coupling=[to_coupling(model, s, m) for s, m in zip(ulc, cl['mchi_MeV'])])
            print(model, cfg, 'proj', f'{time.time() - t:.0f} s', flush=True)
            json.dump(res, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', default='all')
    ap.add_argument('--nproc', type=int, default=4)
    a = ap.parse_args()
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    res['doc'] = __doc__.split('Output')[0].strip()
    res['configs'] = {k: list(v) for k, v in CONFIGS.items()}
    if a.stage in ('spectra', 'all'):
        stage_spectra(a.nproc)
    if a.stage in ('data', 'all'):
        stage_data(res)
    if a.stage in ('proj', 'all'):
        stage_proj(res)
    json.dump(res, open(OUT, 'w'), indent=1)
