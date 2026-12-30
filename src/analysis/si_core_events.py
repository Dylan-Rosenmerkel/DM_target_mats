"""Measurement-matched (like-to-like) bulk events for the skipper-CCD pair-energy data (completeness item M5).

  * 5.9 keV photons (Rodrigues et al. 2020, 55Fe, 123 K): photoabsorption by K / L / valence shells by their f2 shares, photoelectron
    + core-hole relaxation (Auger, Coster-Kronig, fluorescence reabsorbed in the bulk) -> eps = 5900/<n>, F.
    (The measured peak excludes the Si escape peak, i.e. events whose K fluorescence left the device: here all photons are
    reabsorbed, which is the same selection.)
  * Compton steps (Botti et al. 2022, 130 K): a core hole (L2,3 or L1) plus a conduction electron at rest -> eps_step = B/<n>.
  * Valence deposits at the same energies for comparison (the bulk DM-like definition).
Chain: si_cascade_setup.Setup with DMT_CASC_EXT including 'core' (set by this script if absent); DMT_EXC etc. select the chain.
Usage: DMT_ABINITIO=1 [DMT_EXC=bse_align] python src/analysis/si_core_events.py photons=3000 steps=6000 jobs=4
Output: data/si_ionization/abinitio/core_events_135K{tag}.json
"""
import json, os, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [HERE, os.path.join(ROOT, 'src')]
os.environ.setdefault('DMT_CASC_EXT', 'sqwf,hi,valext,core')
D = dict(T=135.0, photons=3000, steps=6000, jobs=4)
for a in sys.argv[1:]:
    k, v = a.split('='); D[k] = type(D[k])(v)


def task(args):
    what, arg, n, seed = args
    from si_cascade_setup import Setup
    mc = Setup().build(D['T'], variant='all_XW', first='heavy', seed=seed)
    if what == 'photon':
        x = mc.pairs_photon(arg, n); E = arg
    elif what == 'step':
        x = mc.pairs_core_step(arg, n); E = mc.B[arg]
    else:
        x = mc.pairs(arg, n); E = arg
    return what, arg, float(E), np.asarray(x, int).tolist(), {k: v for k, v in mc.stats.items()}


def summ(E, x):
    x = np.asarray(x, float); m = x.mean(); v = x.var(ddof=1)
    # Fano error: var of the sample variance (4th central moment), Gaussian-free
    m4 = np.mean((x - m) ** 4); sv = np.sqrt(max(m4 - v ** 2, 0) / len(x))
    return dict(E=E, events=len(x), mean=m, eps=E / m, eps_err=E * x.std(ddof=1) / np.sqrt(len(x)) / m ** 2, fano=v / m, fano_err=sv / m)


def main():
    import abinitio_switch as AB
    from si_cascade_setup import CASC_EXT
    assert 'core' in CASC_EXT
    chunks = max(1, D['jobs'])
    tasks = []
    for c in range(chunks):
        tasks.append(('photon', 5900.0, D['photons'] // chunks, 500 + c))
        tasks += [('step', 'L23', D['steps'] // chunks, 600 + c), ('step', 'L1', D['steps'] // chunks, 700 + c)]
        tasks += [('dep', 99.4, D['steps'] // chunks, 800 + c), ('dep', 149.7, D['steps'] // chunks, 900 + c),
                  ('dep', 5900.0, D['photons'] // chunks, 1000 + c)]
    with ProcessPoolExecutor(D['jobs']) as ex:
        res = list(ex.map(task, tasks))
    out = dict(note=__doc__.split('\n')[0], chain=AB.TAG, ext=list(CASC_EXT), T=D['T'], results={}, stats=[r[4] for r in res])
    for key in sorted({(r[0], r[1]) for r in res}, key=str):
        xs = sum((r[3] for r in res if (r[0], r[1]) == key), []); E = [r[2] for r in res if (r[0], r[1]) == key][0]
        s = summ(E, xs); out['results'][f'{key[0]}:{key[1]}'] = s
        print(f"{key[0]:6s} {str(key[1]):7s} E {E:7.1f}  N {s['events']}  <n> {s['mean']:9.3f}  eps {s['eps']:.4f}+-{s['eps_err']:.4f}  F {s['fano']:.4f}+-{s['fano_err']:.4f}", flush=True)
    tag = AB.TAG + __import__('opt_suffix').opt_suffix() + '_x' + '-'.join(CASC_EXT)
    p = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio', f"core_events_{int(D['T'])}K{tag}.json")
    json.dump(out, open(p, 'w'), indent=1); print('wrote', p)


if __name__ == '__main__':
    main()
