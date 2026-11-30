"""Dense-k loss-function tables for SrSn2As2 (low-energy region the 8^3 DFT response cannot resolve).

  python dense_k_elf.py wannier   -> ~/work/wannier_elf/wannier_elf.npz   (PBE+SOC Wannier TB, scissor to 47 meV, two-level k grid)
  python dense_k_elf.py kp        -> ~/work/wannier_elf/kp_elf.npz        (r2SCAN+SOC 3D BHZ k.p model, dense ball around Gamma)

Both use the same background kappa_bg (r2SCAN RPA+LF, 8^3, w_c = 0.3 eV: x 19.59, z 11.48) as the existing k.p splice (s8).
Each q is checkpointed (a container restart resumes at the next q).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'src'))
OUT = dmt_expand('~/work/wannier_elf'); os.makedirs(OUT, exist_ok=True)
KAPPA = (19.59476534345767, 11.479965322470619)
GAP = 0.04694375195420353                    # r2SCAN+SOC target gap of the chain response (validation.json)
QMAGS = np.geomspace(0.02, 0.6, 12)          # 1/A
NDIR = 4


def run(name, compute_q, w):
    path = os.path.join(os.environ.get('OUTDIR', OUT), f'{name}_elf.npz')
    done = dict(np.load(path)) if os.path.exists(path) else {}
    elf = done.get('elf', np.full((len(QMAGS), len(w)), np.nan)); IM = done.get('im', elf.copy()); RE = done.get('re', elf.copy())
    for i, qm in enumerate(QMAGS):
        if np.isfinite(elf[i]).all():
            continue
        t = time.time(); elf[i], IM[i], RE[i] = compute_q(qm)
        np.savez(path, q_invA=QMAGS, omega_eV=w, elf=elf, im=IM, re=RE, kappa_bg=np.array(KAPPA), gap=GAP)
        print(f'[{name}] q = {qm:.4f} 1/A  {time.time() - t:.0f} s', flush=True)
    print(f'[{name}] done -> {path}', flush=True)


if sys.argv[1] == 'wannier':
    from dftkit.wannier import WannierTB
    from dmtargets import wannier_response as WR
    import subprocess
    hr = os.path.join(OUT, 'srsn2as2_k6_hr.dat')
    if not os.path.exists(hr):
        subprocess.run(f'gunzip -c {HERE}/runs/wannier/srsn2as2_k6_hr.dat.gz > {hr}', shell=True, check=True)
    cell = np.array([[2.102, 1.2135902658, 8.9093333333], [-2.102, 1.2135902658, 8.9093333333], [0, -2.4271805317, 8.9093333333]])
    tb = WannierTB.from_hr_dat(hr, cell); tau = WR.read_centres(os.path.join(HERE, 'runs', 'wannier', 'srsn2as2_k6.wout'))
    g0 = WR.WannierBands(tb, cell, tau, nocc=26).gap(24)
    model = WR.WannierBands(tb, cell, tau, nocc=26, scissor=GAP - g0)
    print(f'[wannier] model gap {g0 * 1e3:.1f} meV -> scissor {1e3 * (GAP - g0):.1f} meV', flush=True)
    regions = WR.two_level_grid(model, n=40, kball=0.25, hfine=0.01)
    print('[wannier] k points (coarse, fine):', [len(r[0]) for r in regions], flush=True)
    cache = [model.bands(k) for k, _ in regions]
    w = np.arange(0.0, 25.0, 0.005)

    def one(qm):
        e, i, r = WR.elf_table(model, regions, [qm], w, KAPPA, w_c=0.3, ndir=NDIR, sigmas=(0.05, 0.02), cache=cache, log=lambda s: None)
        return e[0], i[0], r[0]
    run('wannier', one, w)

elif sys.argv[1] == 'kp':
    # BHZ_JSON=<file with {"p": params, "kappa": [kx, kz]}> NAME=<table name> OUTDIR=<dir>: another material (e.g. SrSn2Sb2)
    from dmtargets import kp_response as K
    if os.environ.get('BHZ_JSON'):
        js = json.load(open(os.environ['BHZ_JSON'])); p, KAPPA = js['p'], tuple(js['kappa'])
        OUT = os.environ.get('OUTDIR', os.path.dirname(os.environ['BHZ_JSON']))
    else:
        p = json.load(open(os.path.join(OUT, 'bhz_params.json')))
    model = K.BHZ3D(**p)
    w = np.linspace(0.0005, 0.6, 600)                 # beyond w_c only for the overlap check with the Wannier table
    th = (np.arange(NDIR) + 0.5) / NDIR * np.pi / 2

    def one(qm):
        e = K.elf_table(model, [KAPPA[0]] * 2 + [KAPPA[1]], [qm], w, ndir=NDIR, kcut=0.3, n=130, sigma=0.003)
        return e[0], np.full(len(w), np.nan), np.full(len(w), np.nan)
    run(os.environ.get('NAME', 'kp'), one, w)
