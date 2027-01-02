"""Error bars (on depth) for the measured collection points (the black points of pcc_measured_cce.png).
  statistical : Poisson resampling of the back and front spectra (NTOY toys), same inversion
  systematic  : each source-geometry case of results/image5_slant.json (x_c 3650-3790 px, h 3.5-4.8 mm, and the nominal case);
                Si attenuation length x0.97 / x1.03; background template x0.9 / x1.1; back width windows and front cut of vet_split.py.
                Per point: the largest deviation in each group, groups added in quadrature.
    python points_errors.py  -> results/measured_points_err.npz, results/measured_points_err.json
"""
import os, sys, json, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = os.path.expanduser('~/work/dmt_fppcc/vet_split/spec')
NTOY = int(os.environ.get('NTOY', 300))


def child():
    """one inversion; env: SLANT, LAMF, BKGF, SPECTRA_NPZ (optional), TOYS"""
    sys.argv = ['x']
    import chi2_diag as D
    import vet_points as V
    lam = D.LAM * float(os.environ.get('LAMF', 1)); bf = float(os.environ.get('BKGF', 1))
    z, p = V.invert(D.B - bf * D.BKG - D.ESC_B, lam=lam)
    out = dict(z=z, p=p)
    if os.environ.get('TOYS'):
        rng = np.random.default_rng(11); Z = []
        for _ in range(NTOY):
            Bt = rng.poisson(D.B).astype(float); Ft = rng.poisson(np.maximum(D.F, 0)).astype(float)
            zt, _ = V.invert(Bt - (D.BKG + (Ft - D.F)) - D.ESC_B, lam=lam)
            Z.append(zt[:len(z)] if len(zt) >= len(z) else np.r_[zt, np.full(len(z) - len(zt), np.nan)])
        out['toys'] = np.array(Z)
    np.savez(os.environ['OUT'], **out)


def run(tag, **env):
    out = f'/tmp/{os.environ.get("USER", "u")}_pe_{tag}.npz'
    e = {**os.environ, **{k: str(v) for k, v in env.items()}, 'OUT': out}
    subprocess.run([sys.executable, __file__, 'child'], env=e, check=True, capture_output=True, cwd=HERE)
    return np.load(out)


def main():
    base = run('base', TOYS=1)
    z0, p0 = base['z'], base['p']; n = len(z0)
    stat = np.nanstd(base['toys'], 0)
    groups = {
        'geometry': [run(f'g_{c}', SLANT=f'mix:{c}') for c in json.load(open(os.path.join(HERE, 'results', 'image5_slant.json')))['cases'] if c != 'fit'],
        'attenuation length +-3 %': [run('l97', LAMF=0.97), run('l103', LAMF=1.03)],
        'background +-10 %': [run('b90', BKGF=0.9), run('b110', BKGF=1.1)],
        'width window / front cut': [run(f'w{i}', SPECTRA_NPZ=f'{SPEC}/{f}') for i, f in enumerate(
            ['win_-0.10..+0.20.npz', 'win_-0.10..+0.30.npz', 'win_-0.15..+0.20.npz', 'win_-0.20..+0.40.npz', 'win_-0.15..+0.50.npz',
             'front_slt0.5.npz', 'front_slt0.7.npz']) if os.path.exists(f'{SPEC}/{f}')]}
    syst = {}
    for g, vs in groups.items():
        d = np.array([np.r_[v['z'][:n], np.full(max(0, n - len(v['z'])), np.nan)] - z0 for v in vs])
        syst[g] = np.nanmax(np.abs(d), 0)
    tot_sys = np.sqrt(sum(s ** 2 for s in syst.values())); tot = np.sqrt(stat ** 2 + tot_sys ** 2)
    np.savez(os.path.join(HERE, 'results', 'measured_points_err.npz'), z=z0, phi=p0, stat=stat, syst=tot_sys, total=tot,
             **{'syst_' + k.split()[0]: v for k, v in syst.items()})
    q = lambda arr: [float(np.interp(x, np.maximum.accumulate(p0), arr)) for x in (0.1, 0.5, 0.9)]
    res = dict(note=__doc__.strip().split('\n')[0], slant=os.environ.get('SLANT', 'mix:fit'), depths_um=q(z0), stat_um=q(stat),
               syst_um={k: q(v) for k, v in syst.items()}, total_um=q(tot))
    json.dump(res, open(os.path.join(HERE, 'results', 'measured_points_err.json'), 'w'), indent=1)
    print('10/50/90 % depths', np.round(res['depths_um'], 3), ' stat', np.round(res['stat_um'], 3), ' total', np.round(res['total_um'], 3))
    for k, v in res['syst_um'].items():
        print(f'  {k:28s}', np.round(v, 3))


if __name__ == '__main__':
    child() if len(sys.argv) > 1 and sys.argv[1] == 'child' else main()
