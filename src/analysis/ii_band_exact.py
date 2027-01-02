"""Impact-ionization rates of Si with EXACT plane-wave pair densities and the umklapp sum (removes approximations (b) and (c) of
docs/theory/ii_band_rate_derivation.md: Wannier TB-gauge overlaps and minimal-image q). Remaining approximations: diagonal,
shell-averaged loss function W(|q+G|, w) (lifted by ii_eps_full.py) and PBE + scissor bands (lifted by ii_g0w0.py).

  Gamma_nk = 2 sum_{n', q, G} Dq 4pi/|q+G|^2 |<n',k-q| e^{-i(q+G)r} |n,k>|^2 W(|q+G|, e_nk - e_{n',k-q})

GPAW PBE, PW(400), PAW pseudo wave functions (normalised plane-wave coefficients; PAW augmentation not included), full N^3
Gamma-centred grid without symmetry, umklapp shells |G| <= gmax (2 pi / a). Shell-mean rates per carrier kind on 0.25 eV shells.
Output: data/benchmarks/ii_band_exact_N{N}.json (+ per-state values), used as CascadeELF(ii_rate={0: (E, r), 1: (E, r)}).
Usage: python src/analysis/ii_band_exact.py [--nk 16] [--per-shell 12] [--jobs 8] [--gmax 3.5]
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

BOHR = 0.529177210903; AU_T = 2.4188843265857e-17; A_SI = 5.431
G = {}                                                     # shared with forked workers


def setup(N, gmax, Eg_target):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    import dmtargets.ii_band as B
    from dmtargets.material_response import MaterialResponse
    import abinitio_switch as AB
    m = MaterialResponse.load(dmt_expand(AB.PKG))
    loss = B.Loss(m.q_invA, m.omega_eV, m.elf, float(m.E_gap_eV or 1.11))
    at = bulk('Si', 'diamond', a=A_SI)
    at.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.01), txt=None)
    at.get_potential_energy()
    nb = 20
    c = at.calc.fixed_density(kpts={'size': (N, N, N), 'gamma': True}, symmetry='off', nbands=nb + 4, convergence={'bands': nb}, txt=None)
    recip = 2 * np.pi * at.cell.reciprocal() * BOHR
    kf = c.get_bz_k_points(); nk = len(kf)
    E = np.array([c.get_eigenvalues(kpt=i)[:nb] for i in range(nk)])
    C, M = [], []
    for i in range(nk):
        ps = np.asarray(c.wfs.kpt_u[i].psit_nG)[:nb]
        C.append((ps / np.linalg.norm(ps, axis=1)[:, None]).astype(np.complex64))
        # GPAW G vectors are in 1/bohr already (G_Qv, atomic units); recip is 1/bohr. 2026-12-17 fix: a former '* BOHR' made the
        # indices non-integer and collapsed ~3/4 of the plane waves onto shared slots (all exact-overlap rates before this date)
        _mi = c.wfs.pd.get_reciprocal_vectors(q=i, add_q=False) @ np.linalg.inv(recip)
        assert np.abs(_mi - np.round(_mi)).max() < 1e-4, 'non-integer Miller indices (units)'
        M.append(np.round(_mi).astype(int))
    off = max(np.abs(mm).max() for mm in M) + 8; L = 2 * off + 1
    lut = np.full((nk, L, L, L), -1, np.int32)
    for i, mm in enumerate(M):
        lut[i, mm[:, 0] + off, mm[:, 1] + off, mm[:, 2] + off] = np.arange(len(mm))
    g = np.array(np.meshgrid(*[np.arange(-5, 6)] * 3, indexing='ij')).reshape(3, -1).T
    G0s = g[np.linalg.norm(g @ recip, axis=1) <= gmax * 2 * np.pi / (A_SI / BOHR)]
    nv = 4; vbm = E[:, :nv].max(); cbm = E[:, nv:].min()
    if AB.QPBANDS:                                          # G0W0 quasiparticle band energies (dmtargets.qp_bands; '*_qp' chains)
        from dmtargets.qp_bands import levels
        E = levels(E, nv, vbm, cbm)
    Omega = abs(np.linalg.det(at.cell / BOHR))
    dV = (2 * np.pi) ** 3 / (nk * Omega); qc = (3 * dV / (4 * np.pi)) ** (1 / 3)
    G.update(kf=kf, E=E, C=C, M=M, lut=lut, off=off, G0s=G0s, recip=recip, nv=nv, vbm=vbm, cbm=cbm, dV=dV, qc=qc, loss=loss, nb=nb,
             scissor=Eg_target - (cbm - vbm))


def rate(args):
    kind, i0, b0 = args
    g = G; nv = g['nv']; bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
    Ek = (g['E'][:, bands] - g['cbm']) if kind == 0 else (g['vbm'] - g['E'][:, bands])
    n0 = bands[b0]; e0 = Ek[i0, b0]; c0 = g['C'][i0][n0].astype(np.complex128); m0 = g['M'][i0]; off = g['off']
    tot = 0.0; tot_min = 0.0
    wmin = g['loss'].w[np.argmax(g['loss'].W.max(0) > 0)]
    for j in range(len(g['kf'])):
        w = e0 - Ek[j]
        if not (w >= wmin).any():
            continue
        qf = g['kf'][i0] - g['kf'][j]
        imgs = qf[None, :] + g['G0s']; Qn = np.linalg.norm(imgs @ g['recip'], axis=1)
        rho2 = np.zeros((len(imgs), len(bands)))
        Cj = g['C'][j][bands]
        for t, sh in enumerate(g['G0s']):
            mm = m0 - sh
            ok = np.all(np.abs(mm) < off, axis=1)
            col = g['lut'][j, mm[ok, 0] + off, mm[ok, 1] + off, mm[ok, 2] + off]
            good = col >= 0
            rho2[t] = np.abs(np.conj(Cj[:, col[good]]) @ c0[ok][good]) ** 2
        kern = np.where(Qn > 1e-9, 4 * np.pi / np.maximum(Qn, 1e-12) ** 2 * g['dV'], 16 * np.pi ** 2 * g['qc']) / (2 * np.pi) ** 3
        qq = np.where(Qn > 1e-9, Qn, 0.5 * g['qc'])
        Wq = g['loss'](np.repeat(qq[:, None], len(bands), 1), np.repeat(w[None, :], len(imgs), 0))
        contrib = kern[:, None] * rho2 * Wq
        tot += contrib.sum(); tot_min += contrib[int(np.argmin(Qn))].sum()
    return kind, float(e0), 2 * tot / AU_T, 2 * tot_min / AU_T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--nk', type=int, default=16); ap.add_argument('--per-shell', type=int, default=12)
    ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--gmax', type=float, default=3.5)
    ap.add_argument('--emax', type=float, default=7.0, help='highest carrier-energy shell (eV); != 7 writes *_E{emax}.json')
    a = ap.parse_args()
    t0 = time.time()
    import yield_si_temperature as Y
    import abinitio_switch as AB
    setup(a.nk, a.gmax, AB.eg(163.0, Y.eg_varshni))
    print(f'GPAW N={a.nk}: {len(G["kf"])} k, {len(G["G0s"])} umklapp vectors ({time.time() - t0:.0f} s)', flush=True)
    rng = np.random.default_rng(11)
    shells = np.arange(1.375, a.emax + 0.01, 0.25)
    tasks = []
    nv = G['nv']
    for kind in (0, 1):
        bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
        Ek = (G['E'][:, bands] - G['cbm']) if kind == 0 else (G['vbm'] - G['E'][:, bands])
        for Es in shells:
            cand = np.argwhere(np.abs(Ek - Es) < 0.125)
            if len(cand):
                for i0, b0 in cand[rng.choice(len(cand), min(a.per_shell, len(cand)), replace=False)]:
                    tasks.append((kind, int(i0), int(b0)))
    print(f'{len(tasks)} states', flush=True)
    from multiprocessing import get_context
    res = []
    with get_context('fork').Pool(a.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(rate, tasks, chunksize=2)):
            res.append(r)
            if i % 40 == 0:
                print(f'{i}/{len(tasks)} ({time.time() - t0:.0f} s)', flush=True)
    out = dict(note=__doc__.split('\n')[0], N=a.nk, gmax=a.gmax, n_umklapp=int(len(G['G0s'])), states=[dict(kind=k, E=e, rate=r, rate_min_image=rm) for k, e, r, rm in res],
               shells={})
    for kind in (0, 1):
        s = [x for x in out['states'] if x['kind'] == kind]
        Ec, mean, mean_min, p10, p90 = [], [], [], [], []
        for Es in shells:
            v = [x['rate'] for x in s if abs(x['E'] - Es) < 0.125]; vm = [x['rate_min_image'] for x in s if abs(x['E'] - Es) < 0.125]
            if v:
                Ec.append(float(Es)); mean.append(float(np.mean(v))); mean_min.append(float(np.mean(vm)))
                p10.append(float(np.percentile(v, 10))); p90.append(float(np.percentile(v, 90)))
        out['shells'][str(kind)] = dict(E=Ec, mean=mean, mean_min_image=mean_min, p10=p10, p90=p90)
        print(f'kind {kind}: ' + ' '.join(f'{e:.2f}:{m:.2e}' for e, m in zip(Ec, mean)), flush=True)
    op = AB.exact_json(a.nk) if a.emax == 7.0 else AB.exact_json(a.nk).replace('.json', f'_E{a.emax:g}.json')
    json.dump(out, open(op, 'w'), indent=1)
    print(f'done ({time.time() - t0:.0f} s)', flush=True)


if __name__ == '__main__':
    main()
