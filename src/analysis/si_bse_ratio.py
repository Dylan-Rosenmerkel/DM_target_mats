"""Excitonic (electron-hole) correction to the Si loss function for impact ionization: R(q, w) = L_BSE(q, w) / L_RPA(q, w).

Physics. The impact-ionization rate uses the RPA+LFE loss function Im(-1/eps(q, w)) (Quinn): the created pair is two free
quasiparticles. The screened e-h attraction of the created pair (the BSE direct kernel) is missing. It is the time-reverse of the
Coulomb enhancement of band-to-band Auger recombination by e-h correlations (PRL 65, 215 (1990), Si), so by detailed balance it
must multiply the ionization rate near threshold, where the created pair is slow. The parabolic-band Sommerfeld factor
(pi a e^{pi a} / sinh(pi a), a = sqrt(R_x / E_rel)) gives its size near the edge but never returns to 1 (no f-sum rule) and is
wrong a few eV above the edge; BSE vs RPA in the same band/plane-wave basis isolates exactly the direct-kernel effect and
conserves the f-sum rule. Both spectra: GPAW BSE backend, mode='BSE' vs mode='RPA' (the RPA mode keeps the exchange/LFE kernel),
PBE at a* (si_gap_abinitio.json), scissor to E_g^ab(T) (no empirical input), finite q on the k mesh along Gamma-X and Gamma-L.

Stages:
  gs   PBE ground state on a Gamma-centred N^3 mesh, nbands NB converged -> $DMT_WORK/bse_si/Si_N{N}.gpw
  q    BSE and RPA EELS at one q (index j along a direction) -> $DMT_WORK/bse_si/N{N}/eels_{dir}{j}.json
  table   collect -> data/si_ionization/bse_ratio_N{N}.json (|q| 1/A, w eV, L_BSE, L_RPA, ratio)
Usage: $DMT_MPIRUN -n 8 gpaw python si_bse_ratio.py gs N=8 ; ... q N=8 dir=X j=3 ; python si_bse_ratio.py table N=8
"""
import argparse, glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

GAP = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', 'si_gap_abinitio.json')))
DIRS = {'X': np.array([1.0, 1.0, 0.0]), 'L': np.array([1.0, 1.0, 1.0])}    # reduced (b1, b2, b3) of the fcc cell; X at j = N/2
# 2026-12-17 (completeness M3): Gamma-K check direction. (1,1,2) in (b1,b2,b3) = (2,2,0) 2pi/a x j/N, i.e. [110]; K at j/N = 3/8
# (|q| 1.227/A), U-equivalent X' at j/N = 1/2. K rows are a direction-anisotropy CHECK: table() writes them to bse_ratio_N{N}_K.json,
# never into bse_ratio_N{N}.json (the production X/L ratio the packages are built from stays unchanged).
DIRS['K'] = np.array([1.0, 1.0, 2.0])


def wdir():
    d = dmt_expand('$DMT_WORK/bse_si'); os.makedirs(d, exist_ok=True); return d


def gs(a):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    at = bulk('Si', 'diamond', a=GAP['lattice']['mid'])
    p = os.path.join(wdir(), f'Si_N{a.N}')
    calc = GPAW(mode=PW(a.ecut_gs), xc='PBE', kpts={'size': (a.N,) * 3, 'gamma': True}, occupations=FermiDirac(0.001),
                txt=p + '_scf.txt', symmetry='off' if a.nosym else {})
    at.calc = calc; at.get_potential_energy()
    calc = calc.fixed_density(nbands=a.NB, convergence={'bands': a.NB - 8}, txt=p + '_nscf.txt')
    calc.write(p + '.gpw', mode='all')
    from gpaw.mpi import world
    if world.rank == 0:
        print('wrote', p + '.gpw', flush=True)


def suffix(a):
    """'' for the default basis (nv 4, nc 4, ecut 50, nbands 50, eta 0.1); else the deviating settings (convergence runs)."""
    d = dict(nv=4, nc=4, ecut=50.0, nbands=50, eta=0.1, qp=0)
    return ''.join(f'_{k}{getattr(a, k):g}' for k, v in d.items() if getattr(a, k, v) != v)


def smooth(w, L, s=0.2):
    """Gaussian smoothing (sigma s eV) of a spectrum on a uniform grid: the k mesh makes the spectra spiky; the rate integrals
    only see w-integrals of L, so the ratio of smoothed spectra is the relevant quantity."""
    dw = w[1] - w[0]; x = np.arange(-int(4 * s / dw), int(4 * s / dw) + 1) * dw; k = np.exp(-0.5 * (x / s) ** 2); k /= k.sum()
    return np.convolve(L, k, 'same')


def qrun(a):
    from gpaw.mpi import world
    from gpaw.response.bse import BSE
    Eg = float(np.interp(a.T, GAP['T'], GAP['Eg']))
    eshift = Eg - float(GAP['gap_pbe_at_astar'])             # scissor: converged PBE gap at a* -> E_g^ab(T)
    q_c = list(DIRS[a.dir] * a.j / a.N)
    w = np.arange(0.0, a.wmax + 1e-9, a.dw)
    out = dict(N=a.N, dir=a.dir, j=a.j, q_c=q_c, eshift=eshift, Eg=Eg, ecut=a.ecut, nbands=a.nbands, nv=a.nv, nc=a.nc, eta=a.eta,
               w=w.tolist())
    gwk = None
    if a.qp:                                                  # G0W0 quasiparticle energies of the basis bands (stage qpeig)
        gwk = np.load(os.path.join(wdir(), f'N{a.N}', f'qp_kn_nv{a.nv}_nc{a.nc}.npy'))
        out['qp'] = 'gw_kn = scissor + dmtargets.qp_bands remap (ii_g0w0_kinmap.json); eshift None'
    for mode in ('RPA', 'BSE'):
        bse = BSE(os.path.join(wdir(), f'Si_N{a.N}.gpw'), ecut=a.ecut, valence_bands=range(4 - a.nv, 4),
                  conduction_bands=range(4, 4 + a.nc), nbands=a.nbands, eshift=None if a.qp else eshift, mode=mode, q_c=q_c,
                  gw_kn=None if gwk is None else gwk.copy(),
                  txt=os.path.join(wdir(), f'N{a.N}', f'bse_{a.dir}{a.j}{suffix(a)}_{mode}.txt'))
        eigf = os.path.join(wdir(), f'N{a.N}', f'eig_{a.dir}{a.j}{suffix(a)}_{mode}.dat')
        vchi = bse.vchi(w_w=w, eta=a.eta, optical=False, write_eig=eigf)
        out[f'L_{mode}'] = (-vchi.vchi_w.imag).tolist()
        if world.rank == 0:
            B = 2 * np.pi * np.linalg.inv(bse.gs.gd.cell_cv).T * 1.0 / 0.52917721067   # 1/bohr -> 1/A
            out['q_invA'] = float(np.linalg.norm(np.dot(q_c, B)))
            # 2026-12-17: Gaussian-broadened spectrum from the poles (w_T, C_T) written by GPAW: -Im vchi -> (4 pi / V q^2) pi
            # sum_T Re C_T g_sig(w - w_T). A Lorentzian (eta) gives every pole 1/w^2 tails, so the truncated-basis collective mode
            # at 17-20 eV (a 4v+4c basis artefact) leaked into the 1-8 eV window; a Gaussian confines each pole to a few sigma.
            from ase.units import Hartree
            wT, CT = np.loadtxt(eigf, unpack=True)[1:]
            Bv = 2 * np.pi * np.linalg.inv(bse.gs.gd.cell_cv).T
            q2 = float(np.dot(np.dot(q_c, Bv), np.dot(q_c, Bv)))
            pref = 4 * np.pi / bse.gs.volume / q2 * np.pi * Hartree           # g in 1/eV -> 1/Hartree
            g = np.exp(-0.5 * ((w[:, None] - wT[None, :]) / a.sig) ** 2) / (np.sqrt(2 * np.pi) * a.sig)
            out[f'L_{mode}_gauss'] = (pref * (g @ CT)).tolist(); out['sig'] = a.sig
    if world.rank == 0:
        p = os.path.join(wdir(), f'N{a.N}', f'eels_{a.dir}{a.j}{suffix(a)}.json'); json.dump(out, open(p, 'w'))
        print('wrote', p, flush=True)


def qpeig(a):
    """Serial: QP energies (eV) of the BSE basis bands per IBZ k of Si_N{N}.gpw for GPAW BSE(gw_kn=...): PBE eigenvalues, valence
    about the grid VBM, conduction about the converged PBE CBM (VBM + gap_pbe_at_astar) shifted by the same scissor as the PBE
    runs (E_g^ab(T) - gap_pbe_at_astar), kinetic energies through dmtargets.qp_bands (G0W0). Writes N{N}/qp_kn_nv{nv}_nc{nc}.npy."""
    from gpaw import GPAW
    from dmtargets.qp_bands import levels
    calc = GPAW(os.path.join(wdir(), f'Si_N{a.N}.gpw'), txt=None)
    nk = len(calc.get_ibz_k_points())
    E = np.array([calc.get_eigenvalues(kpt=i)[:4 + a.nc] for i in range(nk)])
    vbm = E[:, :4].max(); cbm = vbm + float(GAP['gap_pbe_at_astar'])
    Eg = float(np.interp(a.T, GAP['T'], GAP['Eg'])); eshift = Eg - float(GAP['gap_pbe_at_astar'])
    Q = levels(E, 4, vbm, cbm)
    Q[:, 4:] += eshift
    gw = Q[:, 4 - a.nv:4 + a.nc]
    p = os.path.join(wdir(), f'N{a.N}', f'qp_kn_nv{a.nv}_nc{a.nc}.npy'); np.save(p, gw)
    sc = (E[:, 4:] + eshift); qp_gap = Q[:, 4:].min() - Q[:, :4].max(); sc_gap = sc.min() - E[:, :4].max()
    print(f'wrote {p}: {nk} IBZ k; grid gap scissor {sc_gap:.4f} QP {qp_gap:.4f} eV; max |QP - scissor| conduction '
          f'{np.abs(Q[:, 4:] - sc).max():.3f}, valence {np.abs(Q[:, :4] - E[:, :4]).max():.3f} eV', flush=True)


def table(a):
    fs = sorted(glob.glob(os.path.join(wdir(), f'N{a.N}', 'eels_*.json')))
    res = dict(note=__doc__.split('\n')[0], N=a.N, smooth_eV=0.2, rows=[])
    for f in fs:
        r = json.load(open(f)); w = np.array(r['w'])
        gauss = 'L_BSE_gauss' in r                                 # Gaussian spectra from the poles when available (no tails)
        Lb, Lr = (np.array(r['L_BSE_gauss']), np.array(r['L_RPA_gauss'])) if gauss else (np.array(r['L_BSE']), np.array(r['L_RPA']))
        ok = w >= 0.5                                              # the w -> 0 point carries a numerical spike (not a loss)
        Lb, Lr = np.where(ok, Lb, 0.0), np.where(ok, Lr, 0.0)
        sb, sr = smooth(w, Lb), smooth(w, Lr)
        res['rows'].append(dict(file=os.path.basename(f), dir=r['dir'], j=r['j'], nc=r['nc'], q_invA=r['q_invA'], w=r['w'], gauss=gauss,
                                L_BSE=Lb.tolist(), L_RPA=Lr.tolist(),
                                ratio=np.where(sr > 1e-6, sb / np.maximum(sr, 1e-30), 1.0).tolist(),
                                fsum_BSE=float(np.trapezoid(w * Lb, w)), fsum_RPA=float(np.trapezoid(w * Lr, w))))
    kres = dict(res, rows=[r for r in res['rows'] if r['dir'] == 'K']); res['rows'] = [r for r in res['rows'] if r['dir'] != 'K']
    if kres['rows']:
        json.dump(kres, open(os.path.join(ROOT, 'data', 'si_ionization', f'bse_ratio_N{a.N}_K.json'), 'w'))
    p = os.path.join(ROOT, 'data', 'si_ionization', f'bse_ratio_N{a.N}.json'); json.dump(res, open(p, 'w'))
    res['rows'] = res['rows'] + kres['rows']
    for r in res['rows']:
        w = np.array(r['w']); R = np.array(r['ratio'])
        pts = ' '.join(f'{x:.1f}:{np.interp(x, w, R):.2f}' for x in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0))
        print(f"{r['file']:24s} |q| {r['q_invA']:.3f}/A  fsum B/R {r['fsum_BSE'] / r['fsum_RPA']:.3f}  ratio {pts}")
    print('wrote', p)


if __name__ == '__main__':
    # positional key=value arguments (the `gpaw python` launcher swallows --options)
    D = dict(N=8, NB=60, ecut_gs=400.0, nosym=0, dir='X', j=1, T=135.0, ecut=50.0, nbands=50, nv=4, nc=4, eta=0.1, dw=0.02, wmax=20.0, sig=0.1,
             qp=0)
    stage = sys.argv[1]; assert stage in ('gs', 'q', 'table', 'qpeig'), stage
    for tok in sys.argv[2:]:
        k, v = tok.split('=', 1); assert k in D, k
        D[k] = type(D[k])(v)
    a = argparse.Namespace(**D)
    if stage != 'gs':
        os.makedirs(os.path.join(wdir(), f'N{a.N}'), exist_ok=True)
    {'gs': gs, 'q': qrun, 'table': table, 'qpeig': qpeig}[stage](a)
