"""PAW augmentation of the impact-ionization pair densities (completeness item M1, docs/theory/dm_bulk_physics_2026-12-17.md sec. 8k).

ii_band_exact.py builds the primary-carrier pair density <n',k-q| e^{-iKr} |n,k> from the PAW PSEUDO wave functions with their plane-wave
coefficients renormalised to 1. The all-electron pair density is (Bloechl; GPAW response, PRB 103, 245110 (2021))

    rho(K) = N_c sum_m c*_{n'}(m - G0) c_n(m)  +  sum_a e^{-iK.R_a} sum_ii' P^a*_{n'i} Qbar^a_ii'(K) P^a_{n i'}

with N_c the plane-wave normalisation of the code (constant), P the projector overlaps and Qbar the atom-centred correction
(gpaw.response.paw.calculate_pair_density_correction). Here the SAME states, k pairs, umklapp images, Coulomb kernel and loss function as
ii_band_exact.rate() are summed twice, with the production pseudo pair density and with the all-electron one; the rate ratio per carrier
shell is the correction. Self-tests: <n|n> = 1 and <n'|n> = 0 at K = 0 with PAW (the renormalised pseudo overlaps are not orthogonal).
Usage: python src/analysis/ii_paw_ratio.py N=8 per_shell=6 jobs=8
Output: data/benchmarks/ii_paw_ratio_N{N}{TAG}.json
"""
import json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

BOHR = 0.529177210903; AU_T = 2.4188843265857e-17; A_SI = 5.431
G = {}


def setup(N, gmax):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.response.groundstate import PAWDatasetCollection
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
    natom = len(at)
    dS = [c.setups[a].dO_ii for a in range(natom)]
    C, Cn, M, P, Nc = [], [], [], [], []
    for i in range(nk):
        kp = c.wfs.kpt_u[i]
        ps = np.asarray(kp.psit_nG)[:nb].astype(np.complex128)
        Pa = [np.asarray(kp.projections[a])[:nb].astype(np.complex128) for a in range(natom)]
        paw = sum(np.einsum('ni,ij,nj->n', Pa[a].conj(), dS[a], Pa[a]).real for a in range(natom))
        nc = (1 - paw) / (np.abs(ps) ** 2).sum(1)
        Nc.append(nc)
        C.append(ps); Cn.append(ps / np.linalg.norm(ps, axis=1)[:, None]); P.append(Pa)
        _mi = c.wfs.pd.get_reciprocal_vectors(q=i, add_q=False) @ np.linalg.inv(recip)
        assert np.abs(_mi - np.round(_mi)).max() < 1e-4, 'non-integer Miller indices (units)'
        M.append(np.round(_mi).astype(int))
    Nc = np.array(Nc)
    assert Nc.std() / Nc.mean() < 1e-6, f'plane-wave normalisation not constant: {Nc.min()} {Nc.max()}'
    off = max(np.abs(mm).max() for mm in M) + 8; L = 2 * off + 1
    lut = np.full((nk, L, L, L), -1, np.int32)
    for i, mm in enumerate(M):
        lut[i, mm[:, 0] + off, mm[:, 1] + off, mm[:, 2] + off] = np.arange(len(mm))
    g = np.array(np.meshgrid(*[np.arange(-5, 6)] * 3, indexing='ij')).reshape(3, -1).T
    G0s = g[np.linalg.norm(g @ recip, axis=1) <= gmax * 2 * np.pi / (A_SI / BOHR)]
    nv = 4; vbm = E[:, :nv].max(); cbm = E[:, nv:].min()
    Omega = abs(np.linalg.det(at.cell / BOHR))
    dV = (2 * np.pi) ** 3 / (nk * Omega); qc = (3 * dV / (4 * np.pi)) ** (1 / 3)
    pc = PAWDatasetCollection(c.setups)
    pos = at.get_scaled_positions() @ (at.cell / BOHR)          # bohr
    G.update(kf=kf, E=E, C=C, Cn=Cn, P=P, Nc=float(Nc.mean()), M=M, lut=lut, off=off, G0s=G0s, recip=recip, nv=nv, vbm=vbm, cbm=cbm,
             dV=dV, qc=qc, loss=loss, nb=nb, pawdata=pc.by_atom, pos=pos, natom=natom)


def pair(i0, n0, j, bands, sh):
    """(pseudo-renormalised, all-electron) pair densities <b, k_j| e^{-iKr} |n0, k_i0>, K = k_i0 - k_j + sh, for b in bands."""
    g = G; off = g['off']; m0 = g['M'][i0]; mm = m0 - sh
    ok = np.all(np.abs(mm) < off, axis=1)
    col = g['lut'][j, mm[ok, 0] + off, mm[ok, 1] + off, mm[ok, 2] + off]; good = col >= 0
    ps_n = np.conj(g['Cn'][j][bands][:, col[good]]) @ g['Cn'][i0][n0][ok][good]
    ps_r = g['Nc'] * (np.conj(g['C'][j][bands][:, col[good]]) @ g['C'][i0][n0][ok][good])
    return ps_n, ps_r


def paw_terms(i0, n0, j, bands, Kv):
    """sum_a e^{-iK.R_a} P*_{b,i} Qbar_ii'(K) P_{n0,i'} for all K rows of Kv (1/bohr): array (nK, nbands)."""
    from gpaw.response.paw import calculate_pair_density_correction
    g = G; out = np.zeros((len(Kv), len(bands)), complex)
    for a in range(g['natom']):
        Qb = calculate_pair_density_correction(Kv, pawdata=g['pawdata'][a])            # (nK, ni, ni)
        ph = np.exp(-1j * (Kv @ g['pos'][a]))
        Pj = g['P'][j][a][bands]; P0 = g['P'][i0][a][n0]
        out += ph[:, None] * np.einsum('bi,kij,j->kb', Pj.conj(), Qb, P0)
    return out


def selftest():
    """K = 0, same k: <b|n0> must be delta_b,n0 with PAW."""
    g = G; i0 = 3; bands = list(range(g['nb']))
    res = []
    for n0 in (1, 4, 7):
        ps_n, ps_r = pair(i0, n0, i0, bands, np.zeros(3, int))
        tot = ps_r + paw_terms(i0, n0, i0, bands, np.zeros((1, 3)) + 1e-10)[0]
        e = np.zeros(len(bands)); e[n0] = 1
        res.append(dict(n0=n0, ae_dev=float(np.abs(tot - e).max()), pseudo_offdiag_max=float(np.abs(np.delete(ps_n, n0)).max())))
    return res


def rate(args):
    kind, i0, b0 = args
    g = G; nv = g['nv']; bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
    Ek = (g['E'][:, bands] - g['cbm']) if kind == 0 else (g['vbm'] - g['E'][:, bands])
    n0 = bands[b0]; e0 = Ek[i0, b0]
    tot = np.zeros(2); smallK = np.zeros(2)
    wmin = g['loss'].w[np.argmax(g['loss'].W.max(0) > 0)]
    for j in range(len(g['kf'])):
        w = e0 - Ek[j]
        if not (w >= wmin).any():
            continue
        qf = g['kf'][i0] - g['kf'][j]
        imgs = qf[None, :] + g['G0s']; Kv = imgs @ g['recip']; Qn = np.linalg.norm(Kv, axis=1)
        r_n = np.zeros((len(imgs), len(bands)), complex); r_r = np.zeros_like(r_n)
        for t, sh in enumerate(g['G0s']):
            r_n[t], r_r[t] = pair(i0, n0, j, bands, sh)
        r_ae = r_r + paw_terms(i0, n0, j, bands, np.where(Qn[:, None] > 1e-9, Kv, 1e-10))
        kern = np.where(Qn > 1e-9, 4 * np.pi / np.maximum(Qn, 1e-12) ** 2 * g['dV'], 16 * np.pi ** 2 * g['qc']) / (2 * np.pi) ** 3
        qq = np.where(Qn > 1e-9, Qn, 0.5 * g['qc'])
        Wq = g['loss'](np.repeat(qq[:, None], len(bands), 1), np.repeat(w[None, :], len(imgs), 0))
        for x, r in enumerate((r_n, r_ae)):
            c = kern[:, None] * np.abs(r) ** 2 * Wq
            tot[x] += c.sum(); smallK[x] += c[Qn / BOHR < 1.0].sum()            # |K| < 1 / Angstrom part
    return kind, float(e0), 2 * tot / AU_T, 2 * smallK / AU_T


def main():
    D = dict(N=8, per_shell=6, jobs=8, gmax=3.5, emax=7.0)
    for tok in sys.argv[1:]:
        k, v = tok.split('='); D[k] = type(D[k])(v)
    import abinitio_switch as AB
    t0 = time.time()
    setup(D['N'], D['gmax'])
    st = selftest()
    print(f"N={D['N']}: {len(G['kf'])} k, {len(G['G0s'])} umklapp, N_c {G['Nc']:.3e}; self-test {st} ({time.time() - t0:.0f} s)", flush=True)
    assert all(s['ae_dev'] < 2e-3 for s in st), 'PAW pair density fails <n|n> = 1 / orthogonality'
    rng = np.random.default_rng(11)
    shells = np.arange(1.375, D['emax'] + 0.01, 0.25)
    tasks = []; nv = G['nv']
    for kind in (0, 1):
        bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
        Ek = (G['E'][:, bands] - G['cbm']) if kind == 0 else (G['vbm'] - G['E'][:, bands])
        for Es in shells:
            cand = np.argwhere(np.abs(Ek - Es) < 0.125)
            if len(cand):
                for i0, b0 in cand[rng.choice(len(cand), min(D['per_shell'], len(cand)), replace=False)]:
                    tasks.append((kind, int(i0), int(b0)))
    print(f'{len(tasks)} states', flush=True)
    from multiprocessing import get_context
    res = []
    with get_context('fork').Pool(D['jobs']) as pool:
        for i, r in enumerate(pool.imap_unordered(rate, tasks, chunksize=1)):
            res.append(r)
            if i % 20 == 0:
                print(f'{i}/{len(tasks)} ({time.time() - t0:.0f} s)', flush=True)
    out = dict(note=__doc__.split('\n')[0], settings=D, selftest=st, tag=AB.TAG,
               states=[dict(kind=k, E=e, rate_pseudo=float(r[0]), rate_paw=float(r[1]), smallK_pseudo=float(s[0]), smallK_paw=float(s[1]))
                       for k, e, r, s in res], shells={})
    brng = np.random.default_rng(3)
    for kind in (0, 1):
        s = [x for x in out['states'] if x['kind'] == kind]
        rows = []
        for Es in np.arange(1.5, D['emax'] + 0.01, 0.5):                       # 0.5 eV shells for the factor
            v = [x for x in s if abs(x['E'] - Es) < 0.25 and x['rate_pseudo'] > 0]
            if len(v) < 3:
                continue
            a = np.array([x['rate_paw'] for x in v]); b = np.array([x['rate_pseudo'] for x in v])
            sa = np.array([x['smallK_paw'] for x in v]); sb = np.array([x['smallK_pseudo'] for x in v])
            bs = [a[i].sum() / b[i].sum() for i in (brng.integers(len(v), size=len(v)) for _ in range(400))]
            rows.append(dict(E=float(Es), ratio=float(a.sum() / b.sum()), err=float(np.std(bs)), n=len(v),
                             ratio_smallK=float(sa.sum() / max(sb.sum(), 1e-300)), smallK_share=float(sb.sum() / b.sum())))
        out['shells'][str(kind)] = rows
        print(f'kind {kind}: ' + ' '.join(f"{r['E']:.1f}:{r['ratio']:.3f}+-{r['err']:.3f}" for r in rows), flush=True)
    p = os.path.join(ROOT, 'data', 'benchmarks', f"ii_paw_ratio_N{D['N']}{AB.TAG}.json")
    json.dump(out, open(p, 'w'), indent=1); print('wrote', p, f'({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
