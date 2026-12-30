"""Impact-ionization rate with the FULL screened interaction W_GG'(q, w) (local fields, off-diagonal G G') and exact plane-wave pair
densities: lifts approximation (a) of docs/theory/ii_band_rate_derivation.md (diagonal, shell-averaged loss function). Same contraction
as GPAW's own G0W0 (gpaw/response/g0w0.py calculate_q):

  Gamma_nk = 2 sum_{m, q} sum_{G G'} n*_G  A_GG'(q, w)  n_G' * 4pi / (|q+G| |q+G'|) * dV / (2pi)^3,   w = e_nk - e_m,k+q
  n_G = <n k| e^{-i(q+G) r} |m k+q>,   A = -(eps_sym^-1 - eps_sym^-1^dagger) / 2i   (diagonal = loss function -Im eps^-1_GG)

Reported per state: rate with the full A and with its diagonal only (same GPAW eps, same states), so the ratio isolates the off-diagonal
(local-field) effect; it is then applied as a correction to the converged exact-overlap rates (ii_band_exact_N16/N20, which use the
Richardson eta->0 loss package on the diagonal). The q = 0 cell uses the diagonal loss package in both (head/wings need k.p).

Stage 1 (MPI):  $DMT_MPIRUN -n 8 gpaw python src/analysis/ii_band_fullW.py eps  [--nk 8 --ecut 70 --nbands 80 --eta 0.1]
                -> $DMT_WORK/ii_fullW/W_full_N{nk}.npz  (A for every q of the full nk^3 grid, w = 0..9 eV)
Stage 2:        python src/analysis/ii_band_fullW.py rate [--nk 8 --per-shell 24 --jobs 8]
                -> data/benchmarks/ii_band_fullW_N{nk}.json
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

BOHR = 0.529177210903; AU_T = 2.4188843265857e-17; A_SI = 5.431
WD = '~/work/ii_fullW'
G = {}


def qkey(qc, nk):
    return tuple(int(x) for x in np.mod(np.round(np.asarray(qc) * nk), nk))


def stage_eps(a):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from gpaw.response.df import DielectricFunction
    wd = dmt_expand(WD); os.makedirs(wd, exist_ok=True); os.chdir(wd)
    gpw = f'si_gs_{a.nk}.gpw'
    if not os.path.exists(gpw):
        at = bulk('Si', 'diamond', a=A_SI)
        calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (a.nk,) * 3, 'gamma': True}, occupations=FermiDirac(0.001), txt='gs.txt')
        at.calc = calc; at.get_potential_energy(); calc.diagonalize_full_hamiltonian(nbands=a.nbands + 20); calc.write(gpw, mode='all')
    w = np.arange(0.0, a.wmax + 1e-9, 0.05)
    df = DielectricFunction(calc=gpw, frequencies=w, eta=a.eta, ecut=a.ecut, nbands=a.nbands, hilbert=False, txt='df.txt')
    out = {}
    t0 = time.time()
    grid = [np.array(c) / a.nk for c in np.ndindex(a.nk, a.nk, a.nk)]
    for i, qc in enumerate(grid):
        qc = np.where(qc >= 0.5 - 1e-9, qc - 1, qc)
        if np.allclose(qc, 0):
            continue
        eqs = df.get_chi0_dyson_eqs(q_c=qc)
        _, vchi = eqs.calculate_vchi_symm()
        vchi = eqs.wblocks.gather(vchi)
        if world.rank == 0:
            A = -(vchi - np.conj(vchi.transpose(0, 2, 1))) / 2j                 # (w, G, G') spectral part; diag = -Im eps^-1
            qG = eqs.chi0.qpd.get_reciprocal_vectors(add_q=True) / BOHR          # GPAW: 1/bohr -> 1/A, Cartesian (fix 2026-12-17)
            cell = bulk('Si', 'diamond', a=A_SI).cell
            _gi = (qG @ np.asarray(cell).T) / (2 * np.pi) - qc
            assert np.abs(_gi - np.round(_gi)).max() < 1e-3, 'non-integer G (units / lattice mismatch)'
            Gint = np.round(_gi).astype(np.int16)                                # integer G (reduced) with q+G = qG
            k = qkey(qc, a.nk)
            out[f'A_{k[0]}_{k[1]}_{k[2]}'] = A.astype(np.complex64)
            out[f'G_{k[0]}_{k[1]}_{k[2]}'] = Gint
            out[f'q_{k[0]}_{k[1]}_{k[2]}'] = qc
            if i % 16 == 0:
                print(f'q {i}/{len(grid)} {np.round(qc, 3)} nG {len(Gint)} ({time.time() - t0:.0f} s)', flush=True)
    if world.rank == 0:
        np.savez(os.path.join(wd, f'W_full_N{a.nk}.npz'), w=w, eta=a.eta, ecut=a.ecut, nbands=a.nbands, **out)
        print(f'saved {len(out) // 3} q ({time.time() - t0:.0f} s)', flush=True)


def setup_rate(a):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    import dmtargets.ii_band as B
    from dmtargets.material_response import MaterialResponse
    import yield_si_temperature as Y
    m = MaterialResponse.load(dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'))
    loss = B.Loss(m.q_invA, m.omega_eV, m.elf, float(m.E_gap_eV or 1.11))
    Wf = np.load(os.path.join(dmt_expand(WD), f'W_full_N{a.nk}.npz'))
    Wd = {}
    for key in Wf.files:
        if key.startswith('A_'):
            k = tuple(int(x) for x in key[2:].split('_'))
            Wd[k] = (Wf[key], Wf['G_' + key[2:]].astype(int), np.asarray(Wf['q_' + key[2:]], float))
    at = bulk('Si', 'diamond', a=A_SI)
    at.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.01), txt=None)
    at.get_potential_energy()
    nb = 20
    c = at.calc.fixed_density(kpts={'size': (a.nk,) * 3, 'gamma': True}, symmetry='off', nbands=nb + 4, convergence={'bands': nb}, txt=None)
    recip = 2 * np.pi * at.cell.reciprocal() * BOHR
    kf = c.get_bz_k_points(); nk = len(kf)
    E = np.array([c.get_eigenvalues(kpt=i)[:nb] for i in range(nk)])
    C, M = [], []
    for i in range(nk):
        ps = np.asarray(c.wfs.kpt_u[i].psit_nG)[:nb]
        C.append((ps / np.linalg.norm(ps, axis=1)[:, None]).astype(np.complex128))
        _mi = c.wfs.pd.get_reciprocal_vectors(q=i, add_q=False) @ np.linalg.inv(recip)      # 1/bohr @ (1/bohr)^-1 (fix 2026-12-17)
        assert np.abs(_mi - np.round(_mi)).max() < 1e-4, 'non-integer Miller indices (units)'
        M.append(np.round(_mi).astype(int))
    off = max(np.abs(mm).max() for mm in M) + 8; L = 2 * off + 1
    lut = np.full((nk, L, L, L), -1, np.int32)
    for i, mm in enumerate(M):
        lut[i, mm[:, 0] + off, mm[:, 1] + off, mm[:, 2] + off] = np.arange(len(mm))
    nv = 4; vbm = E[:, :nv].max(); cbm = E[:, nv:].min()
    Omega = abs(np.linalg.det(at.cell / BOHR))
    dV = (2 * np.pi) ** 3 / (nk * Omega); qc = (3 * dV / (4 * np.pi)) ** (1 / 3)
    eg = Y.eg_varshni(163.0)
    G.update(kf=kf, E=E, C=C, M=M, lut=lut, off=off, recip=recip, nv=nv, vbm=vbm, cbm=cbm, dV=dV, qc=qc, loss=loss, nb=nb, Wd=Wd,
             w=Wf['w'], shift=eg - (cbm - vbm), nkg=a.nk)


def _interpA(A, w_axis, wv):
    """Linear interpolation of A(w, G, G') at frequencies wv (one per final band) -> (nb, G, G')."""
    x = np.clip((wv - w_axis[0]) / (w_axis[1] - w_axis[0]), 0, len(w_axis) - 1.000001)
    i = np.floor(x).astype(int); f = (x - i)[:, None, None]
    return (1 - f) * A[i] + f * A[np.minimum(i + 1, len(w_axis) - 1)]


def rate(args):
    kind, i0, b0 = args
    g = G; nv = g['nv']; bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
    Ek = (g['E'][:, bands] - g['cbm']) if kind == 0 else (g['vbm'] - g['E'][:, bands])
    n0 = bands[b0]; e0 = Ek[i0, b0]; c0c = np.conj(g['C'][i0][n0]); m0 = g['M'][i0]; off = g['off']
    full = diag = 0.0
    for j in range(len(g['kf'])):
        wv = e0 - Ek[j]                                                          # energy transfer to the created pair
        if not (wv >= 1.0).any():
            continue
        qfull = g['kf'][j] - g['kf'][i0]                                         # q = k_m - k_n (GPAW convention)
        Cj = g['C'][j][bands]
        if j == i0:                                                              # q = 0 cell: diagonal loss package, G = 0 head
            Wq = g['loss'](np.full(len(bands), 0.5 * g['qc']), wv)
            rho2 = np.abs(Cj @ c0c) ** 2
            t = (16 * np.pi ** 2 * g['qc'] / (2 * np.pi) ** 3 * rho2 * Wq).sum()
            full += t; diag += t
            continue
        A, Gint, qred = g['Wd'][qkey(qfull, g['nkg'])]                          # eps was computed at qred (+ its G list)
        S = np.round(qfull - qred).astype(int)                                   # qfull = qred + S
        # n_G = sum_K conj(c0[K]) c_j[K + G - S]
        nG = np.zeros((len(bands), len(Gint)), complex)
        for t, Gv in enumerate(Gint):
            mm = m0 + (Gv - S)
            ok = np.all(np.abs(mm) < off, axis=1)
            col = g['lut'][j, mm[ok, 0] + off, mm[ok, 1] + off, mm[ok, 2] + off]
            good = col >= 0
            nG[:, t] = Cj[:, col[good]] @ c0c[ok][good]
        Qv = np.linalg.norm((qred[None, :] + Gint) @ g['recip'], axis=1)         # |q+G| 1/bohr (qred != 0 here)
        sv = np.sqrt(4 * np.pi) / Qv
        x = nG * sv[None, :]                                                      # (b, G)
        Ab = _interpA(A, g['w'], wv - g['shift'])                                 # scissor: evaluate PBE spectrum at w - shift
        Ab = np.where((wv >= 1.0)[:, None, None], Ab, 0)
        fb = np.einsum('bg,bgh,bh->b', np.conj(x), Ab, x).real
        db = np.einsum('bg,bgg->b', np.abs(x) ** 2, Ab).real
        pref = g['dV'] / (2 * np.pi) ** 3
        full += pref * fb.sum(); diag += pref * db.sum()
    return kind, float(e0), 2 * full / AU_T, 2 * diag / AU_T


def stage_rate(a):
    t0 = time.time()
    setup_rate(a)
    print(f'setup N={a.nk}: {len(G["kf"])} k, {len(G["Wd"])} q with W ({time.time() - t0:.0f} s)', flush=True)
    rng = np.random.default_rng(5)
    shells = np.arange(1.375, 7.01, 0.25)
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
        for i, r in enumerate(pool.imap_unordered(rate, tasks, chunksize=1)):
            res.append(r)
            if i % 20 == 0:
                print(f'{i}/{len(tasks)} ({time.time() - t0:.0f} s)', flush=True)
    out = dict(note=__doc__.split('\n')[0], N=a.nk, states=[dict(kind=k, E=e, full=f, diag=d) for k, e, f, d in res], shells={})
    for kind in (0, 1):
        s = [x for x in out['states'] if x['kind'] == kind]
        rows = []
        for Es in shells:
            v = [x for x in s if abs(x['E'] - Es) < 0.125 and x['diag'] > 0]
            if v:
                F = sum(x['full'] for x in v); D = sum(x['diag'] for x in v)
                r = np.array([x['full'] / x['diag'] for x in v])
                rows.append(dict(E=float(Es), n=len(v), full=F / len(v), diag=D / len(v), ratio=F / D,
                                 ratio_p10=float(np.percentile(r, 10)), ratio_p90=float(np.percentile(r, 90))))
        out['shells'][str(kind)] = rows
        print(f'kind {kind}: full/diag ' + ' '.join(f'{x["E"]:.2f}:{x["ratio"]:.2f}' for x in rows), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', f'ii_band_fullW_N{a.nk}.json'), 'w'), indent=1)
    print(f'done ({time.time() - t0:.0f} s)', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('stage', choices=['eps', 'rate'])
    ap.add_argument('--nk', type=int, default=8); ap.add_argument('--ecut', type=float, default=70.0)
    ap.add_argument('--nbands', type=int, default=80); ap.add_argument('--eta', type=float, default=0.1)
    ap.add_argument('--wmax', type=float, default=9.0)
    ap.add_argument('--per-shell', type=int, default=24); ap.add_argument('--jobs', type=int, default=8)
    a = ap.parse_args()
    stage_eps(a) if a.stage == 'eps' else stage_rate(a)
