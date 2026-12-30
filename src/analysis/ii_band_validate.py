"""Numerical verification of the band-resolved impact-ionization rate (docs/theory/ii_band_rate_derivation.md, section 3).
  free     : empty-lattice Riemann sum of eq. (2) with all momentum transfers kept vs the Ritchie/Penn quadrature eq. (3),
             N = 24..64, several energies and masses -> convergence table
  bands    : Wannier (EPW Si_hot) vs GPAW bands state by state on the common 24^3 grid (k mapped by Cartesian coordinates)
  overlaps : Wannier TB-gauge overlaps + minimal image vs exact GPAW plane-wave pair densities with umklapp (12^3 grid)
Output: data/benchmarks/ii_band_validate.json (one key per check)
Usage: python src/analysis/ii_band_validate.py free|bands|overlaps
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402
import ii_fullband_gw as F                                 # noqa: E402

OUT = os.path.join(ROOT, 'data', 'benchmarks', 'ii_band_validate.json')
LOSS = '~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'


def load_loss():
    from dmtargets.material_response import MaterialResponse
    m = MaterialResponse.load(dmt_expand(LOSS))
    return F.Loss(m, float(m.E_gap_eV or 1.11))


def ritchie(loss, E, m=1.0, nw=1500, nq=400):
    """Eq. (3) by fine quadrature (1/s)."""
    Ea = E / F.HA; k = np.sqrt(2 * m * Ea)
    ws = np.linspace(loss.w[loss.w > 0][0], E, nw)[:-1] / F.HA
    tot = np.zeros_like(ws)
    for i, w in enumerate(ws):
        kp = np.sqrt(2 * m * (Ea - w)); lq = np.linspace(np.log(k - kp), np.log(k + kp), nq)
        tot[i] = np.trapezoid(loss(np.exp(lq), np.full(nq, w * F.HA)), lq)
    return 2 * m / (np.pi * k) * np.trapezoid(tot, ws) / F.AU_T


def riemann(loss, E, m=1.0, N=32):
    """Eq. (2) for one free band, all momentum transfers kept: simple-cubic grid of final momenta p' covering |p'| <= k, initial p
    on the grid (k along a random irrational direction is replaced by a grid point of the same |p| within one spacing)."""
    Ea = E / F.HA; k = np.sqrt(2 * m * Ea)
    d = 2 * k / N
    i = np.arange(-N // 2 - 1, N // 2 + 2)
    P = np.array(np.meshgrid(i, i, i, indexing='ij')).reshape(3, -1).T * d
    pn = np.linalg.norm(P, axis=1)
    j = np.argmin(np.abs(pn - k) + 1e-9 * np.abs(P[:, 0] - P[:, 1]))          # initial state: grid point with |p| ~ k
    p0 = P[j]; e0 = 0.5 * (p0 @ p0) / m
    Q = p0 - P; qn = np.linalg.norm(Q, axis=1)
    w = (e0 - 0.5 * pn ** 2 / m) * F.HA
    dV = d ** 3; qc = (3 * dV / (4 * np.pi)) ** (1 / 3)
    kern = np.where(qn > 0, 4 * np.pi / np.maximum(qn, 1e-30) ** 2 * dV, 16 * np.pi ** 2 * qc) / (2 * np.pi) ** 3
    qq = np.where(qn > 0, qn, 0.5 * qc)
    G = 2 * (kern * loss(qq, w)).sum() / F.AU_T
    return G, e0 * F.HA


def check_free():
    loss = load_loss()
    rows = []
    for m in (1.0, 0.4):
        for E in (2.5, 4.0, 6.0, 10.0):
            row = dict(m=m, E=E, N={})
            for N in (24, 32, 48, 64):
                G, e0 = riemann(loss, E, m, N)
                R = ritchie(loss, e0, m)
                row['N'][N] = dict(E_grid=e0, riemann=G, ritchie=R, ratio=G / R)
            rows.append(row)
            print(f'm={m} E={E}: ' + '  '.join(f'N{N} {v["ratio"]:.3f}' for N, v in row['N'].items()), flush=True)
    return rows


def check_bands():
    E_w, V, recip_w, Om = F.wannier_bands(24, dmt_expand(os.environ.get('EPW_HOT', '~/work/epw/Si_hot')))
    g = np.load(dmt_expand('~/work/ii/Si_bands_N24.npz')); E_g = g['E']; N = 24
    cell_g, recip_g, _ = F.lattice()
    i = np.arange(N) / N
    kf = np.array(np.meshgrid(i, i, i, indexing='ij')).reshape(3, -1).T
    kc = kf @ recip_w                                                    # Cartesian k of each Wannier grid point
    fg = kc @ np.linalg.inv(recip_g)                                     # GPAW fractional coordinates
    ig = np.mod(np.round(fg * N).astype(int), N)
    assert np.allclose(fg * N, np.round(fg * N), atol=1e-6), 'grids do not coincide'
    Eg_on_w = E_g[ig[:, 0], ig[:, 1], ig[:, 2]]                          # (Nk, 20)
    Ew = E_w.reshape(-1, E_w.shape[-1])
    vbm_w, vbm_g = Ew[:, :4].max(), Eg_on_w[:, :4].max(); cbm_w, cbm_g = Ew[:, 4:].min(), Eg_on_w[:, 4:].min()
    out = dict(gap_wannier=float(cbm_w - vbm_w), gap_gpaw=float(cbm_g - vbm_g), bands=[])
    for b in range(min(Ew.shape[1], Eg_on_w.shape[1])):
        ref = vbm_w if b < 4 else cbm_w; refg = vbm_g if b < 4 else cbm_g
        dE = (Ew[:, b] - ref) - (Eg_on_w[:, b] - refg)
        lo = float(min((Ew[:, b] - ref).min(), (Eg_on_w[:, b] - refg).min())); hi = float(max((Ew[:, b] - ref).max(), (Eg_on_w[:, b] - refg).max()))
        inwin = (Ew[:, b] - vbm_w) < 15.224 - 6.2237                    # EPW frozen window top relative to the VBM
        out['bands'].append(dict(band=b, range_eV=[lo, hi], max_abs=float(np.abs(dE).max()), rms=float(np.sqrt((dE ** 2).mean())),
                                 max_abs_frozen=float(np.abs(dE[inwin]).max()) if inwin.any() else None, frac_frozen=float(inwin.mean())))
        print(f'band {b:2d} [{lo:6.2f},{hi:6.2f}] eV  max|dE| {np.abs(dE).max():.4f}  rms {np.sqrt((dE**2).mean()):.4f}  '
              f'max in frozen window {out["bands"][-1]["max_abs_frozen"]}  (frozen fraction {inwin.mean():.2f})', flush=True)
    return out


def check_overlaps(N=12, n_states=24, gmax_shell=3.5, seed=3):
    """Gamma_nk three ways on an N^3 grid with GPAW energies and the same loss function:
    A: Wannier TB-gauge overlaps, minimal image (what ii_fullband_gw does); B: exact plane-wave (PAW pseudo) overlaps, minimal image;
    C: exact overlaps summed over umklapp Q = q + G0, |G0| <= gmax_shell * (2 pi / a)."""
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    loss = load_loss()
    at = bulk('Si', 'diamond', a=F.A_SI)
    at.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.01), txt=None)
    at.get_potential_energy()
    nb = 20
    c = at.calc.fixed_density(kpts={'size': (N, N, N), 'gamma': True}, symmetry='off', nbands=nb + 4, convergence={'bands': nb}, txt=None)
    recip_g = 2 * np.pi * at.cell.reciprocal() * F.BOHR                   # rows, 1/bohr
    kf = c.get_bz_k_points()                                              # fractional, GPAW basis
    nk = len(kf)
    E = np.array([c.get_eigenvalues(kpt=i)[:nb] for i in range(nk)])
    wfs = c.wfs
    C, M = [], []
    for i in range(nk):
        ps = np.asarray(wfs.kpt_u[i].psit_nG)[:nb]
        ps = ps / np.linalg.norm(ps, axis=1)[:, None]
        G = wfs.pd.get_reciprocal_vectors(q=i, add_q=False)                 # GPAW: already 1/bohr (fix 2026-12-17: no * BOHR)
        _mi = G @ np.linalg.inv(recip_g); assert np.abs(_mi - np.round(_mi)).max() < 1e-4, 'non-integer Miller indices (units)'
        C.append(ps); M.append(np.round(_mi).astype(int))
    off = max(np.abs(m).max() for m in M) + 8; L = 2 * off + 1
    lut = []
    for m in M:                                                           # Miller index -> column, -1 if absent
        t = -np.ones((L, L, L), int); t[m[:, 0] + off, m[:, 1] + off, m[:, 2] + off] = np.arange(len(m)); lut.append(t)
    a_b = F.A_SI / F.BOHR
    g = np.array(np.meshgrid(*[np.arange(-4, 5)] * 3, indexing='ij')).reshape(3, -1).T
    gc = g @ recip_g; G0s = g[np.linalg.norm(gc, axis=1) <= gmax_shell * 2 * np.pi / a_b]
    # Wannier on the same k (map by Cartesian coordinates)
    Ew, Vw, recip_w, Om = F.wannier_bands(N, dmt_expand(os.environ.get('EPW_HOT', '~/work/epw/Si_hot')))
    fw = (kf @ recip_g) @ np.linalg.inv(recip_w)
    iw = np.mod(np.round(fw * N).astype(int), N)
    Vk = Vw[iw[:, 0], iw[:, 1], iw[:, 2]]                                # (nk, nw, nw) TB eigenvectors at the GPAW k order
    nv = 4; vbm = E[:, :nv].max(); cbm = E[:, nv:].min()
    Omega = abs(np.linalg.det(at.cell / F.BOHR))
    dV = (2 * np.pi) ** 3 / (nk * Omega); qc = (3 * dV / (4 * np.pi)) ** (1 / 3)
    rng = np.random.default_rng(seed)
    out = []
    for kind, bands in ((0, range(nv, 18)), (1, range(0, nv))):
        bands = list(bands)
        Ek = (E[:, bands] - cbm) if kind == 0 else (vbm - E[:, bands])
        cand = [(i, b) for i in range(nk) for b in range(len(bands)) if 1.5 <= Ek[i, b] <= 6.0
                and np.min(np.abs(np.delete(E[i], bands[b]) - E[i, bands[b]])) > 0.03]
        for i0, b0 in [cand[j] for j in rng.choice(len(cand), min(n_states, len(cand)), replace=False)]:
            n0 = bands[b0]; e0 = Ek[i0, b0]
            cA = cB = cC = 0.0
            v0 = Vk[i0][:, n0]; c0 = C[i0][n0]; m0 = M[i0]
            for j in range(nk):
                w = e0 - Ek[j]                                                     # (nb_set,)
                if not (w > loss.w[loss.w > 0][0]).any():
                    continue
                qf = kf[i0] - kf[j]                                                # fractional q (any image)
                imgs = qf[None, :] + G0s                                           # all candidate Q (fractional)
                Qc = imgs @ recip_g; Qn = np.linalg.norm(Qc, axis=1)
                jmin = int(np.argmin(Qn))
                # exact overlaps for every image: rho(Q) = sum_m c*_{k'}(m - G0') c_k(m), with G0' = image integer shift
                rho2 = np.zeros((len(imgs), len(bands)))
                shifts = np.round(imgs - qf[None, :]).astype(int)
                for t, sh in enumerate(shifts):
                    mm = m0 - sh                                                   # Miller indices at k'
                    ok = np.all(np.abs(mm) < off, axis=1)
                    col = lut[j][mm[ok, 0] + off, mm[ok, 1] + off, mm[ok, 2] + off]
                    good = col >= 0
                    amp = np.conj(C[j][np.array(bands)][:, col[good]]) @ c0[ok][good]
                    rho2[t] = np.abs(amp) ** 2
                kern = np.where(Qn > 1e-9, 4 * np.pi / np.maximum(Qn, 1e-12) ** 2 * dV, 16 * np.pi ** 2 * qc) / (2 * np.pi) ** 3
                qq = np.where(Qn > 1e-9, Qn, 0.5 * qc)
                Wq = loss(np.repeat(qq[:, None], len(bands), 1), np.repeat(w[None, :], len(imgs), 0))      # (images, bands)
                cC += (kern[:, None] * rho2 * Wq).sum()
                cB += (kern[jmin] * rho2[jmin] * Wq[jmin]).sum()
                tb = np.abs(np.conj(Vk[j][:, bands]).T @ v0) ** 2
                cA += (kern[jmin] * tb * Wq[jmin]).sum()
            r = dict(kind=kind, E=float(e0), A_tb_min=2 * cA / F.AU_T, B_pw_min=2 * cB / F.AU_T, C_pw_umklapp=2 * cC / F.AU_T)
            out.append(r)
            print(f'kind {kind} E {e0:.2f}: A(TB,min) {r["A_tb_min"]:.2e}  B(PW,min) {r["B_pw_min"]:.2e}  C(PW,umklapp) '
                  f'{r["C_pw_umklapp"]:.2e}   A/C {r["A_tb_min"] / max(r["C_pw_umklapp"], 1e-30):.2f}  B/C {r["B_pw_min"] / max(r["C_pw_umklapp"], 1e-30):.2f}',
                  flush=True)
    return dict(N=N, G0_count=int(len(G0s)), states=out)


if __name__ == '__main__':
    what = sys.argv[1]
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    res[what] = {'free': check_free, 'bands': check_bands, 'overlaps': check_overlaps}[what]()
    json.dump(res, open(OUT, 'w'), indent=1)
