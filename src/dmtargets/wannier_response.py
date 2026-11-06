"""Dense-k RPA loss function from a Wannier tight-binding model (SOC spinor Wannier functions).

Purpose: resolve the 0.3-1.5 eV, small-q region of narrow-gap materials, where an 8^3 DFT response grid represents the whole
Dirac region by one k point (SrSn2As2: one 8^3 cell spans ~0.2 1/A, the Dirac physics lives below ~0.05 1/A).

Physics (one particle, RPA without local fields; spinor bands, no spin factor):
    Im eps_W(q, w) = (4 pi alpha / q^2) * pi * Int d^3k/(2pi)^3 sum_{n occ, m unocc} |rho_mn(k, q)|^2 delta(w - E_m(k+q) + E_n(k))
    rho_mn(k, q) = <psi_m,k+q| e^{iq.r} |psi_n,k> ~= sum_a C*_am(k+q) C_an(k) e^{i q.tau_a}        (tight-binding approximation)
with C(k) the eigenvectors of H(k) = sum_R e^{2 pi i k.R} H(R) / ndeg(R) (Wannier90 convention, no tau in the phase) and tau_a the
Wannier centres. On-site position matrix elements (s-p dipoles within one WF set) are neglected; the strength is checked against the
DFT response where both are valid.

Re eps: Re eps(q, w) = Delta(q_hat) + 1 + KK[Im eps_W](w). Transitions outside the Wannier window (semicore, high bands) are a smooth
constant Delta at w << their onset. Delta is fixed so that the static dielectric constant from all transitions ABOVE w_c equals the
DFT background kappa_bg (the same convention as the k.p splice, dmtargets.dft_elf): Delta = kappa_bg(q_hat) - 1 - KK[Im eps_W * (w >= w_c)](0).

Band gap: a rigid scissor on bands >= nocc (to the target gap of the response; the model's own PBE+SOC gap is wrong).

k sampling: a Gamma-centred uniform full-BZ grid (n^3) plus a fine Cartesian sub-grid inside |k| < kball around Gamma (spacing hfine),
which replaces the coarse points there. Each region is histogrammed separately and broadened with its own Gaussian width.
"""
import numpy as np

ALPHA = 1 / 137.035999084
HBARC = 1973.269804            # eV A


def read_centres(wout):
    """Final Wannier centres (Cartesian, A) from a Wannier90 .wout file."""
    lines = open(wout).read().split('Final State')[-1].splitlines()
    c = [l.split('(')[1].split(')')[0].split(',') for l in lines if 'WF centre and spread' in l]
    return np.array(c, float)


class WannierBands:
    """Scissored bands and centre-phased eigenvectors of a WannierTB model. k in Cartesian 1/A."""

    def __init__(self, tb, cell, centres, nocc, scissor=0.0):
        self.tb, self.cell, self.tau, self.nocc, self.scissor = tb, np.asarray(cell, float), np.asarray(centres, float), nocc, scissor
        self.B = 2 * np.pi * np.linalg.inv(self.cell).T                 # rows: reciprocal vectors (1/A)
        self.Binv = np.linalg.inv(self.B)

    def bands(self, kc, chunk=4096):
        E, U = [], []
        for i in range(0, len(kc), chunk):
            e, u = self.tb.eigh(kc[i:i + chunk] @ self.Binv)
            e[:, self.nocc:] += self.scissor
            E.append(e); U.append(u)
        return np.concatenate(E), np.concatenate(U)

    def gap(self, n=24):
        g = np.arange(n) / n
        kf = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
        E = np.concatenate([self.tb.eig(kf[i:i + 4096]) for i in range(0, len(kf), 4096)])
        E[:, self.nocc:] += self.scissor
        return float(E[:, self.nocc].min() - E[:, self.nocc - 1].max())


def min_image(kc, B):
    """Shortest equivalent of Cartesian k (mod reciprocal lattice)."""
    best = kc.copy(); nb = np.linalg.norm(best, axis=1)
    for s in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing='ij')).reshape(3, -1).T:
        if not s.any():
            continue
        k2 = kc + s @ B; n2 = np.linalg.norm(k2, axis=1); m = n2 < nb
        best[m] = k2[m]; nb[m] = n2[m]
    return best


def two_level_grid(model, n=40, kball=0.25, hfine=0.01):
    """Coarse full-BZ points (outside the ball) and fine Cartesian points (inside), with Brillouin-zone integration weights
    w such that sum_k w f(k) = Int d^3k/(2pi)^3 f(k) (units 1/A^3)."""
    g = (np.arange(n) + 0.0) / n - 0.5
    kf = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
    kc = min_image(kf @ model.B, model.B)
    vol_bz = abs(np.linalg.det(model.B))
    out = np.linalg.norm(kc, axis=1) >= kball
    coarse, wc = kc[out], vol_bz / n ** 3 / (2 * np.pi) ** 3
    m = int(np.ceil(kball / hfine))
    x = (np.arange(-m, m) + 0.5) * hfine
    fine = np.stack(np.meshgrid(x, x, x, indexing='ij'), -1).reshape(-1, 3)
    fine = fine[np.linalg.norm(fine, axis=1) < kball]
    wf = hfine ** 3 / (2 * np.pi) ** 3
    # the ball's volume is represented exactly by the fine grid; the coarse cells cut by the sphere are counted by centre
    return [(coarse, wc), (fine, wf)]


def _hist_region(model, k, wk, q, edges, Ek=None, Uk=None):
    E1, U1 = (Ek, Uk) if Ek is not None else model.bands(k)
    E2, U2 = model.bands(k + q)
    ph = np.exp(1j * model.tau @ q)                                      # e^{i q.tau_a}
    no = model.nocc
    h = np.zeros(len(edges) - 1)
    for i in range(0, len(k), 2048):
        a = U2[i:i + 2048, :, no:].conj(); b = U1[i:i + 2048, :, :no] * ph[None, :, None]
        rho = np.einsum('kam,kan->kmn', a, b)                            # (k, unocc, occ)
        dE = E2[i:i + 2048, no:, None] - E1[i:i + 2048, None, :no]
        hh, _ = np.histogram(dE.ravel(), bins=edges, weights=(np.abs(rho) ** 2).ravel())
        h += hh
    return h * wk


def _broaden(h, dw, sigma):
    x = np.arange(-6 * sigma, 6 * sigma + dw / 2, dw); ker = np.exp(-0.5 * (x / sigma) ** 2); ker /= ker.sum()
    return np.convolve(h, ker, mode='same') / dw


def im_eps(model, regions, qvec, w, sigmas=(0.06, 0.02), cache=None):
    """Im eps_W(q, w) on the grid w (eV) for Cartesian q (1/A). regions from two_level_grid; one Gaussian width per region."""
    dw = min(sigmas) / 4
    edges = np.arange(0.0, w[-1] + 6 * max(sigmas) + dw, dw); centres = 0.5 * (edges[1:] + edges[:-1])
    jd = np.zeros(len(centres))
    for r, ((k, wk), s) in enumerate(zip(regions, sigmas)):
        Ek, Uk = cache[r] if cache is not None else (None, None)
        jd += _broaden(_hist_region(model, k, wk, qvec, edges, Ek, Uk), dw, s)
    jdos = np.interp(w, centres, jd)                                     # 1/A^3 per eV
    q_eV = np.linalg.norm(qvec) * HBARC
    return 4 * np.pi * ALPHA / q_eV ** 2 * np.pi * jdos * HBARC ** 3


def kk_real(w, im):
    """Re eps - 1 from Im eps on [0, w_max] (principal value, odd extension); w must start at 0 and be uniform."""
    wp = w[None, :]; ww = w[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        ker = wp * im[None, :] / (wp ** 2 - ww ** 2)
    ker[~np.isfinite(ker)] = 0.0
    return 2 / np.pi * np.trapezoid(ker, w, axis=1)


def elf_table(model, regions, qmags, w, kappa_bg, w_c=0.3, ndir=6, sigmas=(0.06, 0.02), cache=None, log=print):
    """Direction-averaged <Im[-1/eps]>(|q|, w), plus the direction-averaged Im eps and Re eps (for checks).
    kappa_bg = (kappa_x, kappa_z); directions at polar angles theta in [0, pi/2] from the c axis (z), weighted by sin(theta)."""
    th = (np.arange(ndir) + 0.5) / ndir * np.pi / 2; wt = np.sin(th) / np.sin(th).sum()
    kx, kz = kappa_bg
    elf = np.zeros((len(qmags), len(w))); IM = np.zeros_like(elf); RE = np.zeros_like(elf)
    for i, qm in enumerate(qmags):
        for t, a in zip(th, wt):
            qh = np.array([np.sin(t), 0.0, np.cos(t)])
            im = im_eps(model, regions, qm * qh, w, sigmas, cache)
            kap = kx * qh[0] ** 2 + kz * qh[2] ** 2
            delta = kap - 1 - kk_real(w, np.where(w >= w_c, im, 0.0))[0]
            re = delta + 1 + kk_real(w, im)
            elf[i] += a * im / (re ** 2 + im ** 2); IM[i] += a * im; RE[i] += a * re
        log(f'[wannier_elf] q = {qm:.3f} 1/A done')
    return elf, IM, RE
