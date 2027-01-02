"""k-resolved impact-ionization rate of Si from the first-principles loss function on the real bands (GW-type Im Sigma), versus the
free-particle (Ritchie/Penn) rate used in CascadeELF and the published full-band rates (docs/theory/ionization_fp_plan_2026-12-15.md
sec. 9).

Physics. The rate at which a carrier in state (n, k) loses energy w >= E_g to the valence electrons (pair creation, plasmons) is the
GW imaginary self-energy (Hedin 1965; Kotani & van Schilfgaarde, PRB 81, 125201 (2010) for impact ionization), in atomic units

    Gamma_nk = 2 sum_{n'} int_BZ d^3q/(2 pi)^3  4 pi/|q|^2  |<n',k-q| e^{iqr} |n,k>|^2  W(q, eps_nk - eps_{n',k-q})

with W = Im(-1/eps(q, w)) the RPA+LFE loss function of our response package (shell-averaged in |q|), and the final state of the
ionizing carrier ON THE BAND. For free electrons (one parabolic band, unit overlap) this reduces exactly to the Ritchie/Penn
expression of CascadeELF, v lambda^-1 = (2 / (pi k)) int dw int_{q-}^{q+} dq/q W(q, w). The difference near threshold is the
kinematics of the ionizing carrier: on the real bands its final state (0-1 eV) exists only near the band minima, so only a few
momentum transfers q are allowed, and each must also carry a pair excitation of energy w at that q.
Holes: same with hole kinetic energies (eps -> E_VBM - eps) and the valence bands.

Approximations (stated):
  * overlaps |<n'k-q|e^{iqr}|nk>|^2 = 1 for every final band (UPPER bound; the sum over all n' of the true overlaps is 1)
  * q is the minimal image of k - k' (umklapp to the shortest q + G only); W spherically averaged in |q|
  * PBE dispersions; the loss function already carries the scissor to E_g (differences of band energies of the same band set
    are scissor independent)
Outputs: data/benchmarks/ii_fullband_gw.json (shell averages, per-state spread, direction resolution), latex/figures/II_fullband_gw.png
Usage: python src/analysis/ii_fullband_gw.py [--per-shell 60] [--emax 8]
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

HA = 27.211386; BOHR = 0.529177; AU_T = 2.4188843e-17
A_SI = 5.431
OUT = os.path.join(ROOT, 'data', 'benchmarks', 'ii_fullband_gw{}.json')
FIG = os.path.join(ROOT, 'latex', 'figures', 'II_fullband_gw{}.png')


def lattice():
    a = A_SI / BOHR
    cell = 0.5 * a * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    recip = 2 * np.pi * np.linalg.inv(cell).T                  # rows b_i, 1/bohr
    return cell, recip, abs(np.linalg.det(cell))


def qnorm_grid(N, recip):
    """|q| (1/bohr) of the minimal image of each grid displacement (i1, i2, i3)/N; also the Cartesian q."""
    i = np.arange(N); i = np.where(i > N // 2, i - N, i)
    f = np.array(np.meshgrid(i, i, i, indexing='ij')).reshape(3, -1).T / N
    best = None; qbest = None
    for g in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing='ij')).reshape(3, -1).T:
        q = (f + g) @ recip
        n = np.linalg.norm(q, axis=1)
        if best is None:
            best, qbest = n, q
        else:
            s = n < best; best = np.where(s, n, best); qbest[s] = q[s]
    return best.reshape(N, N, N), qbest.reshape(N, N, N, 3)


class Loss:
    """Bilinear W(|q|, w) from the response package; q in 1/bohr, w in eV; zero below E_g."""
    def __init__(self, mrp, Eg):
        self.q = np.asarray(mrp.q_invA, float) * BOHR; self.w = np.asarray(mrp.omega_eV, float)
        W = np.nan_to_num(np.asarray(mrp.elf, float)); W[:, self.w < Eg] = 0.0; self.W = np.clip(W, 0, None)
        self.lq = np.log(self.q)

    def __call__(self, q, w):
        x = np.clip(np.log(np.maximum(q, self.q[0])), self.lq[0], self.lq[-1])
        iq = np.clip(np.searchsorted(self.lq, x) - 1, 0, len(self.q) - 2); tq = (x - self.lq[iq]) / (self.lq[iq + 1] - self.lq[iq])
        y = np.clip(w, self.w[0], self.w[-1])
        iw = np.clip(np.searchsorted(self.w, y) - 1, 0, len(self.w) - 2); tw = (y - self.w[iw]) / (self.w[iw + 1] - self.w[iw])
        W = self.W
        r = (W[iq, iw] * (1 - tq) * (1 - tw) + W[iq + 1, iw] * tq * (1 - tw) + W[iq, iw + 1] * (1 - tq) * tw + W[iq + 1, iw + 1] * tq * tw)
        return np.where((w > 0) & (w <= self.w[-1]), r, 0.0)


def wannier_bands(N, wdir):
    """Bands and tight-binding-gauge eigenvectors on the full Gamma-centred N^3 grid from the EPW/Wannier90 model in wdir
    (si_hr.dat, si.wout). Overlaps <n',k'|e^{iqr}|n,k> ~ V(k')^H V(k) in this gauge (WF centres tau in the phase), the
    approximation EPW uses for the long-range vertex (Verdi & Giustino, PRL 115, 176401 (2015)); valid while q is small
    against the inverse WF spread (~1.2-2 A here).
    Returns E (N,N,N,nw) eV, V (N,N,N,nw,nw), recip (rows, 1/bohr), Omega (bohr^3)."""
    import re
    wout = open(os.path.join(wdir, 'si.wout')).read()
    A = np.array([[float(x) for x in re.search(rf'a_{i}\s+([-0-9.]+)\s+([-0-9.]+)\s+([-0-9.]+)', wout).groups()] for i in (1, 2, 3)]) / BOHR
    fin = wout[wout.rfind('Final State'):]
    tau = np.array([[float(x) for x in m] for m in re.findall(r'WF centre and spread\s+\d+\s+\(\s*([-0-9.]+),\s*([-0-9.]+),\s*([-0-9.]+)\s*\)', fin)]) / BOHR
    L = open(os.path.join(wdir, 'si_hr.dat')).read().split('\n')
    nw = int(L[1]); nr = int(L[2]); nl = (nr + 14) // 15
    deg = np.array(' '.join(L[3:3 + nl]).split(), int)
    dat = np.array(' '.join(L[3 + nl:]).split(), float).reshape(-1, 7)
    R = dat[::nw * nw, :3].astype(int)
    H = (dat[:, 5] + 1j * dat[:, 6]).reshape(nr, nw, nw).transpose(0, 2, 1)     # H[R, m, n] (file order: n slowest? m fastest)
    H /= deg[:, None, None]
    tau = tau[:nw]
    recip = 2 * np.pi * np.linalg.inv(A).T
    i = np.arange(N) / N
    kf = np.array(np.meshgrid(i, i, i, indexing='ij')).reshape(3, -1).T
    ph = np.exp(2j * np.pi * kf @ R.T)                                          # (Nk, nr)
    Hk = np.einsum('kr,rmn->kmn', ph, H)
    kc = kf @ recip
    pt = np.exp(1j * kc @ tau.T)                                                # TB gauge: H_tb = P^* H P, P = diag(e^{ik tau})
    Hk = np.conj(pt)[:, :, None] * Hk * pt[:, None, :]
    Hk = 0.5 * (Hk + np.conj(Hk.transpose(0, 2, 1)))
    E, V = np.linalg.eigh(Hk)
    return E.reshape(N, N, N, nw), V.reshape(N, N, N, nw, nw), recip, abs(np.linalg.det(A))


def rate_state(Ekin, n, idx, Qn, loss, Omega, N, V=None):
    """Gamma (1/s) of the carrier in band n at grid point idx; Ekin (N, N, N, nb) kinetic energies of the carrier's band set.
    Final states: all (k', n') with Ekin' < Ekin(idx, n); q = minimal image of k - k'. V: optional (N,N,N,nw,nb) eigenvectors of
    the same band set (Wannier TB gauge) -> overlaps |V(k')^H V(k)|^2 instead of 1."""
    e0 = Ekin[idx[0], idx[1], idx[2], n]
    sh = tuple(-np.array(idx))
    Ef = np.roll(Ekin, shift=(-idx[0], -idx[1], -idx[2]), axis=(0, 1, 2))   # Ef[d] = Ekin[k + d] -> k' = k + d, q = -d (|q| even)
    w = e0 - Ef                                                               # (N, N, N, nb) energy loss (eV)
    q = Qn[..., None] * np.ones(Ekin.shape[-1])
    q0 = (2 * np.pi) ** 3 / (N ** 3 * Omega)                                  # BZ cell volume (1/bohr^3)
    qc = (3 * q0 / (4 * np.pi)) ** (1 / 3)
    kern = 4 * np.pi / np.maximum(q, 1e-12) ** 2 * q0 / (2 * np.pi) ** 3
    kern[0, 0, 0, :] = 16 * np.pi ** 2 * qc / (2 * np.pi) ** 3               # q = 0 cell, spherical average of 4 pi / q^2
    qq = q.copy(); qq[0, 0, 0, :] = 0.5 * qc
    M2 = 1.0
    if V is not None:
        v0 = V[idx[0], idx[1], idx[2], :, n]
        Vr = np.roll(V, shift=(-idx[0], -idx[1], -idx[2]), axis=(0, 1, 2))
        M2 = np.abs(np.einsum('xyzmb,m->xyzb', np.conj(Vr), v0)) ** 2
    G = 2 * (kern * M2 * loss(qq, w)).sum()                                        # atomic units: Hartree (final-state sum = d^3q)
    return G / AU_T


def free_rate(loss, E, mass=1.0):
    """Ritchie/Penn rate (1/s) for a free carrier of mass m (a.u.) and kinetic energy E (eV), as in dmtargets.ionization.ee_kernel."""
    Ea = E / HA; k = np.sqrt(2 * mass * Ea)
    ws = loss.w[(loss.w < E)]
    tot = 0.0
    for wi in ws:
        kp = np.sqrt(2 * mass * (Ea - wi / HA)); qs = np.exp(np.linspace(np.log(max(k - kp, 1e-4)), np.log(k + kp), 200))
        tot += np.trapezoid(loss(qs, np.full_like(qs, wi)) / qs, qs) * (np.gradient(loss.w)[np.searchsorted(loss.w, wi)] / HA)
    return 2 / (np.pi * k) * tot * mass / AU_T


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--per-shell', type=int, default=60); ap.add_argument('--emax', type=float, default=8.0)
    ap.add_argument('--de', type=float, default=0.25)
    ap.add_argument('--bands', default='wannier', choices=['wannier', 'gpaw'], help='wannier: EPW model with overlaps; gpaw: unit overlaps')
    ap.add_argument('--nk', type=int, default=24); a = ap.parse_args()
    from dmtargets.material_response import MaterialResponse
    import dmtargets.ii_published as IP
    m = MaterialResponse.load(dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'))
    Eg = float(m.E_gap_eV or 1.11)
    loss = Loss(m, Eg)
    nv = 4
    if a.bands == 'gpaw':
        d = np.load(dmt_expand('~/work/ii/Si_bands_N24.npz')); E = d['E']; N = int(d['N']); Vall = None
        cell, recip, Omega = lattice()
    else:
        N = a.nk
        E, Vall, recip, Omega = wannier_bands(N, dmt_expand(os.environ.get('EPW_HOT', '~/work/epw/Si_hot')))
    Qn, Qv = qnorm_grid(N, recip)
    vbm = E[..., :nv].max(); cbm = E[..., nv:].min()
    sets = {0: E[..., nv:] - cbm, 1: vbm - E[..., :nv]}                          # kinetic energies, electrons / holes
    Vs = {0: None, 1: None} if Vall is None else {0: Vall[..., nv:], 1: Vall[..., :nv]}
    rng = np.random.default_rng(1)
    shells = np.arange(Eg + 0.25, a.emax + 1e-9, a.de)
    # direction of each grid k (for anisotropy): Cartesian k of the minimal image
    out = dict(note=__doc__.split('\n')[0], bands=a.bands, Eg=Eg, N=N, shells=shells.tolist(), carriers={})
    t0 = time.time()
    for kind, Ek in sets.items():
        res = dict(E=[], mean=[], median=[], p10=[], p90=[], states=[])
        for Es in shells:
            sel = np.argwhere(np.abs(Ek - Es) < a.de / 2)
            if not len(sel):
                for k_ in ('mean', 'median', 'p10', 'p90'):
                    res[k_].append(None)
                res['E'].append(float(Es)); continue
            pick = sel[rng.choice(len(sel), min(a.per_shell, len(sel)), replace=False)]
            g = np.array([rate_state(Ek, p[3], p[:3], Qn, loss, Omega, N, Vs[kind]) for p in pick])
            kc = Qv[pick[:, 0], pick[:, 1], pick[:, 2]]                              # Cartesian k (minimal image), 1/bohr
            res['E'].append(float(Es)); res['mean'].append(float(g.mean())); res['median'].append(float(np.median(g)))
            res['p10'].append(float(np.percentile(g, 10))); res['p90'].append(float(np.percentile(g, 90)))
            res['states'].append(dict(E=float(Es), rate=g.tolist(), k=kc.tolist(), band=pick[:, 3].tolist()))
            print(f'kind {kind} E {Es:.2f}: mean {g.mean():.2e} median {np.median(g):.2e} p10-p90 {np.percentile(g, 10):.1e}-'
                  f'{np.percentile(g, 90):.1e}  ({len(sel)} states, {time.time() - t0:.0f} s)', flush=True)
        res['free_m1'] = [float(free_rate(loss, e)) for e in shells]
        res['published'] = IP.rate(shells, kind).tolist()
        out['carriers'][str(kind)] = res
        json.dump(out, open(OUT.format('' if a.bands == 'wannier' else '_unit'), 'w'))
    json.dump(out, open(OUT.format('' if a.bands == 'wannier' else '_unit'), 'w'))
    plot(out, FIG.format('' if a.bands == 'wannier' else '_unit'))


def plot(out, fig_path):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for i, (kind, name) in enumerate(((0, 'electrons'), (1, 'holes'))):
        r = out['carriers'][str(kind)]; E = np.array(r['E'])
        ok = np.array([x is not None for x in r['mean']])
        f = lambda k: np.array([x if x is not None else np.nan for x in r[k]])
        ax[i].fill_between(E[ok], f('p10')[ok], f('p90')[ok], color='#1f6fb2', alpha=0.2, lw=0, label='band rate, 10-90% of states')
        ax[i].semilogy(E[ok], f('mean')[ok], '-', color='#1f6fb2', lw=1.8, label='band rate, shell mean (this work)')
        ax[i].semilogy(E, r['free_m1'], '-', color='#c0392b', lw=1.5, label='free particle (Ritchie/Penn, m=1)')
        ax[i].semilogy(E, np.maximum(r['published'], 1e-30), '--', color='k', lw=1.3,
                       label='Kamakura 1994' if kind == 0 else 'Kunikiyo 1996')
        ax[i].set(title=name, xlabel='kinetic energy (eV)', ylim=(1e9, 3e15), xlim=(1, E.max()))
        ax[i].grid(alpha=0.25, lw=0.5)
    ax[0].set_ylabel('impact-ionization rate (1/s)'); ax[0].legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(fig_path, dpi=150)


if __name__ == '__main__':
    main()
