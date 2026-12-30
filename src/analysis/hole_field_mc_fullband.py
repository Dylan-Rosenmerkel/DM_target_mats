"""Hole drift-diffusion Monte Carlo with the REAL silicon valence bands and band- and energy-resolved EPW scattering rates (2026-12-04).

Successor of hole_field_mc.py, which used two spherical parabolic bands and a 2-parameter (acoustic + optical) fit to the EPW rates
(rms 0.3-0.44 in log rate). Here:

  bands     the top three valence bands (heavy, light, split-off; Kramers pairs merged for spin-orbit) from the Wannier Hamiltonian
            si_hr.dat of the EPW run, tabulated on a cubic k grid around Gamma (|k_i| <= KBOX 2pi/a); group velocities by finite
            differences; trilinear interpolation during the free flights. Warping, non-parabolicity and the split-off band are included.
  rates     the EPW out-scattering rate 1/tau_j(e) = 2 Im Sigma / hbar of band j at hole energy e (linewidth.elself.<T>K, 1920 k near
            Gamma), binned in energy per band -> matched exactly by the model below (up to the clipping noted in the output).
  physics   EPW stores the total rate only, not its split into phonon modes, so the energy exchange is modelled:
            optical  hw = 63 meV, constant coupling (non-polar optical deformation potential), strength taken from the 2-parameter fit
                     of hole_field_mc.py (optical part); final states uniform over all states at e +- hw (true DOS from the grid).
            acoustic the remainder 1/tau_j(e) - optical(e), as a quasi-elastic energy-exchange kernel with steps up to
                     hw_max(e) = 2 hbar u_s k_HH(e) and Bose factors; separable couplings a_j(e) a_j'(e') solved so that the band- and
                     energy-resolved totals equal the EPW ones.
            Every transition rate obeys detailed balance with the Bose factors, so at F = 0 the holes relax to the Boltzmann
            distribution over the TRUE density of states (checked: printed <e> vs the exact grid value).
  output    as hole_field_mc.py: v_d, mobility, D_perp, kappa = e D_perp / (mu k T) vs field at 135 / 185 K
            -> data/benchmarks/hole_field_mc_fullband<TAG>.json (same layout, so diffusion_by_temperature.py and the report can use it)
  LW_CONV   optional dir of a converged low-energy linewidth run (run_si_epw_soc_conv.sh); its rates replace the production ones
            per band below the energy its k set covers (the optical strength still comes from the production 2-parameter fit)
  LW_MODES  optional dir of a MODE-RESOLVED linewidth run (run_si_epw_soc_modes.sh, iverbosity=3; 2026-12-07): the optical-phonon
            coupling beta is then fitted to EPW's optical-branch rates (modes 4-6) instead of to the total rate (2-parameter fit).
            The optical model keeps its form (constant coupling, true DOS at e -+ 63 meV, detailed balance); only its strength
            changes. out['temps'][T]['model'] records beta_fit, beta_modes and how well the constant coupling describes the
            band- and energy-resolved optical rates.
  options   RATE_SCALE (multiply all rates), MC_FIELDS (kV/cm, include 0), TAG, NHOLES, SEED_BASE, TEND_NS, KBOX, NGRID
    python src/analysis/hole_field_mc_fullband.py EPW_DIR [--jobs 7]   (EPW_DIR holds si_hr.dat and run_epw_hlw_gamma/)
"""
import argparse, json, os, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.ndimage import map_coordinates

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hole_field_mc as V1                                     # rate loader + 2-parameter fit (for the optical strength)

HBAR, KB, QE, ME = 1.054571817e-34, 1.380649e-23, 1.602176634e-19, 9.1093837015e-31
ALAT = 10.2631 * 0.529177210903e-10                             # m (celldm(1) of the EPW runs)
KU = 2 * np.pi / ALAT                                           # 1 unit of k = 2 pi / a  [1/m]
HWOP = float(os.environ.get('HWOP_MEV', 63.0)) * 1e-3 * QE; US = 9.0e3; M_HH = 0.53 * ME
# ACOUSTIC_FP=1 (2026-12-08): acoustic kernel from first-principles inputs instead of one sound speed and the heavy-hole mass:
#   a sum over TA and LA branches, each with its DFPT sound speed (US_TA, US_LA [m/s]; defaults = direction averages of the
#   Si_soc DFPT dispersion near Gamma) and weighted by EPW's branch share of the acoustic rate (LW_MODES, modes 1-2 = TA,
#   mode 3 = LA); hole momentum k(e) = DOS-weighted mean |k| of the computed bands at that energy. Set HWOP_MEV=63.8 (DFPT).
ACOUSTIC_FP = os.environ.get('ACOUSTIC_FP', '0') == '1'
US_TA = float(os.environ.get('US_TA', 4.59e3)); US_LA = float(os.environ.get('US_LA', 8.77e3))
RATE_SCALE = float(os.environ.get('RATE_SCALE', 1.0))
MC_FIELDS = tuple(float(x) for x in os.environ.get('MC_FIELDS', '0,0.15,0.3,0.6,1.0,1.4,2.0').split(','))
MC_TEMPS = tuple(int(x) for x in os.environ.get('MC_TEMPS', '135,185').split(','))   # 2026-12-14: other T need linewidth files +
#   table rates at that T (rescale_temperature.py builds them by Bose-factor rescaling)
TAG = os.environ.get('TAG', '')
NHOLES = int(os.environ.get('NHOLES', 4000)); TEND = float(os.environ.get('TEND_NS', 2.0)) * 1e-9
SEED_BASE = int(os.environ.get('SEED_BASE', 1000))          # 2026-12-06: independent MC replicas (default keeps the old seeds)
KBOX = float(os.environ.get('KBOX', 0.20)); NGRID = int(os.environ.get('NGRID', 115))
LW_MODES_EMAX = float(os.environ.get('LW_MODES_EMAX', 0.15))   # [eV] states used to fit the optical coupling to EPW modes
DE = 0.5e-3 * QE; EMAX = 0.30 * QE; NB = int(round(EMAX / DE))   # energy bins for rates / final states
NBAND = 3
G = {}                                                          # tables shared with worker processes (fork)
# S2S=<gkk_table.npz> (2026-12-08): state-to-state collisions. The total rate of each state stays the (converged) EPW rate used for
# self-scattering; the OUTCOME of a real collision is drawn from EPW's own transitions (gkk_table.py): the nearest table state
# (same band, nearest of its directions, nearest energy) is found, one of its transitions is drawn with probability proportional to
# its rate at T, and the hole goes to the final band of that transition with its energy changed by exactly the phonon energy, in the
# direction of k_table + q. This replaces the optical/acoustic model (final band, energy step and direction all from EPW).
S2S = os.environ.get('S2S', '')


def s2s_load(path, T):
    d = np.load(path)
    k = d['k'].astype(float); kn = np.linalg.norm(k, axis=1); uhat = k / kn[:, None]
    D, dinv = np.unique(np.round(uhat, 4), axis=0, return_inverse=True); dinv = dinv.ravel()
    D = D / np.linalg.norm(D, axis=1)[:, None]
    BIG = 1e4                                                   # > any energy in meV
    gkey = (d['band'].astype(int) * len(D) + dinv) * BIG + d['e'].astype(float)
    srt = np.argsort(gkey)
    r = d[f'rate_{T}'].astype(float); st = d['start']; ns = len(k)
    tot = np.add.reduceat(r, st[:-1]); sid = np.repeat(np.arange(ns), np.diff(st))
    cum = np.cumsum(r) - np.repeat(np.r_[0, np.cumsum(tot)[:-1]], np.diff(st))
    cumG = sid + cum / tot[sid]
    tol = 1e-5                                                  # 2026-12-10: was 1e-9, but EPW prints k with ~1e-7 rounding (kz = -1e-7
    wedge = bool(np.all((k[:, 0] >= k[:, 1] - tol) & (k[:, 1] >= k[:, 2] - tol) & (k[:, 2] >= -tol)))   # on [100]) -> wedge False,
    # no folding: every hole used the first-octant table directions unrotated -> spurious drift ~1e5 cm/s, wrong momentum relaxation
    assert wedge or os.environ.get('S2S_ALLOW_FULL', '0') == '1', f'{path}: table k not in the wedge kx >= ky >= kz >= 0'
    return dict(wedge=wedge, D=D, ND=len(D), BIG=BIG, gkey=gkey[srt], gstate=srt, kq=(k[sid] + d['q'].astype(float)) , cumG=cumG,
                q=d['q'].astype(float),
                jf=d['jf'].astype(int), deJ=d['de'].astype(float) * 1e-3 * QE, ns=ns,
                info=dict(table=path, states=int(ns), transitions=int(len(r)), directions=int(len(D)), wedge=wedge))


def s2s_pick(S, band, k, e, rng):
    """transition index for holes (band, k [1/m], e [J]) -> (final band, energy change [J], final direction)"""
    k_own = k
    if S['wedge']:                                              # table in the irreducible wedge kx >= ky >= kz >= 0: fold the
        sgn = np.where(k < 0, -1.0, 1.0)                        # hole there with a cubic operation (axis permutation + signs; O_h
        perm = np.argsort(-np.abs(k), axis=1, kind='stable')    # with time reversal is a symmetry of the SOC bands and couplings)
        k = np.take_along_axis(np.abs(k), perm, 1)
    kh = k / np.maximum(np.linalg.norm(k, axis=1), 1e-30)[:, None]
    di = np.argmax(kh @ S['D'].T, axis=1)
    grp = band * S['ND'] + di; key = grp * S['BIG'] + e / QE * 1e3
    j = np.searchsorted(S['gkey'], key).clip(1, len(S['gkey']) - 1)
    lo, hi = S['gkey'][j - 1], S['gkey'][j]
    glo, ghi = np.floor(lo / S['BIG']), np.floor(hi / S['BIG'])
    use_hi = np.where((glo == grp) & (ghi == grp), np.abs(hi - key) < np.abs(key - lo), ghi == grp)
    st = S['gstate'][np.where(use_hi, j, j - 1)]
    u = rng.uniform(1e-12, 1.0, len(st))
    t = np.searchsorted(S['cumG'], st + u).clip(0, len(S['cumG']) - 1)
    if S2S_KQ:
        # 2026-12-16 opt-in: final direction from the hole's OWN k plus the table's phonon q (unfolded by the same cubic operation),
        # instead of k_table + q. Keeps the memory of the hole's exact k through a collision (with k_table + q the field-induced shift
        # of k within a table direction bin is erased at every collision). Same table units for k and q (2pi/a): convert k_own.
        q = S['q'][t]
        if S['wedge']:
            q0 = np.empty_like(q); np.put_along_axis(q0, perm, q, 1); q = q0 * sgn
        kf = k_own / KU + q
        nhat = kf / np.maximum(np.linalg.norm(kf, axis=1), 1e-30)[:, None]
        return S['jf'][t], S['deJ'][t], nhat
    kq = S['kq'][t]; nhat = kq / np.maximum(np.linalg.norm(kq, axis=1), 1e-30)[:, None]
    if S['wedge']:                                              # unfold: wedge component i belongs to original axis perm[i]
        n0 = np.empty_like(nhat); np.put_along_axis(n0, perm, nhat, 1); nhat = n0 * sgn
    return S['jf'][t], S['deJ'][t], nhat


S2S_DB = os.environ.get('S2S_DB', '1') == '1'                  # exact detailed balance by acceptance (2026-12-10)
DBC = int(os.environ.get('S2S_DBC', 8))                          # coarse energy bins for the balance: DBC * DE = 4 meV (default)
S2S_TRIES = int(os.environ.get('S2S_TRIES', 40))                 # re-draws of a rejected proposal before giving up
S2S_GIVEUP = os.environ.get('S2S_GIVEUP', 'accept')              # after S2S_TRIES: 'accept' the last proposal (default, old), 'null'
#   (keep the state -- WRONG: traps holes, do not use) or 'model' (energy-binned model collision)
S2S_NSAMP = int(float(os.environ.get('S2S_NSAMP', 4e6)))         # equilibrium samples for the balance fluxes
S2S_DBDIR = os.environ.get('S2S_DBDIR', '0') == '1'             # 2026-12-14: balance cells also resolved by table direction
S2S_KQ = os.environ.get('S2S_KQ', '0') == '1'                   # 2026-12-16: final direction = own k + table q (see s2s_pick)


def s2s_dir(S, k):
    """index of the nearest table direction (after folding k into the wedge)"""
    if S['wedge']:
        k = -np.sort(-np.abs(k), axis=1)
    kh = k / np.maximum(np.linalg.norm(k, axis=1), 1e-30)[:, None]
    return np.argmax(kh @ S['D'].T, axis=1)


def s2s_cell(S, nc, band, e, k):
    """balance cell: (band, DBC*DE energy bin) or, with S2S_DBDIR, (band, energy bin, table direction)"""
    c = band * nc + np.clip((e / DE).astype(int) // DBC, 0, nc - 1)
    return c * S['ND'] + s2s_dir(S, k) if S2S_DBDIR else c


def s2s_balance(S, M, B, T, nsamp=None, seed=12345):
    """Acceptance matrix for exact detailed balance of the state-to-state kernel on coarse states c = (band, 4 meV bin).
    Equilibrium holes (pi ~ DOS exp(-e/kT)) are sampled, a collision is proposed for each with the S2S kernel, and the flux
    F(c -> c') = sum of the real-collision rate over samples is accumulated. Accepting a proposal c -> c' with probability
    A = min(1, F(c' -> c) / F(c -> c')) makes the accepted flux symmetric (Metropolis-Hastings), so the kernel obeys detailed
    balance on the coarse states exactly; rejected proposals are null collisions."""
    nsamp = nsamp or S2S_NSAMP
    rng = np.random.default_rng(seed)
    ec = (np.arange(NB) + 0.5) * DE
    p = (M['cnt'] * np.exp(-ec / (KB * T))[None, :]).ravel(); p /= p.sum()
    nc = NB // DBC; ncell = NBAND * nc * (S['ND'] if S2S_DBDIR else 1); F = np.zeros((ncell, ncell))
    done = 0
    while done < nsamp:
        n = min(500_000, nsamp - done); done += n
        sel = rng.choice(p.size, n, p=p); band, ibin = sel // NB, sel % NB
        k = pick_state(rng, M, B, band, ibin)
        e = interp(B, B['eps'], band, k)
        nb2, deJ, nhat = s2s_pick(S, band, k, e, rng)
        k2 = s2s_place(B, nb2, nhat, np.maximum(e + deJ, 0.25 * DE))
        e2 = interp(B, B['eps'], nb2, k2)
        c1 = s2s_cell(S, nc, band, e, k); c2 = s2s_cell(S, nc, nb2, e2, k2)
        g = M['gtot'][band, np.clip((e / DE).astype(int), 0, NB - 1)]
        np.add.at(F, (c1, c2), g)
    # target: symmetric flux F* = diag(d) (F + F^T)/2 diag(d) with the SAME row sums as F (= equilibrium population x EPW total
    # rate), by symmetric Sinkhorn scaling. Proposals c -> c' from the table are accepted with a(c,c') = Q / max_c' Q,
    # Q = F*/F, and re-drawn when rejected, so every real collision still happens (totals = EPW) and lands with P* = F*/rowsum.
    Rw = F.sum(1)
    # direction-resolved cells: many pairs are one-way in the sampled table kernel (c -> c' proposed, c' -> c never), and a
    # one-way flux can never be balanced by acceptance -> geometric-mean target sqrt(F F^T), zero on one-way pairs (2026-12-14)
    Fs = np.sqrt(F * F.T) if S2S_DBDIR else 0.5 * (F + F.T)
    d = np.where(Rw > 0, 1.0, 0.0)
    for _ in range(500):
        r = d * (Fs @ d)
        d = np.where(r > 0, d * np.sqrt(Rw / np.maximum(r, 1e-300)), 0.0)
    Fst = d[:, None] * Fs * d[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        Q = np.where(F > 0, np.minimum(Fst / F, 20.0), 0.0)
    Mx = Q.max(1, keepdims=True); A = np.where(Mx > 0, Q / np.maximum(Mx, 1e-300), 1.0)
    extra = {}
    if S2S_DBDIR:
        # rows with no two-way pair (or a Sinkhorn row sum far off) fall back to the (band, energy) balance of that row's cell,
        # so no hole is ever stuck without collisions; stats of how much equilibrium flux that concerns
        ok = (Rw > 0) & (np.abs(Fst.sum(1) / np.maximum(Rw, 1e-300) - 1) < 0.2)
        ND = S['ND']; nb_ = F.shape[0] // ND
        Fc = F.reshape(nb_, ND, nb_, ND).sum((1, 3)); Rc = Fc.sum(1); Fcs = 0.5 * (Fc + Fc.T); dc = np.where(Rc > 0, 1.0, 0.0)
        for _ in range(500):
            r = dc * (Fcs @ dc); dc = np.where(r > 0, dc * np.sqrt(Rc / np.maximum(r, 1e-300)), 0.0)
        with np.errstate(divide='ignore', invalid='ignore'):
            Qc = np.where(Fc > 0, np.minimum(dc[:, None] * Fcs * dc[None, :] / Fc, 20.0), 0.0)
        Ac = np.where(Qc.max(1, keepdims=True) > 0, Qc / np.maximum(Qc.max(1, keepdims=True), 1e-300), 1.0)
        Afb = np.repeat(np.repeat(Ac, ND, 0), ND, 1)
        A = np.where(ok[:, None], A, Afb); Q = np.where(ok[:, None], Q, Afb * np.where(Mx > 0, 1.0, 1.0))
        extra = dict(fallback_rows=int(np.sum((Rw > 0) & ~ok)), fallback_flux_share=float(Rw[~ok].sum() / Rw.sum()),
                     oneway_flux_share=float(F[(F > 0) & (F.T == 0)].sum() / F.sum()))
    Pach = F * Q; Pach = Pach / np.maximum(Pach.sum(1, keepdims=True), 1e-300) * Rw[:, None]   # achieved flux
    asym0 = float(np.abs(F - F.T).sum() / (2 * F.sum())); asym1 = float(np.abs(Pach - Pach.T).sum() / (2 * Pach.sum()))
    tries = float(np.sum(Rw * Mx.ravel() / np.maximum((F * Q).sum(1) / np.maximum(Rw, 1e-300), 1e-300) * (Rw > 0)) / Rw.sum())
    return A, nc, dict(flux_asymmetry_table=asym0, flux_asymmetry_after=asym1, sinkhorn_rowsum_err=float(np.max(np.abs(
        Fst.sum(1)[Rw > 0] / Rw[Rw > 0] - 1))), mean_tries=tries, samples=int(nsamp), **extra)


def s2s_place(B, band, nhat, etarget):
    """k [1/m] along nhat in band with energy etarget [J] (bisection on the band table; clipped to the box)"""
    rmax = 0.99 * KBOX / np.max(np.abs(nhat), axis=1)
    lo = np.zeros(len(band)); hi = rmax.copy()
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        em = interp(B, B['eps'], band, nhat * (mid * KU)[:, None])
        below = em < etarget; lo = np.where(below, mid, lo); hi = np.where(below, hi, mid)
    return nhat * (0.5 * (lo + hi) * KU)[:, None]


# ------------------------------------------------------------------------------------------------------------ bands from Wannier
def read_hr(f):
    L = open(f).read().split('\n')
    nw, nr = int(L[1]), int(L[2]); i = 3; deg = []
    while len(deg) < nr:
        deg += [int(x) for x in L[i].split()]; i += 1
    dat = np.array([l.split() for l in L[i:i + nr * nw * nw] if l.strip()], float)
    Rv = dat[::nw * nw, :3]
    H = (dat[:, 5] + 1j * dat[:, 6]).reshape(nr, nw, nw).transpose(0, 2, 1)
    deg = np.array(deg, float)
    ws = os.path.join(os.path.dirname(f), os.path.basename(f).replace('_hr.dat', '_wsvec.dat'))
    if WSVEC and os.path.exists(ws):
        return _apply_wsvec(Rv, deg, H, nw, ws)
    return Rv, deg, H, nw


# 2026-12-10: Wannier90 with use_ws_distance = T writes si_wsvec.dat: for each (R, m, n) the hopping belongs to the N shortest
# images R + T_j, each with weight 1/N. Without these shifts (as before this fix) the interpolated bands keep inversion but break the
# cubic mirrors (kx -> -kx differs by up to 18 meV at the box edge), so the MC band table was not cubic: drift (z) and diffusion (x, y)
# came from inequivalent directions, the Einstein relation failed at zero field (D/(mu kT/e) = 1.06-1.31), and the state-to-state
# fold (which assumes the mirrors) gave a spurious zero-field drift of ~1e5 cm/s. EPW applies the shifts itself (use_ws).
WSVEC = os.environ.get('WSVEC', '1') == '1'


def _apply_wsvec(Rv, deg, H, nw, ws):
    L = [l.split() for l in open(ws).read().split('\n')[1:] if l.strip()]
    rix = {tuple(int(x) for x in r): i for i, r in enumerate(Rv)}
    acc = {}
    j = 0
    while j < len(L):
        r1, r2, r3, m, n = (int(x) for x in L[j]); nt = int(L[j + 1][0])
        h = H[rix[(r1, r2, r3)], m - 1, n - 1] / deg[rix[(r1, r2, r3)]] / nt
        for t in L[j + 2:j + 2 + nt]:
            key = (r1 + int(t[0]), r2 + int(t[1]), r3 + int(t[2]))
            if key not in acc:
                acc[key] = np.zeros((nw, nw), complex)
            acc[key][m - 1, n - 1] += h
        j += 2 + nt
    keys = sorted(acc)
    return np.array(keys, float), np.ones(len(keys)), np.stack([acc[k] for k in keys]), nw


def band_energies(hr, kcart):
    """eigenvalues (eV, ascending) at Cartesian k (units 2pi/a); QE ibrav=2 direct vectors"""
    Rv, deg, H, nw = hr
    a = np.array([[-1, 0, 1], [0, 1, 1], [-1, 1, 0]]) / 2.0
    Hf = H.reshape(len(Rv), nw * nw)
    out = np.empty((len(kcart), nw))
    for s in range(0, len(kcart), 20000):
        kc = kcart[s:s + 20000] @ a.T
        ph = np.exp(2j * np.pi * (kc @ Rv.T)) / deg
        out[s:s + 20000] = np.linalg.eigvalsh((ph @ Hf).reshape(-1, nw, nw))
    return out


def build_bands(hr):
    nw = hr[3]; soc = nw == 16
    nval = nw // 2                                              # 8 valence electrons: 4 (scalar) or 8 (spinor) valence bands
    top = [nval - 1, nval - 2, nval - 3] if not soc else [nval - 1, nval - 3, nval - 5]   # one of each Kramers pair
    g = np.linspace(-KBOX, KBOX, NGRID); dk = (g[1] - g[0]) * KU
    kx, ky, kz = np.meshgrid(g, g, g, indexing='ij')
    E = band_energies(hr, np.stack([kx.ravel(), ky.ravel(), kz.ravel()], 1))
    vbm = band_energies(hr, np.zeros((1, 3)))[0, nval - 1]
    eps = np.stack([(vbm - E[:, b]).reshape(NGRID, NGRID, NGRID) * QE for b in top])      # hole energies [J], band 0 = top
    vel = np.stack([np.stack(np.gradient(eps[b], dk), 0) / HBAR for b in range(NBAND)])   # [band, axis, ...] m/s
    return dict(g=g, dk=dk, eps=eps, vel=vel, soc=soc, vbm=vbm)


# ------------------------------------------------------------------------------------------------------------ EPW rates per band
def _band_points(d, T, soc):
    """per band j: hole energies [eV], rates [1/s] and k index of the EPW linewidth points (bands by energy order at each k)"""
    a = np.loadtxt(os.path.join(d, f'linewidth.elself.{T}.000K'), comments='#')
    if a.shape[1] >= 5:                                         # mode-resolved file (iverbosity=3: ik ibnd E imode ImSigma): sum
        key = a[:, 0].astype(int) * 1000 + a[:, 1].astype(int)  # the branches of each state (2026-12-26: column 3 is imode there,
        u, first, inv = np.unique(key, return_index=True, return_inverse=True)   # reading it as ImSigma gave rates x6-15)
        a = np.column_stack([a[first, 0], a[first, 1], a[first, 2], np.bincount(inv, weights=a[:, 4])])
    ik, E, im = a[:, 0].astype(int), -a[:, 2], a[:, 3]          # E: hole energy below the VBM [eV]
    rate = 2 * im * 1e-3 * QE / HBAR
    grp = 2 if soc else 1
    out = []
    for j in range(NBAND):
        ee, rr, kk = [], [], []
        for k in np.unique(ik):
            m = ik == k; o = np.argsort(E[m])                   # ascending hole energy: top band first
            sel = o[j * grp:(j + 1) * grp]
            ee += list(E[m][sel]); rr += list(rate[m][sel]); kk += [k] * len(sel)
        out.append((np.array(ee), np.array(rr), np.array(kk)))
    return out


def _mode_points(d, T, soc):
    """mode-resolved run (iverbosity=3: ik ibnd E imode ImSigma): per band j: hole energies [eV], total and optical-branch
    (modes 4-6) rates [1/s], k index -- bands by energy order at each k, as in _band_points"""
    a = np.loadtxt(os.path.join(d, f'linewidth.elself.{T}.000K'), comments='#')
    assert a.shape[1] == 5, f'{d}: not a mode-resolved (iverbosity=3) linewidth file'
    ik, ib, E, mode, im = a[:, 0].astype(int), a[:, 1].astype(int), -a[:, 2], a[:, 3].astype(int), a[:, 4]
    key = ik * 1000 + ib
    u, inv = np.unique(key, return_inverse=True)
    tot = np.bincount(inv, weights=im); opt = np.bincount(inv, weights=im * (mode >= 4))
    ee = np.bincount(inv, weights=E) / np.bincount(inv)
    kk = u // 1000; f = 2 * 1e-3 * QE / HBAR
    grp = 2 if soc else 1
    out = []
    for j in range(NBAND):
        e_, t_, o_, k_ = [], [], [], []
        for k in np.unique(kk):
            m = np.nonzero(kk == k)[0]; o = m[np.argsort(ee[m])][j * grp:(j + 1) * grp]
            e_ += list(ee[o]); t_ += list(tot[o] * f); o_ += list(opt[o] * f); k_ += [k] * len(o)
        out.append((np.array(e_), np.array(t_), np.array(o_), np.array(k_)))
    return out


def _table(pts, emax=None):
    """median log rate per energy bin; bins above emax[j] (eV) left NaN"""
    tab = np.full((NBAND, NB), np.nan)
    for j, (ee, rr, _) in enumerate(pts):
        ok = (rr > 0) & (ee > 0) & (ee < (np.inf if emax is None else emax[j]))
        b = np.clip((ee[ok] / (DE / QE)).astype(int), 0, NB - 1)
        for i in np.unique(b):
            tab[j, i] = np.exp(np.median(np.log(rr[ok][b == i])))
    return tab


def _fill(tab):
    ec = (np.arange(NB) + 0.5) * DE / QE
    for j in range(NBAND):
        good = np.isfinite(tab[j])
        tab[j] = np.exp(np.interp(ec, ec[good], np.log(tab[j][good])))   # fill gaps; flat beyond the sampled range
    return tab


CONV_INFO = {}
LW_F1 = os.environ.get('LW_F1', '0') == '1'
F1_INFO = {}


def _f1_correct(tab, T, emax=0.05):
    """2026-12-14: EPW's linewidth.elself uses the electron occupation f of the final states with the Fermi level at the VBM, i.e.
    Im Sigma ~ (N + 1 - f) delta_em + (N + f) delta_ab with f < 1 for final states within ~kT of the VBM. For dilute holes in full
    valence bands f = 1. The state-to-state table (gkk_table.py) evaluates the same transitions with f = 1, so per band and hole
    energy R(E) = table total / EPW linewidth (running median of the table states, 3 meV windows) corrects the EPW rates: at 185 K
    EPW is 28 / 15 / 8 % too high at 0-5 / 5-10 / 10-20 meV (135 K: 10 / 4 / 2 %); R -> 1 above ~30 meV. Applied below emax.
    Needs S2S (the table), any T that has tot_<T> and epw_<T> in it."""
    d = np.load(S2S); e = d['e'].astype(float); b = d['band'].astype(int)
    r = d[f'tot_{T}'] / d[f'epw_{T}']
    ec = (np.arange(NB) + 0.5) * DE / QE * 1e3
    info = {}
    for j in range(NBAND):
        m = (b == j) & np.isfinite(r) & (r > 0)
        ee, rr = e[m], r[m]
        g = np.arange(0.0, emax * 1e3 + 3, 1.0)
        med = np.array([np.median(rr[np.abs(ee - x) <= 3]) if np.sum(np.abs(ee - x) <= 3) >= 3 else np.nan for x in g])
        ok = np.isfinite(med)
        if ok.sum() < 3:
            continue
        R = np.interp(ec, g[ok], med[ok]); R = np.where(ec < emax * 1e3, R, 1.0)
        R = np.where(ec < emax * 1e3, R + (1 - R) * np.clip((ec - (emax * 1e3 - 10)) / 10, 0, 1), 1.0)   # taper to 1 over the last 10 meV
        tab[j] = tab[j] * R
        info[str(j)] = {f'{x}meV': float(np.interp(x, ec, R)) for x in (1, 3, 5, 10, 20, 30, 40)}
    F1_INFO[T] = info
    print(f'  T {T}: f = 1 correction of the EPW rates (table / EPW): {info}', flush=True)


def epw_rate_tables(d, T, soc):
    tab = _fill(_table(_band_points(d, T, soc)))
    cd = os.environ.get('LW_CONV', '')
    if not cd:
        return tab
    # converged low-energy rates (run_si_epw_soc_conv.sh: k set |k| <= 0.10 2pi/a, dense fine q): used per band below the energy
    # that the k set covers in EVERY direction (min over directions of the band energy at the outermost radius); production above
    kf = np.loadtxt(os.path.join(cd, 'kgamma_low.txt'), skiprows=1)[:, :3]
    kn = np.linalg.norm(kf, axis=1); outer = np.nonzero(kn > 0.99 * kn.max())[0] + 1
    pts = _band_points(cd, T, soc)
    emax = [float(np.min(ee[np.isin(kk, outer)])) for ee, rr, kk in pts]
    tc = _table(pts, emax)
    ec = (np.arange(NB) + 0.5) * DE / QE
    info = dict(conv_dir=cd, e_switch_meV=[1e3 * e for e in emax], ratio_conv_over_prod_by_band={})
    for j in range(NBAND):
        m = np.isfinite(tc[j]) & (ec > 0.002)
        if m.any():
            r = tc[j][m] / tab[j][m]
            info['ratio_conv_over_prod_by_band'][str(j)] = dict(median=float(np.median(r)), lo_E=float(np.median(r[ec[m] < 0.02])) if (ec[m] < 0.02).any() else None)
            last = np.nonzero(m)[0].max()
            tab[j][: last + 1] = np.where(np.isfinite(tc[j][: last + 1]), tc[j][: last + 1],
                                          np.exp(np.interp(ec[: last + 1], ec[m], np.log(tc[j][m]))))
    CONV_INFO[T] = info
    if LW_F1:
        _f1_correct(tab, T)
    print(f'  T {T}: converged rates from {cd} below {np.round(info["e_switch_meV"], 1)} meV (bands HH, LH, SO); conv/prod '
          f'{ {k: round(v["median"], 3) for k, v in info["ratio_conv_over_prod_by_band"].items()} }', flush=True)
    return tab


# ------------------------------------------------------------------------------------------------------------ transition model
def _acoustic_branch_share(d, T):
    """thermal-weighted share of the acoustic EPW rate carried by TA (modes 1-2) and LA (mode 3), states below LW_MODES_EMAX"""
    a = np.loadtxt(os.path.join(d, f'linewidth.elself.{T}.000K'), comments='#')
    assert a.shape[1] == 5, f'{d}: not a mode-resolved (iverbosity=3) linewidth file'
    E, mode, im = -a[:, 2], a[:, 3].astype(int), a[:, 4]
    w = np.where((E > 0.002) & (E < LW_MODES_EMAX), np.exp(-E * QE / (KB * T)), 0.0)
    ta = float(np.sum(w * im * (mode <= 2))); la = float(np.sum(w * im * (mode == 3)))
    return ta / (ta + la), la / (ta + la)


def build_model(B, T, d):
    eps = B['eps']; dk = B['dk']
    bins = np.clip((eps / DE).astype(int), 0, NB)               # NB = outside the energy range
    cnt = np.stack([np.bincount(bins[j].ravel(), minlength=NB + 1)[:NB] for j in range(NBAND)]).astype(float)
    # CSR lists of grid points per (band, bin) for final-state sampling
    order = [np.argsort(bins[j].ravel(), kind='stable') for j in range(NBAND)]
    start = np.stack([np.concatenate([[0], np.cumsum(np.bincount(bins[j].ravel(), minlength=NB + 1))])[:NB] for j in range(NBAND)])
    Ctot = cnt.sum(0)
    ec = (np.arange(NB) + 0.5) * DE
    epw = epw_rate_tables(d, T, B['soc'])
    # optical strength from the 2-parameter fit (its optical term uses the parabolic DOS factor g(e); here the true DOS)
    Ee, rate = V1.load_rates(T, d)
    (ca, co), _ = V1.fit_couplings(Ee, rate, T)
    N = 1 / np.expm1(HWOP / (KB * T)); sh = int(round(HWOP / DE))
    win = (ec > 0.01 * QE) & (ec < 0.06 * QE) & (Ctot > 0)
    beta = np.median(co * V1.dos_factor(ec[win]) / Ctot[win])    # beta * C(e) ~ co * g(e) where both are DOS-like
    up = np.r_[Ctot[sh:], np.zeros(sh)]; dn = np.r_[np.zeros(sh), Ctot[:-sh]]
    beta_fit = beta; mode_info = {}
    md = os.environ.get('LW_MODES', '')
    if md:                                                     # optical strength from EPW's optical branches (modes 4-6)
        den = N * up + (N + 1) * dn                            # model shape of the optical out-rate per unit beta
        rat, wt = [], []; pe, pr, pw = [], [], []
        for j, (ee, rt, ro, kk) in enumerate(_mode_points(md, T, B['soc'])):
            b = np.clip((ee / (DE / QE)).astype(int), 0, NB - 1)
            ok = (ee > 0.002) & (ee < LW_MODES_EMAX) & (den[b] > 0) & (ro > 0)   # transport energies only (cap added 2026-12-08)
            rat += list(ro[ok] / den[b][ok]); wt += list(np.exp(-ee[ok] * QE / (KB * T)) + (ee[ok] > HWOP / QE))
            pe += list(b[ok]); pr += list(ro[ok]); pw += list(np.exp(-ee[ok] * QE / (KB * T)) + (ee[ok] > HWOP / QE))
            mode_info[f'band{j}_opt_frac_below_63meV'] = float(np.median((ro / np.maximum(rt, 1e-300))[(ee > 0.002) & (ee < 0.06)])) \
                if ((ee > 0.002) & (ee < 0.06)).any() else None
            mode_info[f'band{j}_opt_frac_above_70meV'] = float(np.median((ro / np.maximum(rt, 1e-300))[ee > 0.07])) \
                if (ee > 0.07).any() else None
        rat, wt = np.array(rat), np.array(wt)
        lr = np.log(rat)
        beta = float(np.exp(np.sum(wt * lr) / np.sum(wt)))   # weighted geometric mean: thermal range and the emission region
        mode_info.update(modes_dir=md, beta_fit=float(beta_fit), beta_modes=beta, beta_ratio=beta / float(beta_fit),
                         const_coupling_rms_log=float(np.sqrt(np.sum(wt * (lr - np.log(beta)) ** 2) / np.sum(wt))), n_states=int(len(rat)))
        print(f'  T {T}: optical coupling from EPW modes: beta_modes/beta_fit = {beta / beta_fit:.3f}, '
              f'rms(log) of constant coupling {mode_info["const_coupling_rms_log"]:.2f}', flush=True)
    bvec = np.full(NB, beta)
    if md and os.environ.get('LW_MODES_EDEP', '0') == '1':
        # energy-dependent pair coupling b(e_low): the pair (e, e + hw) has one coupling, used by absorption from e and emission
        # from e + hw, so detailed balance stays exact. ln b = c0 + c1 x + c2 x^2, x = e_low / 0.1 eV, held constant beyond the
        # range of lower energies the EPW states constrain. Fitted to EPW's optical-branch rates (weighted, in log).
        from scipy.optimize import least_squares
        pe, pr, pw = np.array(pe), np.array(pr), np.array(pw)
        lo_max = float(ec[pe].max()) / QE                     # absorption from the highest EPW state constrains b up to there [eV]
        xb = np.minimum(ec / QE, lo_max) / 0.1
        def bfun(c): return np.exp(c[0] + c[1] * xb + c[2] * xb ** 2)
        def res(c):
            bb = bfun(c); m = N * up * bb + (N + 1) * dn * np.r_[np.zeros(sh), bb[:-sh]]
            return np.sqrt(pw) * (np.log(np.maximum(m[pe], 1e-300)) - np.log(pr))
        sol = least_squares(res, [np.log(beta), 0.0, 0.0])
        bvec = bfun(sol.x)
        mode_info.update(edep=True, edep_coef=[float(c) for c in sol.x], edep_lo_max_eV=lo_max,
                         edep_rms_log=float(np.sqrt(np.sum(sol.fun ** 2) / np.sum(pw))),
                         edep_b_over_beta_at=[float(v) for v in bfun(sol.x)[[int(e * 1e-3 * QE / DE) for e in (5, 20, 40, 60)]] / beta])
        print(f'  T {T}: energy-dependent optical coupling: coef {np.round(sol.x, 3)}, rms(log) {mode_info["edep_rms_log"]:.2f}, '
              f'b/beta at 5/20/40/60 meV {np.round(mode_info["edep_b_over_beta_at"], 2)}', flush=True)
    g_ab = bvec * N * up                                       # optical absorption out-rate per bin (pair coupling at e)
    g_em = (N + 1) * dn * np.r_[np.zeros(sh), bvec[:-sh]]      # emission from e uses the pair (e - hw, e)
    g_op = g_ab + g_em
    target = np.maximum(epw - g_op[None, :], 0.05 * epw)        # acoustic remainder per band and bin
    clipped = float(np.mean((epw - g_op[None, :] < 0.05 * epw)[:, (ec > 0.002 * QE) & (ec < 0.15 * QE)]))
    # acoustic kernel K(i, i') = w(i, i') * n(i, i'), symmetric part w with width hw_max(mean energy)
    i_, ip = np.meshgrid(np.arange(NB), np.arange(NB), indexing='ij')
    emean = 0.5 * (ec[i_] + ec[ip]); om = np.abs(ec[i_] - ec[ip])
    if ACOUSTIC_FP:
        md = os.environ.get('LW_MODES', '')
        assert md, 'ACOUSTIC_FP=1 needs LW_MODES (mode-resolved linewidths) for the TA/LA shares'
        f_ta, f_la = _acoustic_branch_share(md, T)
        g = B['g'] * KU; kabs = np.sqrt(g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None, :] ** 2).ravel()
        ksum = sum(np.bincount(bins[j].ravel(), weights=kabs, minlength=NB + 1)[:NB] for j in range(NBAND))
        kbar = np.where(Ctot > 0, ksum / np.maximum(Ctot, 1), 0.0)
        kbar = np.maximum.accumulate(np.where(kbar > 0, kbar, 0.0))            # fill empty bins, monotone in energy
        km = kbar[np.clip(((i_ + ip) // 2), 0, NB - 1)]
        w = 0.0
        for f_b, u_b in ((f_ta, US_TA), (f_la, US_LA)):
            wm = np.maximum(2 * u_b * HBAR * km, 2 * DE)
            w = w + f_b * np.where(om <= wm, np.maximum(om, 0.5 * DE) / wm ** 2, 0.0)
        wmax = np.maximum(2 * US_LA * HBAR * km, 2 * DE)
        ac_info = dict(acoustic_fp=True, f_TA=f_ta, f_LA=f_la, us_TA=US_TA, us_LA=US_LA, hwop_meV=HWOP / QE * 1e3,
                       k_at_10_30_60meV=[float(kbar[int(e * 1e-3 * QE / DE)]) for e in (10, 30, 60)],
                       k_parabolic_HH_same=[float(np.sqrt(2 * M_HH * e * 1e-3 * QE)) / HBAR for e in (10, 30, 60)])
        print(f'  T {T}: acoustic kernel from DFPT/EPW: TA share {f_ta:.3f} (u {US_TA/1e3:.2f} km/s), LA {f_la:.3f} '
              f'(u {US_LA/1e3:.2f} km/s), k(e)/k_HH(e) at 10/30/60 meV '
              f'{np.round(np.array(ac_info["k_at_10_30_60meV"]) / np.array(ac_info["k_parabolic_HH_same"]), 2)}', flush=True)
    else:
        wmax = np.maximum(2 * US * np.sqrt(2 * M_HH * emean), 2 * DE)
        w = np.where(om <= wmax, np.maximum(om, 0.5 * DE) / wmax ** 2, 0.0)
        ac_info = dict(acoustic_fp=False, us=US, hwop_meV=HWOP / QE * 1e3)
    omf = np.maximum(om, 0.5 * DE); Nb = 1 / np.expm1(omf / (KB * T))
    n = np.where(ip < i_, Nb + 1, np.where(ip > i_, Nb, Nb + 0.5))
    K = w * n
    # separable couplings a_j(i): target_j(i) = a_j(i) * sum_i' K(i,i') S(i'),  S(i') = sum_j a_j(i') cnt_j(i')
    a = target / target.mean()
    for it in range(400):
        S = (a * cnt).sum(0)
        Q = K @ S
        a_new = np.where(Q > 0, target / np.maximum(Q, 1e-300), 0.0)
        a_new = np.sqrt(a * a_new) if it < 200 else a_new
        if np.allclose(a_new, a, rtol=1e-9, atol=0):
            break
        a = a_new
    S = (a * cnt).sum(0); Q = K @ S; g_ac = a * Q[None, :]
    occ = cnt > 0
    resid = float(np.max(np.abs(g_ac[occ] / target[occ] - 1)))
    # row distributions for the acoustic final-energy bin and the tables used in the MC
    P_ac = K * S[None, :]; P_ac = np.cumsum(P_ac / np.maximum(P_ac.sum(1, keepdims=True), 1e-300), 1)
    gtot = (epw if S2S else g_ac + g_op[None, :]) * RATE_SCALE   # S2S: real-collision rate = EPW total exactly
    return dict(cnt=cnt, order=order, start=start, Ctot=Ctot, a=a, P_ac=P_ac, g_ac=g_ac * RATE_SCALE, g_ab=g_ab * RATE_SCALE,
                g_em=g_em * RATE_SCALE, gtot=gtot, Gmax=1.05 * gtot[:, :int(0.25 * QE / DE)].max(), sh=sh, bins=bins,
                info=dict(beta=float(beta), optical_from_modes=mode_info, acoustic=ac_info, acoustic_fit_resid=resid, clipped_frac_2_150meV=clipped,
                          epw_vs_v1_rms_log=float(np.sqrt(np.nanmean((np.log(epw[:, 4:300]) - np.log(V1.model_rate(ec[4:300], ca, co, T)))[None] ** 2)))))


def exact_mean_energy(B, M, T):
    ec = (np.arange(NB) + 0.5) * DE; w = M['Ctot'] * np.exp(-ec / (KB * T))
    return float((w * ec).sum() / w.sum() / QE * 1e3)


# ------------------------------------------------------------------------------------------------------------ the Monte Carlo
def pick_state(rng, M, B, band, ibin):
    """random grid point of (band, energy bin) -> k (1/m)"""
    out = np.empty((len(band), 3))
    for j in range(NBAND):
        s = band == j
        if not s.any():
            continue
        c = M['cnt'][j][ibin[s]].astype(int)
        idx = M['order'][j][M['start'][j][ibin[s]] + (rng.uniform(0, 1, s.sum()) * c).astype(int)]
        ii = np.unravel_index(idx, (NGRID,) * 3)
        out[s] = np.stack([B['g'][ii[0]], B['g'][ii[1]], B['g'][ii[2]]], 1) * KU
    return out


def interp(B, field, band, k):
    """trilinear interpolation of a per-band grid quantity at k (1/m)"""
    x = (k / KU + KBOX) / (B['g'][1] - B['g'][0])
    x = np.clip(x, 0, NGRID - 1.001)
    out = np.empty(len(band)) if field.ndim == 4 else np.empty((len(band), 3))
    for j in range(NBAND):
        s = band == j
        if not s.any():
            continue
        if field.ndim == 4:
            out[s] = map_coordinates(field[j], x[s].T, order=1)
        else:
            out[s] = np.stack([map_coordinates(field[j][c], x[s].T, order=1) for c in range(3)], 1)
    return out


def final_band(rng, weights_by_band, ibin):
    w = np.stack([weights_by_band[j][ibin] for j in range(NBAND)], 1)
    w = w / np.maximum(w.sum(1, keepdims=True), 1e-300)
    u = rng.uniform(0, 1, len(ibin))
    return (u[:, None] > np.cumsum(w, 1)).sum(1).clip(0, NBAND - 1)


def model_collide(rng, M, B, bj, bi, uu):
    """energy-binned model collision (acoustic quasi-elastic kernel + optical +-hw, isotropic final state) for holes in bands bj,
    energy bins bi, with uu = the self-scattering uniform (selects acoustic / absorption / emission). Returns (ok, band, k) for the
    holes that got a final state (ok)."""
    gac = M['g_ac'][bj, bi]; gab = M['g_ab'][bi]
    ac = uu < gac; ab = (~ac) & (uu < gac + gab); em = ~(ac | ab)
    newbin = bi.copy()
    if ac.any():
        rr = rng.uniform(0, 1, ac.sum())
        newbin[ac] = (rr[:, None] > M['P_ac'][bi[ac]]).sum(1).clip(0, NB - 1)
    newbin[ab] = np.clip(bi[ab] + M['sh'], 0, NB - 1); newbin[em] = np.clip(bi[em] - M['sh'], 0, NB - 1)
    wts = [M['a'][j] * M['cnt'][j] for j in range(NBAND)]
    nb_ac = final_band(rng, wts, newbin)
    nb_op = final_band(rng, [M['cnt'][j] for j in range(NBAND)], newbin)
    nb = np.where(ac, nb_ac, nb_op)
    ok = M['cnt'][nb, newbin] > 0
    if (~ok).any():                                              # no grid state in that band/bin (very low energies): any band
        nb[~ok] = final_band(rng, [M['cnt'][j] for j in range(NBAND)], newbin[~ok])
        ok = M['cnt'][nb, newbin] > 0
    return ok, nb[ok], pick_state(rng, M, B, nb[ok], newbin[ok])


def mc(args):
    F_kVcm, T, seed = args
    B, M = G['B'], G[T]
    rng = np.random.default_rng(seed)
    F = F_kVcm * 1e5; n = NHOLES
    ec = (np.arange(NB) + 0.5) * DE
    # equilibrium start
    p = (M['cnt'] * np.exp(-ec / (KB * T))[None, :]).ravel(); p /= p.sum()
    sel = rng.choice(p.size, n, p=p); band, ibin = sel // NB, sel % NB
    k = pick_state(rng, M, B, band, ibin)
    r = np.zeros((n, 3)); t = 0.0; samples = []; dt_rec = TEND / 400; t_next = 0.2 * TEND
    Gmax = M['Gmax']; nbox = 0; nev = 0
    while t < TEND:
        dt = rng.exponential(1 / Gmax)
        v = interp(B, B['vel'], band, k)
        r += v * dt                                              # velocity at the start of the flight (dt << 1/rate)
        k[:, 2] += QE * F * dt / HBAR
        out = np.abs(k / KU) > KBOX * 0.995
        if out.any():                                            # rare: leave the table -> reflect that component
            nbox += int(out.any(1).sum()); k = np.where(out, -np.sign(k) * KBOX * 0.99 * KU, k)
        t += dt
        e = interp(B, B['eps'], band, k)
        ib = np.clip((e / DE).astype(int), 0, NB - 1)
        gt = M['gtot'][band, ib]
        u = rng.uniform(0, Gmax, n)
        real = u < gt
        if real.any():
            nev += int(real.sum())
            idx = np.nonzero(real)[0]; bj, bi, uu = band[idx], ib[idx], u[idx]
            if S2S:
                S = G[('s2s', T)]
                nb2 = np.empty(len(idx), int); knew = np.empty((len(idx), 3)); todo = np.arange(len(idx))
                for attempt in range(S2S_TRIES):                 # re-draw rejected proposals (detailed balance, totals kept)
                    p2, dJ, nh = s2s_pick(S, bj[todo], k[idx[todo]], e[idx[todo]], rng)
                    kn = s2s_place(B, p2, nh, np.maximum(e[idx[todo]] + dJ, 0.25 * DE))
                    if 'A' in S and (attempt < S2S_TRIES - 1 or S2S_GIVEUP in ('null', 'model')):
                        nc = S['nc']; en = interp(B, B['eps'], p2, kn)
                        c1 = s2s_cell(S, nc, bj[todo], e[idx[todo]], k[idx[todo]]); c2 = s2s_cell(S, nc, p2, en, kn)
                        ok = rng.uniform(0, 1, len(todo)) < S['A'][c1, c2]
                    else:
                        ok = np.ones(len(todo), bool)
                    nb2[todo[ok]] = p2[ok]; knew[todo[ok]] = kn[ok]; todo = todo[~ok]
                    if not len(todo):
                        break
                if len(todo):                                    # still rejected after S2S_TRIES: null collision (state kept), or
                    nb2[todo] = bj[todo]; knew[todo] = k[idx[todo]]   # S2S_GIVEUP=model: an energy-binned model collision (detailed
                    if S2S_GIVEUP == 'model':                    # balance by construction, isotropic). 'null' alone can trap a
                        okm, nbm, km = model_collide(rng, M, B, bj[todo], bi[todo], uu[todo])   # hole whose proposals all land in
                        nb2[todo[okm]] = nbm; knew[todo[okm]] = km                               # unsampled cells -> ballistic,
                                                                                                 # D ~ 1e4 cm^2/s at F = 0 (2026-12-14)
                band[idx] = nb2
                k[idx] = knew
                deJ = None
            else:
                ok, nbm, km = model_collide(rng, M, B, bj, bi, uu)
                band[idx[ok]] = nbm; k[idx[ok]] = km
        if t >= t_next:
            samples.append((t, r[:, 0].copy(), r[:, 1].copy(), r[:, 2].mean(), float(np.mean(e)) / QE * 1e3,
                            np.bincount(band, minlength=NBAND) / n, float(np.var(r[:, 2]))))
            t_next += dt_rec
    ts = np.array([s[0] for s in samples]); zs = np.array([s[3] for s in samples])
    xy2 = np.array([np.var(s[1]) + np.var(s[2]) for s in samples])
    vd = np.polyfit(ts, zs, 1)[0]; Dp = np.polyfit(ts, xy2, 1)[0] / 4
    Dl = np.polyfit(ts, np.array([s[6] for s in samples]), 1)[0] / 2   # 2026-12-18: longitudinal (along F) diffusion, D_par
    if os.environ.get('SAVE_TS'):                                # 2026-12-15 opt-in: mean z(t) and <x^2+y^2>(t) for transient checks
        os.makedirs(os.environ['SAVE_TS'], exist_ok=True)
        np.savez(os.path.join(os.environ['SAVE_TS'], f'ts{TAG}_{T}K_F{F_kVcm:g}.npz'), t=ts, z=zs, xy2=xy2,
                 E=np.array([s[4] for s in samples]))
    occ = np.mean([s[5] for s in samples], 0)
    return F_kVcm, T, vd, Dp, float(np.mean([s[4] for s in samples])), occ.tolist(), nbox, nev, Dl


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('epw_dir'); ap.add_argument('--jobs', type=int, default=7)
    a = ap.parse_args()
    t0 = time.time()
    hr = read_hr(os.path.join(a.epw_dir, 'si_hr.dat'))
    B = build_bands(hr); G['B'] = B
    print(f'bands: {"spin-orbit" if B["soc"] else "scalar"}, grid {NGRID}^3 over |k_i| <= {KBOX} (2pi/a), '
          f'VBM {B["vbm"]:.4f} eV, built in {time.time() - t0:.0f} s', flush=True)
    lw = os.path.join(a.epw_dir, 'run_epw_hlw_gamma')
    out = dict(method='full-band MC (Wannier bands, band/energy-resolved EPW rates)', epw_dir=a.epw_dir, rate_scale=RATE_SCALE,
               nholes=NHOLES, t_end_ns=TEND * 1e9, kbox=KBOX, ngrid=NGRID, temps={})
    for T in MC_TEMPS:
        M = build_model(B, T, lw); G[T] = M
        if S2S:
            G[('s2s', T)] = s2s_load(S2S, T); M['info']['s2s'] = G[('s2s', T)]['info']
            if S2S_DB:
                A, nc, dbi = s2s_balance(G[('s2s', T)], M, B, T)
                G[('s2s', T)].update(A=A, nc=nc); M['info']['s2s']['detailed_balance'] = dbi
                print(f'  T {T}: detailed-balance acceptance: {dbi}', flush=True)
            print(f'  T {T}: state-to-state collisions from {S2S}: {G[("s2s", T)]["info"]}', flush=True)
        ex = exact_mean_energy(B, M, T)
        print(f'T = {T} K: Gmax {M["Gmax"]:.2e}/s; acoustic fit max resid {M["info"]["acoustic_fit_resid"]:.1e}; '
              f'clipped {M["info"]["clipped_frac_2_150meV"]:.1%}; EPW vs 2-param model rms(log) {M["info"]["epw_vs_v1_rms_log"]:.2f}; '
              f'exact <e> {ex:.2f} meV (3kT/2 = {1.5 * KB * T / QE * 1e3:.2f})', flush=True)
        out['temps'][str(T)] = dict(model=M['info'], exact_mean_E_meV=ex, fields={}, conv_rates=CONV_INFO.get(T), f1_correction=F1_INFO.get(T))
    tasks = [(F, T, SEED_BASE + 10 * i + j) for i, F in enumerate(MC_FIELDS) for j, T in enumerate(MC_TEMPS)]   # default: j = (T == 185)
    with Pool(a.jobs) as pool:
        for F, T, vd, Dp, Em, occ, nbox, nev, Dl in pool.imap_unordered(mc, tasks):
            row = dict(v_d_cm_s=vd * 100, D_perp_cm2_s=Dp * 1e4, D_par_cm2_s=Dl * 1e4, mean_E_meV=Em, band_occupation=occ, left_table=nbox, events=nev)
            if F > 0:
                mu = vd / (F * 1e5); row.update(mu_cm2_Vs=mu * 1e4, kappa=QE * Dp / (mu * KB * T))
            else:
                row.update(mu_cm2_Vs=None, kappa=None)
            out['temps'][str(T)]['fields'][f'{F}'] = row
            print(f'  T {T} F {F:4.2f} kV/cm: mu {row["mu_cm2_Vs"] or 0:7.0f}  D {Dp * 1e4:6.1f} cm^2/s  kappa {row["kappa"] or 0:.3f}  '
                  f'<E> {Em:.2f} meV  bands {np.round(occ, 3)}  left-table {nbox}  [{time.time() - t0:.0f} s]', flush=True)
    for T in MC_TEMPS:
        f = out['temps'][str(T)]['fields']
        lows = sorted(float(x) for x in f if float(x) > 0)
        if '0.0' in f and lows:
            f0 = f['0.0']; fl = f[f'{lows[0]}']
            out['temps'][str(T)]['einstein_check_kappa_low_field'] = QE * f0['D_perp_cm2_s'] * 1e-4 / (fl['mu_cm2_Vs'] * 1e-4 * KB * T)
            out['temps'][str(T)]['equilibrium_check'] = dict(mc_mean_E_meV_F0=f0['mean_E_meV'], exact_meV=out['temps'][str(T)]['exact_mean_E_meV'])
    fn = os.path.join(R, 'data', 'benchmarks', f'hole_field_mc_fullband{TAG}.json')
    json.dump(out, open(fn, 'w'), indent=1)
    print('wrote', fn, f'({(time.time() - t0) / 60:.1f} min)')


if __name__ == '__main__':
    main()
