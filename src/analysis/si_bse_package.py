"""Write the excitonic loss package: the ab initio PBE RPA+LFE package (abinitio_switch central or +-1 sigma) times the BSE/RPA
ratio R(|q|, w) of si_bse_ratio.py (created-pair electron-hole interaction; docstring there).

R(|q|, w): ratio of 0.2 eV-smoothed BSE and RPA loss functions, averaged over the computed directions (Gamma-X, Gamma-L) on a
common |q| grid, interpolated linearly in |q| and w. The 4v+4c BSE basis describes losses up to ~8 eV: R is used for w <= W1 and
tapered linearly to 1 at W2 (default 8 -> 12 eV); above W2 the package is unchanged. |q| below the smallest computed |q|: held.
|q| above the largest computed |q| (umklapp |q+G|): 'hold' keeps the last value, 'taper' goes linearly to 1 at 2x that |q|
(the two bracket the unknown large-|q| behaviour and are run as a systematic).
Usage: python si_bse_package.py N=10 qmode=hold [W1=8 W2=12 form=pointwise|align|align_qp sig=0.3 dirs=XL|XLK|X|L|K shift=auto|weighted|median20]   (env DMT_ABINITIO=1, DMT_EXC=bse_hold, optional DMT_EG_NSIGMA)
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402
from dmtargets.material_response import MaterialResponse   # noqa: E402


def ratio_grid(N, qmode, W1, W2):
    d = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', f'bse_ratio_N{N}.json')))
    rows = [r for r in d['rows'] if r['file'].count('_') == 1]            # default basis only (convergence runs carry suffixes)
    w = np.array(rows[0]['w'])
    by = {}
    for r in rows:
        by.setdefault(r['dir'], []).append((r['q_invA'], np.array(r['ratio'])))
    qs = np.unique(np.round([r['q_invA'] for r in rows], 3))
    qg = np.linspace(qs.min(), qs.max(), 12)
    R = np.zeros((len(qg), len(w)))
    for dr, lst in by.items():                                             # per direction: interpolate in |q|, then average
        lst.sort(key=lambda t: t[0]); qd = np.array([t[0] for t in lst]); Rd = np.array([t[1] for t in lst])
        R += np.array([[np.interp(q, qd, Rd[:, i]) for i in range(len(w))] for q in qg])
    R /= len(by)
    tw = np.clip((W2 - w) / (W2 - W1), 0, 1)                               # 1 below W1 ... 0 above W2
    R = 1 + (R - 1) * tw[None, :]
    return qg, w, R, dict(N=N, qmode=qmode, W1=W1, W2=W2, dirs=sorted(by), q_computed=qs.tolist())


def ratio_grid_aligned(N, qmode, W1, W2, sig=0.3):
    """form=align (2026-12-17): R from the BSE / RPA POLES with the rigid red-shift removed. In every computed q the BSE poles sit
    ~70 meV below the RPA ones (lowest pole: 60-80 meV at N8-N12, falling slowly with N) -- the coarse-k overbinding of the
    exciton (measured Si exciton binding 14.7 meV). A pointwise ratio of two steep, discretely sampled onsets shifted by 70 meV is
    dominated by the shift (ratios 2-1e10 near each q's onset depending on the broadening). Here
        R_align(q, w) = L_BSE,sig(w - delta(q)) / L_RPA,sig(w),   delta = lowest RPA pole - lowest BSE pole (weights > 1e-6 max),
    with both spectra Gaussian-broadened by sig (0.3 eV: the pole spacing at these meshes), i.e. the spectral-weight enhancement
    without the unconverged shift. The difference to form=pointwise (bse_hold) is carried as a nuisance."""
    d = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', f'bse_ratio_N{N}.json')))
    rows = [r for r in d['rows'] if r['file'].count('_') == 1]
    wdir = dmt_expand(os.environ.get('DMT_BSE_DIR', '$DMT_WORK/bse_si'))
    w = np.array(rows[0]['w']); by = {}; shifts = {}
    for r in rows:
        tag = f"{r['dir']}{r['j']}"
        wb, cb = np.loadtxt(os.path.join(wdir, f'N{N}', f'eig_{tag}_BSE.dat'), unpack=True)[1:]
        wr, cr = np.loadtxt(os.path.join(wdir, f'N{N}', f'eig_{tag}_RPA.dat'), unpack=True)[1:]
        dl = float(wr[cr > 1e-6 * cr.max()].min() - wb[cb > 1e-6 * cb.max()].min())
        Lb = np.exp(-0.5 * ((w[:, None] - (wb[None, :] + dl)) / sig) ** 2) @ cb
        Lr = np.exp(-0.5 * ((w[:, None] - wr[None, :]) / sig) ** 2) @ cr
        onset = wr[cr > 1e-6 * cr.max()].min()                             # below each q's RPA onset (- 2 sig): no information -> 1
        Ra = np.where(w > onset - 2 * sig, Lb / np.maximum(Lr, 1e-300), 1.0)
        by.setdefault(r['dir'], []).append((r['q_invA'], Ra)); shifts[tag] = dl
    qs = np.unique(np.round([r['q_invA'] for r in rows], 3))
    qg = np.linspace(qs.min(), qs.max(), 12)
    R = np.zeros((len(qg), len(w)))
    for dr, lst in by.items():
        lst.sort(key=lambda t: t[0]); qd = np.array([t[0] for t in lst]); Rd = np.array([t[1] for t in lst])
        R += np.array([[np.interp(q, qd, Rd[:, i]) for i in range(len(w))] for q in qg])
    R /= len(by)
    tw = np.clip((W2 - w) / (W2 - W1), 0, 1)
    R = 1 + (R - 1) * tw[None, :]
    return qg, w, R, dict(N=N, qmode=qmode, W1=W1, W2=W2, dirs=sorted(by), q_computed=qs.tolist(), form='align', sig=sig,
                          shift_eV=shifts)


# 2026-12-18 (doc sec. 8n): direction sets and the QP form.
# 2026-12-18 pm: dinf (eV, default 0) = converged part of the rigid BSE red shift, delta_N = dinf + b/N fitted on N = 8-12
# medians (0.0134 eV); dinf > 0 keeps it in the aligned ratio (variant chain bse_dinf_qp, budget row 'excitonic shift, converged part').
# Orientation average of an O_h-invariant R(q^, |q|, w) from three directions: the weights 10/35 [100] (X), 16/35 [110] (K),
# 9/35 [111] (L) integrate every cubic harmonic up to l = 6 exactly (K_4 = x^4 + y^4 + z^4 - 3/5: 10(2/5) + 16(-1/10) + 9(-4/15) = 0;
# the l = 6 invariant x^2 y^2 z^2 - 1/105: -35/105 + 9/27 = 0). 'XL' keeps the original equal-weight pair; one letter = one
# direction (direction-spread systematic).
DIR_WEIGHTS = {'XL': {'X': 0.5, 'L': 0.5}, 'XLK': {'X': 10 / 35, 'K': 16 / 35, 'L': 9 / 35},
               'X': {'X': 1.0}, 'L': {'L': 1.0}, 'K': {'K': 1.0}}


def overbinding(wr, cr, wb, cb, how='median20'):
    """Rigid BSE red-shift delta = RPA - BSE pair energies at the bottom of the spectrum (coarse-k excitonic overbinding).
    'weighted' (2026-12-17, form=align X/L builds): lowest pole with oscillator weight > 1e-6 of the maximum in each spectrum. At
    K2 / K3 (N10) that threshold picks DIFFERENT transitions in the two spectra (0.651 / -0.070 eV); the lowest poles have weights
    ~1e-16 by symmetry. 'median20' (2026-12-18, default of every v2 build): median of the 20 lowest sorted eigenvalue differences --
    the Hamiltonian's own overbinding, independent of oscillator strengths: 0.077-0.081 eV at every X/L/K point (N10)."""
    if how == 'weighted':
        return float(wr[cr > 1e-6 * cr.max()].min() - wb[cb > 1e-6 * cb.max()].min())
    k = 20
    return float(np.median(np.sort(wr)[:k] - np.sort(wb)[:k]))


def ratio_grid_v2(N, qmode, W1, W2, sig, form, dirs, shift='median20', dinf=0.0):
    """R(|q|, w) for form = pointwise | align | align_qp over the direction set `dirs` (DIR_WEIGHTS).
    align_qp: numerator = BSE on G0W0 quasiparticle energies (si_bse_ratio.py q ... qp=1, files *_qp1_*), Gaussian sig, shifted by
    its own excitonic overbinding (lowest RPA_QP pole - lowest BSE_QP pole, the same coarse-k artefact align removes); denominator =
    the scissor RPA of the base package. R then carries both the e-h interaction and the quasiparticle band dispersion."""
    wts = DIR_WEIGHTS[dirs]
    rows = [r for r in json.load(open(os.path.join(ROOT, 'data', 'si_ionization', f'bse_ratio_N{N}.json')))['rows']
            if r['file'].count('_') == 1]
    pk = os.path.join(ROOT, 'data', 'si_ionization', f'bse_ratio_N{N}_K.json')
    if os.path.exists(pk):
        rows += [r for r in json.load(open(pk))['rows'] if r['file'].count('_') == 1]
    rows = [r for r in rows if r['dir'] in wts]
    miss = sorted(set(wts) - {r['dir'] for r in rows})
    if miss:
        raise FileNotFoundError(f'no BSE rows for directions {miss} at N{N}')
    wdir = dmt_expand(os.environ.get('DMT_BSE_DIR', '$DMT_WORK/bse_si'))
    w = np.array(rows[0]['w']); by = {}; shifts = {}
    for r in rows:
        tag = f"{r['dir']}{r['j']}"
        if form == 'pointwise':
            Ra = np.array(r['ratio'])
        else:
            nb = f'eig_{tag}_qp1_BSE.dat' if form == 'align_qp' else f'eig_{tag}_BSE.dat'
            nr = f'eig_{tag}_qp1_RPA.dat' if form == 'align_qp' else f'eig_{tag}_RPA.dat'
            wb, cb = np.loadtxt(os.path.join(wdir, f'N{N}', nb), unpack=True)[1:]
            wr, cr = np.loadtxt(os.path.join(wdir, f'N{N}', nr), unpack=True)[1:]           # sets the overbinding shift
            dl = overbinding(wr, cr, wb, cb, shift) - dinf      # dinf: keep the converged (N -> inf) part of the red shift
            w0, c0 = (np.loadtxt(os.path.join(wdir, f'N{N}', f'eig_{tag}_RPA.dat'), unpack=True)[1:] if form == 'align_qp'
                      else (wr, cr))                                                     # denominator: scissor RPA
            Lb = np.exp(-0.5 * ((w[:, None] - (wb[None, :] + dl)) / sig) ** 2) @ cb
            Lr = np.exp(-0.5 * ((w[:, None] - w0[None, :]) / sig) ** 2) @ c0
            onset = min(w0[c0 > 1e-6 * c0.max()].min(), wb[cb > 1e-6 * cb.max()].min() + dl)
            Ra = np.where(w > onset - 2 * sig, Lb / np.maximum(Lr, 1e-300), 1.0)
            shifts[tag] = dl
        by.setdefault(r['dir'], []).append((r['q_invA'], Ra))
    qs = np.unique(np.round([r['q_invA'] for r in rows], 3))
    qg = np.linspace(qs.min(), qs.max(), 12)
    R = np.zeros((len(qg), len(w))); W = 0.0
    for dr, lst in by.items():
        lst.sort(key=lambda t: t[0]); qd = np.array([t[0] for t in lst]); Rd = np.array([t[1] for t in lst])
        R += wts[dr] * np.array([[np.interp(q, qd, Rd[:, i]) for i in range(len(w))] for q in qg]); W += wts[dr]
    R /= W
    tw = np.clip((W2 - w) / (W2 - W1), 0, 1)
    R = 1 + (R - 1) * tw[None, :]
    return qg, w, R, dict(N=N, qmode=qmode, W1=W1, W2=W2, dirs=sorted(by), dir_weights=wts, q_computed=qs.tolist(), form=form,
                          sig=sig, shift_eV=shifts, shift_def=shift, dinf_eV=dinf)


def main():
    D = dict(N=10, qmode='hold', W1=8.0, W2=12.0, form='pointwise', sig=0.3, rscale=1.0, dirs='XL', shift='auto', dinf=0.0)
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); D[k] = type(D[k])(v)
    import abinitio_switch as AB
    assert AB.ON and AB.XSUF, 'set DMT_ABINITIO=1 and DMT_EXC'
    src = dmt_expand(AB.PKG.replace(AB.XSUF + '.mrp.h5', '.mrp.h5'))
    m = MaterialResponse.load(src)
    if D['dirs'] == 'XL' and D['form'] in ('align', 'pointwise') and D['shift'] in ('auto', 'weighted'):   # original builds
        qg, w, R, meta = (ratio_grid_aligned(D['N'], D['qmode'], D['W1'], D['W2'], D['sig']) if D['form'] == 'align'
                          else ratio_grid(D['N'], D['qmode'], D['W1'], D['W2']))
    else:
        assert not (D['form'] == 'align_qp') ^ AB.QPBANDS, 'form=align_qp goes with a *_qp chain (QP bands) and only there'
        qg, w, R, meta = ratio_grid_v2(D['N'], D['qmode'], D['W1'], D['W2'], D['sig'], D['form'], D['dirs'],
                                       'median20' if D['shift'] == 'auto' else D['shift'], D['dinf'])
    if D['rscale'] != 1.0:                                                # BSE mesh nuisance: (R - 1) x rscale (N10 -> N12: ~+-20 %)
        R = 1 + (R - 1) * D['rscale']; meta['rscale'] = D['rscale']
    q = np.asarray(m.q_invA); om = np.asarray(m.omega_eV)
    Rw = np.array([np.interp(om, w, R[i], right=1.0) for i in range(len(qg))])          # [nqg, nw_pkg]
    Rq = np.array([np.interp(np.clip(qq, qg[0], qg[-1]), qg, Rw[:, j]) for j in range(len(om)) for qq in [q]]).T  # [nq, nw]
    if D['qmode'] == 'taper':
        f = np.clip((2 * qg[-1] - q) / qg[-1], 0, 1)                       # 1 at q_max ... 0 at 2 q_max
        f = np.where(q <= qg[-1], 1.0, f)
        Rq = 1 + (Rq - 1) * f[:, None]
    m.elf = np.asarray(m.elf) * Rq
    for k in ('eps_re', 'eps_im'):                                        # dielectric parts no longer consistent with elf: drop
        if hasattr(m, k) and getattr(m, k) is not None:
            setattr(m, k, None)
    m.provenance = {**(m.provenance or {}), 'bse_ratio': json.dumps(meta), 'source_package': src}
    out = dmt_expand(AB.PKG); m.save(out)
    i1 = np.argmin(abs(q - 0.5)); i2 = np.argmin(abs(q - 1.0)); i3 = np.argmin(abs(q - 2.0))
    for i in (i1, i2, i3):
        print(f'|q| {q[i]:.2f}/A  R at w 1.5/2/3/4/6/8/10: ' + ' '.join(f'{np.interp(x, om, Rq[i]):.2f}' for x in (1.5, 2, 3, 4, 6, 8, 10)))
    print('wrote', out, meta)


if __name__ == '__main__':
    main()
