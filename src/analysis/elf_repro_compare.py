"""Compare our GPAW loss function (dft/benchmark/elf_repro.py) with DarkELF's published GPAW table, and the DM rates from each.

Our run follows DarkELF's recipe (TB09 + scissor, 8^3 / 70 bands for Si, RPA + local fields). We shell-average |q+G| in both
conventions ('eps': DarkELF's, average eps then form the loss; 'elf': average the loss itself) and compare
  (1) the loss function at fixed |k| (spectra, plasmon peak, omega-window integrals, f-sum),
  (2) total DM-electron rates (heavy/light mediator, omega > E_gap and the Q=1..3 electron bins) with rates.py.
(1)+(2) with the 'eps' convention test our DFT->ELF step against DarkELF's; 'elf' vs 'eps' measures the averaging-order effect.
Usage: python elf_repro_compare.py MATERIAL [NPZ]     -> data/benchmarks/elf_repro_<MATERIAL>.json, latex/figures/V_elf_repro_<MATERIAL>.*
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
from scipy.interpolate import RegularGridInterpolator
from dmtargets.reference_elf import ReferenceELF
from darkelf_rate_check import ours_rate
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
HBARC = 1973.269804                                       # eV A


class TableELF:
    """ELF(k, omega) table (k in eV, omega in eV); callable elf(Q, W) like ReferenceELF; zero outside the table."""

    def __init__(self, k_eV, omega, elf):
        self.k, self.omega = np.asarray(k_eV, float), np.asarray(omega, float)
        self._f = RegularGridInterpolator((self.omega, self.k), np.nan_to_num(elf).T, bounds_error=False, fill_value=0.0)

    def __call__(self, Q, W):
        Q, W = np.broadcast_arrays(np.asarray(Q, float), np.asarray(W, float))
        pts = np.column_stack([W.ravel(), np.clip(Q, self.k[0], None).ravel()])
        return self._f(pts).reshape(Q.shape)


def load_blocks(npz):
    d = np.load(npz, allow_pickle=False)
    blocks = [dict(qG=d[f'qG_{n}'], elf=d[f'elf_{n}'], elf0=d[f'elf0_{n}'], eps_lf=d[f'eps_lf_{n}'], eps_nolf=d[f'eps_nolf_{n}'])
              for n in range(int(d['nq']))]
    return d, blocks


def shells(blocks, omega, edges, convention, lf=True, weights=None):
    """Shell average with IBZ weights: each irreducible q stands for weight*N_k star members (|q+G| shells are star-invariant)."""
    nk = len(edges) - 1; acc = np.zeros((nk, len(omega)), complex); cnt = np.zeros(nk)
    for n, b in enumerate(blocks):
        w = 1.0 if weights is None else weights[n]
        k = np.linalg.norm(b['qG'], axis=1); idx = np.digitize(k, edges) - 1
        val = (b['elf'] if lf else b['elf0']).T if convention == 'elf' else (b['eps_lf'] if lf else b['eps_nolf']).T
        for g in np.where((idx >= 0) & (idx < nk))[0]:
            acc[idx[g]] += w * val[g]; cnt[idx[g]] += w
    with np.errstate(invalid='ignore', divide='ignore'):
        mean = acc / cnt[:, None]
        out = mean.real if convention == 'elf' else -np.imag(1.0 / mean)
    good = cnt > 0
    kc = 0.5 * (edges[1:] + edges[:-1])
    for j in range(out.shape[1]):                      # fill empty shells by linear interpolation in k
        out[~good, j] = np.interp(kc[~good], kc[good], out[good, j])
    return kc, out, cnt


def main(name, npz):
    d, blocks = load_blocks(npz)
    om = d['omega']; w = d['weights']
    edges = np.arange(0.0, 5.01, 0.05)                 # 1/A
    tabs = {c: shells(blocks, om, edges, c, weights=w) for c in ('eps', 'elf')}
    kc = tabs['eps'][0]
    ref = ReferenceELF.from_darkelf(name)
    rho = float(ref.meta.get('rhoT', 2.33)); egap = float(d['egap']); e0 = float(ref.meta.get('e0', 3.6))
    out = dict(material=name, npz=os.path.basename(npz), egap=egap, eshift=float(d['eshift']), gap_tb09=float(d['gap_tb09']),
               K=int(d['K']), ecut=float(d['ecut']), spectra={}, rates={})
    # (1) spectra at fixed k
    Wg = om[(om > egap) & (om < min(om.max(), 60))]
    for kq in (0.2, 0.5, 1.0, 2.0, 3.0):
        j = int(np.argmin(abs(kc - kq)))
        e_ours = {c: np.interp(Wg, om, tabs[c][1][j]) for c in tabs}
        e_ref = ref.elf(np.full_like(Wg, kc[j] * HBARC), Wg)
        row = {}
        for c in tabs:
            row[c] = dict(peak_eV=float(Wg[np.argmax(e_ours[c])]), peak=float(e_ours[c].max()),
                          int_ratio={f'{a}-{b}': float(np.trapezoid(e_ours[c][(Wg >= a) & (Wg < b)], Wg[(Wg >= a) & (Wg < b)]) /
                                                     max(np.trapezoid(e_ref[(Wg >= a) & (Wg < b)], Wg[(Wg >= a) & (Wg < b)]), 1e-30))
                                     for a, b in ((egap, 5), (5, 15), (15, 30), (30, 60))},
                          fsum=float(np.trapezoid(Wg * e_ours[c], Wg)))
        row['darkelf'] = dict(peak_eV=float(Wg[np.argmax(e_ref)]), peak=float(e_ref.max()), fsum=float(np.trapezoid(Wg * e_ref, Wg)))
        out['spectra'][f'{kc[j]:.2f}'] = row
    # (2) rates with identical rate code
    ours = {c: TableELF(kc * HBARC, om, tabs[c][1]) for c in tabs}
    for m in (1, 3, 10, 100, 1000):
        for med in ('heavy', 'light'):
            mev = m * 1e6
            r_ref = ours_rate(ref, mev, med, rho, egap, 50.0, dense=True)
            row = dict(darkelf=r_ref)
            for c in tabs:
                r = ours_rate(ours[c], mev, med, rho, egap, 50.0, dense=True); row[c] = r; row[f'ratio_{c}'] = r / r_ref if r_ref else None
            for Q in (1, 2, 3):
                lo, hi = egap + (Q - 1) * e0, egap + Q * e0
                rr = ours_rate(ref, mev, med, rho, lo, hi, dense=True)
                row[f'Q{Q}_ratio_eps'] = (ours_rate(ours['eps'], mev, med, rho, lo, hi, dense=True) / rr) if rr else None
            out['rates'][f'{m}MeV_{med}'] = row
            print(f'{name} {m:5d} MeV {med:5s}: ours(eps)/DarkELF {row["ratio_eps"] or 0:.3f}  ours(elf)/DarkELF {row["ratio_elf"] or 0:.3f}  '
                  f'Q1..3(eps) ' + ' '.join(f'{row[f"Q{Q}_ratio_eps"] or 0:.2f}' for Q in (1, 2, 3)), flush=True)
    tag = os.path.basename(npz).replace('.npz', '').split(f'elfrep_{name}_')[-1]
    tag = '' if tag in ('k8', 'k12') and name == 'Si' and tag == 'k8' else '_' + tag
    path = os.path.join(ROOT, 'data', 'benchmarks', f'elf_repro_{name}{tag}.json')
    json.dump(out, open(path, 'w'), indent=1)
    # figure: spectra at three k, ours (both conventions) vs DarkELF
    import matplotlib.pyplot as plt
    from figstyle import use, save, SERIES, INK
    use()
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.5), sharey=False)
    for a, kq in zip(ax, (0.5, 1.0, 2.0)):
        j = int(np.argmin(abs(kc - kq)))
        a.plot(Wg, ref.elf(np.full_like(Wg, kc[j] * HBARC), Wg), color=INK, lw=1.2, label='DarkELF (GPAW, published)')
        a.plot(Wg, np.interp(Wg, om, tabs['eps'][1][j]), color=SERIES[0], label='ours, ⟨ε⟩ (DarkELF order)')
        a.plot(Wg, np.interp(Wg, om, tabs['elf'][1][j]), color=SERIES[1], ls='--', label='ours, ⟨ELF⟩')
        a.set_title(f'|k| = {kc[j]:.2f} Å$^{{-1}}$', loc='left', fontsize=8.5); a.set_xlabel('ω (eV)'); a.set_xlim(0, 40)
    ax[0].set_ylabel('Im(−1/ε)'); ax[0].legend(fontsize=6)
    save(fig, f'V_elf_repro_{name}{tag}')
    return out


if __name__ == '__main__':
    name = sys.argv[1]
    npz = sys.argv[2] if len(sys.argv) > 2 else dmt_expand(f'~/work/elfrep/elfrep_{name}_k{8 if name == "Si" else 12}.npz')
    main(name, npz)
