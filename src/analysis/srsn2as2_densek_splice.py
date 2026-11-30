"""SrSn2As2 (MATERIAL=SrSn2Sb2 for SrSn2Sb2, k.p only): splice dense-k low-energy loss functions into the chain package and set up CCD-limit variants.

Base: the full-chain package (8^3 GPAW RPA+LF, scissor to the r2SCAN+SOC 47 meV gap, eta -> 0, SOC JDOS factor, large-q tail).
Variants (same detector, ionization and statistics; only the loss function changes):
  kp : base, with w < W_C (0.3 eV), |q| <= Q_MAX replaced by the r2SCAN+SOC 3D BHZ k.p table (dense ball around Gamma)
  wan: kp, plus W_WAN (0.7) <= w < W_TOP (1.5 eV), |q| <= Q_MAX replaced by the PBE+SOC Wannier TB dense-k RPA (scissor to 47 meV)
  wan03: upper bracket, Wannier from 0.3 eV
The omega grid is refined (2 meV below W_TOP) so the narrow-gap onset is resolved; above W_TOP the base grid is kept.
Writes ~/work/dmchain/SrSn2As2/densek_{kp,wan}/ (copies of the chain workspace with the spliced package) and the matching
specs/SrSn2As2_densek_{kp,wan}.yaml; then run  python -m dmchain run specs/SrSn2As2_densek_<v>.yaml --force ccdarksens,limits
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, json, shutil, glob
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets.material_response import MaterialResponse
from scipy.interpolate import RegularGridInterpolator

W = dmt_expand('~/work')
MAT = os.environ.get('MATERIAL', 'SrSn2As2')
BASE = f'{W}/dmchain/{MAT}/newmat'
DK = {'SrSn2As2': f'{W}/wannier_elf', 'SrSn2Sb2': f'{W}/densek_sb2'}[MAT]
KP = {'SrSn2As2': 'kp_elf.npz', 'SrSn2Sb2': 'kp_sb2_elf.npz'}[MAT]
W_C, W_TOP, Q_MAX = 0.3, 1.5, 0.6
W_WAN = 0.7     # PBE over-inversion near Gamma: the Wannier ELF is 2-100x too high below ~0.7 eV (2026-11-06 check vs DFT and k.p)


def interp2(q, w, tab):
    f = RegularGridInterpolator((np.log(q), w), tab, bounds_error=False, fill_value=None)
    return lambda Q, Wv: f(np.stack(np.broadcast_arrays(np.log(np.clip(Q, q[0], q[-1])), Wv), -1))


def splice(variant):
    base = MaterialResponse.load(f'{BASE}/{MAT}_newmat_lq.mrp.h5')
    q, wb = base.q_invA, base.omega_eV
    w = np.unique(np.r_[np.arange(0.0, W_TOP, 0.002), wb[wb >= W_TOP]])
    fb = RegularGridInterpolator((q, wb), base.elf, bounds_error=False, fill_value=0.0)
    Q, Wg = np.meshgrid(q, w, indexing='ij')
    elf = fb(np.stack([Q, Wg], -1))
    small = Q <= Q_MAX
    kp = np.load(f'{DK}/{KP}'); fk = interp2(kp['q_invA'], kp['omega_eV'], np.nan_to_num(kp['elf']))
    m = small & (Wg < W_C) & (Wg >= base.E_gap_eV)
    elf[m] = fk(Q[m], Wg[m])
    elf[(Wg < base.E_gap_eV)] = 0.0
    if variant in ('wan', 'wan03'):
        w_lo = W_C if variant == 'wan03' else W_WAN
        wn = np.load(f'{DK}/wannier_elf.npz'); fw = interp2(wn['q_invA'], wn['omega_eV'], np.nan_to_num(wn['elf']))
        m = small & (Wg >= w_lo) & (Wg < W_TOP)
        elf[m] = fw(Q[m], Wg[m])
    note = {'kp': f'w < {W_C} eV, |q| <= {Q_MAX} 1/A: r2SCAN+SOC 3D BHZ k.p ELF (kappa_bg 19.6/11.5)',
            'wan': f'w < {W_C} eV: k.p as in densek_kp; {W_WAN} <= w < {W_TOP} eV, |q| <= {Q_MAX} 1/A: PBE+SOC Wannier TB dense-k RPA '
                   f'(scissor to 47 meV, two-level k grid 40^3 + 0.01 1/A ball, kappa_bg-calibrated); DFT 0.3-0.7 eV',
            'wan03': f'upper bracket: as wan but Wannier from {W_C} eV (overweights 0.3-0.7 eV, PBE over-inversion)'}[variant]
    out = MaterialResponse(**{**base.__dict__, 'omega_eV': w, 'elf': elf, 'eps_re': None, 'eps_im': None, 'counts': None,
                              'notes': base.notes + ' | dense-k splice: ' + note,
                              'provenance': {**base.provenance, 'densek_splice': dict(variant=variant, W_C=W_C, W_TOP=W_TOP, Q_MAX=Q_MAX)}})
    ws = f'{W}/dmchain/{MAT}/densek_{variant}'
    if os.path.exists(ws):
        shutil.rmtree(ws)
    os.makedirs(ws)
    for f in glob.glob(f'{BASE}/*') + glob.glob(f'{BASE}/.done_*'):
        b = os.path.basename(f)
        if os.path.isdir(f) or b.endswith(('.npz', '.gpw')) or b.startswith('response'):
            continue
        shutil.copy(f, os.path.join(ws, b.replace('_newmat', f'_densek_{variant}')))
    os.remove(os.path.join(ws, '.done_ccdarksens.json')) if os.path.exists(os.path.join(ws, '.done_ccdarksens.json')) else None
    out.save(os.path.join(ws, f'{MAT}_densek_{variant}_lq.mrp.h5'))
    out.save(os.path.join(ws, f'{MAT}_densek_{variant}.mrp.h5'))
    spec = open(f'{ROOT}/specs/{MAT}_newmaterial.yaml').read().replace('tag: newmat', f'tag: densek_{variant}')
    open(f'{ROOT}/specs/{MAT}_densek_{variant}.yaml', 'w').write(
        f'# {MAT} dense-k variant "{variant}": workspace prepared by src/analysis/srsn2as2_densek_splice.py ({note}).\n' + spec)
    # continuity diagnostics at the seams (|q| = 0.1 1/A)
    i = np.argmin(abs(q - 0.1))
    seam = {f'{x:.3f}': float(np.interp(x, w, elf[i])) for x in (0.29, 0.31, 1.49, 1.51)}
    print(variant, 'ELF at |q|=0.1 1/A around the seams:', {k: f'{v:.3g}' for k, v in seam.items()}, flush=True)
    return ws


if __name__ == '__main__':
    for v in sys.argv[1:] or ['kp', 'wan', 'wan03']:
        print(splice(v))
