"""Validation band structures: our GPAW bands of the calibration semiconductors vs published data.

For each material: (a) PBE+SOC and r2SCAN+SOC (GPAW, non-self-consistent SOC) with experimental critical points (markers;
error bars where stated) and TB09+SOC eigenvalues on the SCF grid points that lie on the path (TB09 gpw files cannot be
reloaded, so no TB09 lines); (b) for materials with Cohen-Bergstresser (1966) form factors: our scalar-relativistic (no SOC)
bands vs the local EPM (no SOC). Energies relative to each calculation's own VBM.
Inputs: data/benchmarks/bands/<MAT>_<xc>[_soc].json (dft/benchmark/bench_bands.py), expt_critical_points.json,
~/work/benchmark/bench_<MAT>_tb09.json -> copied to data/benchmarks/ (bench_<MAT>_tb09.json) if present.
Outputs: latex/figures/V_bands_<MAT>.{pdf,png}; data/benchmarks/bands/V_bands_summary.json (key energies for the T6 table).
Usage: python src/analysis/fig_V_bands.py [MAT ...]
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
import figstyle as fs
from dmtargets.epm import EPM, FORM_FACTORS

ROOT = fs.ROOT
BANDS = os.path.join(ROOT, 'data', 'benchmarks', 'bands')
TB09_DIRS = [os.path.join(ROOT, 'data', 'benchmarks'), dmt_expand('~/work/benchmark')]
EXPT = json.load(open(os.path.join(BANDS, 'expt_critical_points.json')))
C_R2, C_PBE, C_EPM, C_TB = fs.ENTITY['r2SCAN+SOC'], fs.ENTITY['PBE+SOC'], fs.ENTITY['literature'], fs.ENTITY['TB09']
YWIN = (-6.0, 5.0)
TEX = {'G': r'$\Gamma$', 'L': 'L', 'X': 'X', 'W': 'W', 'K': 'K', 'Z': 'Z', 'F': 'F'}
SHORT = {'Kotani2007': 'Kotani 2007', 'vanSchilfgaarde2006': 'van Schilfgaarde 2006',
         'Vurgaftman2001_via_Wang2013': 'Vurgaftman 2001', 'Strehlow1973_via_arXiv1801.08662': 'Strehlow & Cook 1973',
         'Xia2009': 'Xia et al. 2008 (arXiv:0812.2078)'}


def load(mat, xc, soc):
    f = os.path.join(BANDS, f'{mat}_{xc}{"_soc" if soc else ""}.json')
    return json.load(open(f)) if os.path.exists(f) else None


def tb09_points(mat, ref):
    """TB09+SOC VB-top / CB-bottom on the 8^3 SCF grid points lying on our path (incl. lattice translations and k -> -k)."""
    for d in TB09_DIRS:
        f = os.path.join(d, f'bench_{mat}_tb09.json')
        if os.path.exists(f):
            break
    else:
        return None
    t = json.load(open(f))
    kg = np.array(t['k']); vb = np.array(t['vb']) - t['vbm']; cb = np.array(t['cb']) - t['vbm']
    kp = np.array(ref['k_crystal']); lx = ref['label_x']
    # corners of the path segments in crystal coordinates (path points at the label positions)
    xs = np.array(ref['x'])
    corners = [kp[int(np.argmin(np.abs(xs - x)))] for x in lx]
    B = 2 * np.pi * np.linalg.inv(np.array(ref['cell'])).T
    shifts = np.array(np.meshgrid(*[[-1, 0, 1]] * 3, indexing='ij')).reshape(3, -1).T
    out = []
    for j, g in enumerate(kg):
        for s in (1, -1):
            for n in shifts:
                q = s * g + n
                for i in range(len(corners) - 1):
                    p0, p1 = corners[i], corners[i + 1]
                    d = p1 - p0; L2 = d @ d
                    tpar = (q - p0) @ d / L2
                    if -1e-6 <= tpar <= 1 + 1e-6 and np.linalg.norm(q - p0 - tpar * d) < 1e-5:
                        out.append((lx[i] + tpar * (lx[i + 1] - lx[i]), vb[j], cb[j]))
    if not out:
        return None
    out = np.unique(np.round(np.array(out), 5), axis=0)
    return out, t


def epm_on_path(mat, ref):
    """EPM bands on our path; EPM x mapped segment-wise onto our label positions (lattice constants differ by <1%)."""
    e = EPM(mat)
    ks, x, X = e.path(tuple(ref['labels']), npts=160)
    E = e.bands(ks, nbands=8)
    lx = np.array(ref['label_x'])
    xm = np.interp(x, X, lx)
    return xm, E, e


def label_x(ref, point, k_over_X=None):
    labs, lx = ref['labels'], ref['label_x']
    if point == 'D':
        i = labs.index('G'); j = labs.index('X')
        return lx[i] + k_over_X * (lx[j] - lx[i])
    return lx[labs.index(point)]


NOTES = {
    'PbTe': 'GPAW non-self-consistent SOC fails for Pb: QE scSOC PBE gap at L differs by +281 meV (soc_correction.json); '
            'the PBE+SOC VBM falls on the K-$\\Gamma$ line instead of L.',
    'SnTe': 'GPAW nsc-SOC vs QE scSOC: -42 meV on the L gap (soc_correction.json). Expt gap 0.18 eV not verified (not plotted).',
    'Bi2Se3': 'GPAW nsc-SOC vs QE scSOC: -160 meV on the gap (soc_correction.json).',
}


def decorate(ax, ref, ywin=YWIN):
    for xv in ref['label_x']:
        ax.axvline(xv, color=fs.GRID, lw=0.8, zorder=0)
    ax.axhline(0, color=fs.MUTED, lw=0.6, ls=':', zorder=0)
    ax.set_xticks(ref['label_x']); ax.set_xticklabels([TEX.get(l, l) for l in ref['labels']])
    ax.set_xlim(ref['label_x'][0], ref['label_x'][-1]); ax.set_ylim(*ywin)
    ax.grid(axis='x', visible=False)


def plot_bands(ax, d, color, ls='-', lw=1.3, label=None, alpha=1.0):
    x = np.array(d['x']); E = np.array(d['energies'])
    for n in range(E.shape[1]):
        if E[:, n].max() < YWIN[0] - 1 or E[:, n].min() > YWIN[1] + 1:
            continue
        ax.plot(x, E[:, n], color=color, ls=ls, lw=lw, alpha=alpha, label=label, zorder=3)
        label = None


def expt_markers(ax, mat, ref):
    pts = [p for p in EXPT.get(mat, []) if p.get('E') is not None and p.get('src')]
    first = True
    for p in pts:
        if not (YWIN[0] <= p['E'] <= YWIN[1]):
            continue
        xv = label_x(ref, p['point'], p.get('k_over_X'))
        eb = ax.errorbar(xv, p['E'], yerr=p['err'] if p['err'] else None, fmt='D', ms=5, mfc='white', mec=fs.INK, mew=1.1,
                         ecolor=fs.INK, elinewidth=0.9, capsize=2.5, zorder=6, label='experiment' if first else None)
        for art in [eb.lines[0]] + list(eb.lines[1]) + list(eb.lines[2]):
            art.set_clip_on(False)
        first = False
    return pts


def vb_bottom_note(mat, socs, epm):
    """Valence-band bottom at Gamma (outside the window) as text: ours, EPM, experiment."""
    if mat not in ('Si', 'Ge', 'GaAs'):
        return None
    parts = []
    for xc, nm in (('pbe', 'PBE'), ('r2scan', r'r$^2$SCAN')):
        d = socs[xc]
        if d:
            E = np.array(d['energies']); xs = np.array(d['x'])
            iG = int(np.argmin(np.abs(xs - d['label_x'][d['labels'].index('G')])))
            parts.append(f"{nm} {E[iG, d['nocc'] - 8]:.2f}")
    if epm is not None:
        parts.append(f"EPM {epm.critical_points()['G'][0]:.2f}")
    ex = [p for p in EXPT.get(mat, []) if p['label'].startswith('Gamma1v') and p.get('E') is not None]
    parts.append(f"expt {ex[0]['E']:.1f}$\\pm${ex[0]['err']:.1f}" if ex else 'expt n/a')
    return r'$\Gamma_{1v}$ (eV): ' + ', '.join(parts)


def summary_numbers(mat, ref_soc, ref_sc, epm):
    """Key energies (eV, rel. VBM) at Gamma, X, L of the first CB and the valence-band bottom; band gap."""
    out = {}
    for tag, d in (('soc', ref_soc), ('scalar', ref_sc)):
        if d is None:
            continue
        E = np.array(d['energies']); nocc = d['nocc']; labs = d['labels']; xs = np.array(d['x'])
        r = {'gap': float(E[:, nocc].min()), 'VB_bottom_G': None}
        for l in set(labs):
            i = int(np.argmin(np.abs(xs - d['label_x'][labs.index(l)])))
            r[f'CB_{l}'] = float(E[i, nocc])
        iG = int(np.argmin(np.abs(xs - d['label_x'][labs.index('G')])))
        r['VB_bottom_G'] = float(E[iG, nocc - (8 if tag == 'soc' else 4)])
        out[tag] = r
    if epm is not None:
        c = epm.critical_points()
        out['epm'] = {'CB_G': c['G'][4], 'CB_X': c['X'][4], 'CB_L': c['L'][4], 'VB_bottom_G': c['G'][0],
                      'Delta_min': c['Delta_min'], 'gap': min(c['G'][4], c['X'][4], c['L'][4], c['Delta_min']['E'])}
    return out


def make(mat):
    name = {'Bi2Se3': r'Bi$_2$Se$_3$'}.get(mat, mat)
    socs = {xc: load(mat, xc, True) for xc in ('pbe', 'r2scan')}
    scs = {xc: load(mat, xc, False) for xc in ('pbe', 'r2scan')}
    ref = socs['r2scan'] or socs['pbe']
    if ref is None:
        print(mat, 'no band data'); return None
    has_epm = mat in FORM_FACTORS
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.4), sharey=has_epm, squeeze=False)
    ax = axs[0, 0]
    if socs['pbe']:
        plot_bands(ax, socs['pbe'], C_PBE, label='PBE+SOC')
    if socs['r2scan']:
        plot_bands(ax, socs['r2scan'], C_R2, label=r'r$^2$SCAN+SOC')
    tb = tb09_points(mat, ref)
    if tb is not None:
        P, _ = tb
        ax.plot(P[:, 0], P[:, 1], 'v', color=C_TB, ms=4, zorder=5, label='TB09+SOC (grid)')
        ax.plot(P[:, 0], P[:, 2], '^', color=C_TB, ms=4, zorder=5)
    pts = expt_markers(ax, mat, ref)
    decorate(ax, ref); ax.set_ylabel(r'$E - E_{\rm VBM}$ (eV)')
    ax.set_title(f'(a) {name}: with SOC vs experiment', loc='left')
    epm = None
    if has_epm:
        ax2 = axs[0, 1]
        if scs['pbe']:
            plot_bands(ax2, scs['pbe'], C_PBE, ls='--', lw=1.1, label='PBE (no SOC)')
        if scs['r2scan']:
            plot_bands(ax2, scs['r2scan'], C_R2, ls='--', lw=1.1, label=r'r$^2$SCAN (no SOC)')
        xm, E, epm = epm_on_path(mat, ref)
        for n in range(E.shape[1]):
            ax2.plot(xm, E[:, n], color=C_EPM, lw=1.8, alpha=0.9, zorder=4, label='EPM (CB66)' if n == 0 else None)
        decorate(ax2, ref)
        ax2.set_title(f'(b) {mat}: no SOC vs empirical pseudopotential', loc='left')
    if not has_epm:
        # (b) zoom on the gap region, same data
        ax2 = axs[0, 1]
        for xc, c in (('pbe', C_PBE), ('r2scan', C_R2)):
            if socs[xc]:
                plot_bands(ax2, socs[xc], c)
        if tb is not None:
            ax2.plot(P[:, 0], P[:, 1], 'v', color=C_TB, ms=4, zorder=5); ax2.plot(P[:, 0], P[:, 2], '^', color=C_TB, ms=4, zorder=5)
        zw = (-1.5, 1.5)
        for p_ in pts:
            if zw[0] <= p_['E'] <= zw[1]:
                eb = ax2.errorbar(label_x(ref, p_['point'], p_.get('k_over_X')), p_['E'], yerr=p_['err'] if p_['err'] else None,
                                  fmt='D', ms=5, mfc='white', mec=fs.INK, mew=1.1, ecolor=fs.INK, capsize=2.5, zorder=6)
                for art in [eb.lines[0]] + list(eb.lines[1]) + list(eb.lines[2]):
                    art.set_clip_on(False)
        decorate(ax2, ref, zw)
        ax2.set_title(f'(b) {name}: gap region', loc='left')
    vbb = vb_bottom_note(mat, socs, epm if has_epm else None)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    h, l = [], []
    for a in axs[0]:
        hh, ll = a.get_legend_handles_labels(); h += hh; l += ll
    fig.legend(h, l, loc='lower center', ncol=4, fontsize=7, handlelength=1.8, columnspacing=1.2,
               bbox_to_anchor=(0.5, 0.0))
    srcs = sorted({SHORT.get(p['src'], p['src']) for p in pts if YWIN[0] <= p['E'] <= YWIN[1]})
    note = ('experiment: ' + '; '.join(srcs) + '. ' if srcs else 'no verified experimental band energies in window. ') \
        + 'Energies relative to each VBM.' + ('\n' + vbb + ' (below the window)' if vbb else '') \
        + ('\n' + NOTES[mat] if mat in NOTES else '')
    fig.text(0.5, -0.01, note, fontsize=6.5, color=fs.INK2, ha='center', va='top')
    fs.save(fig, f'V_bands_{mat}')
    s = summary_numbers(mat, socs['r2scan'], scs['r2scan'], epm)
    s['pbe'] = summary_numbers(mat, socs['pbe'], scs['pbe'], None) if socs['pbe'] else None
    if tb is not None:
        s['tb09_grid_gap'] = tb[1]['indirect']
    return s


if __name__ == '__main__':
    fs.use()
    mats = sys.argv[1:] or ['Si', 'Ge', 'GaAs', 'InSb', 'InAs', 'GaSb', 'PbTe', 'SnTe', 'Bi2Se3']
    fsum = os.path.join(BANDS, 'V_bands_summary.json')
    allsum = json.load(open(fsum)) if os.path.exists(fsum) else {}
    for m in mats:
        r = make(m)
        if r is not None:
            allsum[m] = r
            print(m, json.dumps({k: (round(v['gap'], 3) if isinstance(v, dict) and 'gap' in v else v) for k, v in r.items()
                                 if k in ('soc', 'scalar', 'epm')}))
    json.dump(allsum, open(fsum, 'w'), indent=1)
