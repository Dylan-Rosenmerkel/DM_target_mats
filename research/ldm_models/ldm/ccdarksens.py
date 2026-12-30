"""(mass, coupling) rate grids in the CCDarkSens contract and the C++ profile-likelihood limit, for any model in this package.

CCDarkSens (DAMIC-M) separates physics from detector + statistics: a model only has to provide dR/dE tables (CSV, events/kg/yr/eV),
one per grid point. The C++ scan then applies the ionization model P(n_e|E), the pattern / n_e response, dark current and the
profile likelihood, interpolating the signal between neighbouring grid points (no scaling law assumed).

Every model here is linear in one coupling (sigma_e-bar, f * sigma_e-bar, sigma_n, ...) once the other parameters (mediator mass,
mass splitting delta, ...) are fixed, so the rate is computed once per mass at a reference coupling and written at every grid
coupling. The scan uses the generic pass-through model type of patch 0002 (model.type = "millicharge": DMElectronModel that
loads full physical spectra; the name is historical), with the coupling on the grid axis "sigma_e_cm2". The coupling the limit
is quoted in is whatever the files were written in; ldm.<model> modules convert it to model parameters afterwards.
"""
import json
import os
import re
import subprocess
import sys

import numpy as np

from .core import REPO, dmt_expand

sys.path.insert(0, os.path.join(REPO, 'integrations', 'ccdarksens'))
from run_cpp_trial import resolve, threshold_table, DE_EV, CCD, ROOTPY, CFG   # noqa: E402

TEMPLATE = 'dRdE_{material}_{mediator}_m{mchi_MeV}_s{sigma_e_cm2}.csv'
_RATE_RE = re.compile(r'^dRdE_.+_m(?P<m>[0-9]+\.[0-9]{6})_s(?P<g>[0-9.eE+-]+)\.csv$')
SI_CARD = os.path.join(REPO, 'integrations', 'ccdarksens', 'materials', 'Si_dmchain.json')
ANALYSES = {'pattern_lowdc': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json',     # 1 kg-yr pattern projection, low dark current
            'ne20_dc1e3': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json',            # n_e = 1-20, 1e-3 e-/pix/day, 1 kg-yr
            'pattern_lowdc_3kgyr': 'scan_SrCd2Sb2_heavy_projection_3kgyear.json',     # as pattern_lowdc, 3 x livetime
            'pattern_lowdc_10kgyr': 'scan_SrCd2Sb2_heavy_projection_10kgyear.json',   # as pattern_lowdc, 10 x livetime
            'ne20_lowdc': 'scan_SrCd2Sb2_ne20_lowdc_1kgyear.json'}   # n_e = 1-20, pattern_lowdc dark current + 1 dru (window-gain estimate)
# pattern_lowdc_ne10 was removed: in pattern mode the analysis space is the pattern codes (<= 4-5 e-), roi_bins has no effect.             # n_e = 1-20, 1e-3 e-/pix/day, 1 kg-yr


MANIFEST = 'manifest.json'


def _spec_hash(model_tag, E, R, gap_eV, note):
    import hashlib
    h = hashlib.sha1(f'{model_tag}|{gap_eV!r}|{note}'.encode())
    h.update(np.ascontiguousarray(E, float).tobytes())
    h.update(np.ascontiguousarray(R, float).tobytes())
    return h.hexdigest()


def write_rate_grid(spec_fn, material, model_tag, masses_MeV, couplings, out_dir, coupling_ref=1.0, scale=lambda g: g,
                    gap_eV=1.12, sfmt='.3e', note='', couplings_by_mass=None, spectra=None):
    """spec_fn(m_MeV) -> (E [eV], dR/dE at coupling_ref). The file at coupling g holds dR/dE * scale(g)/scale(coupling_ref).

    couplings_by_mass: {m: couplings} to write a different coupling set per mass (adaptive windows; default: `couplings` for all).
    spectra: {m: (E, R)} already computed (spec_fn is then not called for those masses).
    Cache: out_dir/manifest.json records, per mass, a hash of the spectrum (and model tag, gap, note) and the couplings on disk.
    A file is written only if its mass's hash changed or the coupling is not on disk yet; when the hash changes, that mass's old
    files are deleted first, so no stale file can be read."""
    os.makedirs(out_dir, exist_ok=True)
    mf = os.path.join(out_dir, MANIFEST)
    man = json.load(open(mf)) if os.path.exists(mf) else {}
    info = {}
    n_written = 0
    for m in masses_MeV:
        key = f'{m:.6f}'
        E, R = spectra[m] if spectra and m in spectra else spec_fn(m)
        info[key] = dict(n_E=int(len(E)), R_tot_ref=float(np.trapezoid(R, E)) if len(E) > 1 else 0.0)
        hsh = _spec_hash(model_tag, E, R, gap_eV, note)
        ent = man.get(key)
        fname = lambda g: os.path.join(out_dir, TEMPLATE.format(material=material, mediator=model_tag, mchi_MeV=key,
                                                                sigma_e_cm2=format(g, sfmt)))
        if ent and ent.get('hash') != hsh:
            for gs_ in ent.get('couplings', []):
                if os.path.exists(fname(float(gs_))):
                    os.remove(fname(float(gs_)))
            ent = None
        have = set(ent['couplings']) if ent else set()
        Ef = np.concatenate([[0.0, max(gap_eV - 1e-6, 0.0)], E]) if len(E) else np.array([0.0, 1.0])
        want = (couplings_by_mass or {}).get(m, couplings)
        for g in want:
            gstr = format(g, sfmt)
            if gstr in have and os.path.exists(fname(g)):
                continue
            fac = scale(g) / scale(coupling_ref)
            Rf = np.concatenate([[0.0, 0.0], R * fac]) if len(E) else np.zeros(2)
            with open(fname(g), 'w') as fh:
                fh.write(f'# Differential Rates (research/ldm_models: {model_tag}; {note})\n')
                fh.write(f'# mX (MeV) = {m}, coupling = {g:{sfmt}}\n# Output units: dR/dE in events / kg / year / eV\nE,dRdE\n')
                fh.write(''.join(f'{e:.8g},{r:.10g}\n' for e, r in zip(Ef, Rf)))
            have.add(gstr)
            n_written += 1
        man[key] = dict(hash=hsh, couplings=sorted(have, key=float))
    tmp = mf + '.tmp'
    json.dump(man, open(tmp, 'w'))
    os.replace(tmp, mf)
    info['_files_written'] = n_written
    return info


def clear_rate_grid(out_dir):
    """Delete every rate file and the manifest in out_dir (rate files are scratch once the limits and ROOT files are written;
    any re-run recomputes the spectra anyway). Returns the number of files removed."""
    if not os.path.isdir(out_dir):
        return 0
    n = 0
    for f in os.listdir(out_dir):
        if _RATE_RE.match(f) or f == MANIFEST:
            os.remove(os.path.join(out_dir, f))
            n += 1
    return n


def prune_rate_grid(out_dir):
    """Delete rate files in out_dir that the manifest does not list (e.g. the full 133-coupling grids written before the adaptive
    windows). Returns the number of files removed. Only files matching the rate-file pattern are touched."""
    mf = os.path.join(out_dir, MANIFEST)
    if not os.path.exists(mf):
        return 0
    man = json.load(open(mf))
    keep = set()
    for key, ent in man.items():
        for g in ent.get('couplings', []):
            keep.add((key, g))
    n = 0
    for f in os.listdir(out_dir):
        mt = _RATE_RE.match(f)
        if mt and (mt.group('m'), mt.group('g')) not in keep:
            os.remove(os.path.join(out_dir, f))
            n += 1
    return n


# ------------------------------------------------------------------------------------------------------------------------------
# Adaptive coupling windows (audit/RATE_CODE_AUDIT.md, Sec. 4).
# Why: CCDarkSens reads one file per (mass, coupling); the full grid (133 couplings over 22 decades) wrote 4123 files per
# configuration, almost all far from the limit. The rate is linear in the coupling, so a hard lower bound on the 90 % CL limit
# follows from the total rate: no analysis can exclude a coupling that gives fewer than S_MIN = 0.82 detected events (the Asimov
# threshold; the classical one is 2.30) at efficiency <= 1 in EXPO_MAX kg-yr. Each mass gets the grid points from a factor
# LO_MARGIN below that bound up SPAN_DEC decades (room for analysis windows that see a small fraction of the spectrum). CCDarkSens
# scans a rectangular grid, so masses are grouped (consecutive in mass) while the union of their windows stays within
# MAX_GROUP_DEC decades, one scan per group. A mass whose limit lands within EDGE_DEC of its window top (or has none) is rescanned
# with the window extended to the top of the full grid. Couplings are always points of the configuration's own grid, so limits
# are identical to the full-grid scan wherever the window contains the crossing (validated in audit/window_validation.py).
# ------------------------------------------------------------------------------------------------------------------------------
S_MIN, EXPO_MAX, LO_MARGIN, SPAN_DEC, MAX_GROUP_DEC, EDGE_DEC = 0.82, 100.0, 3.0, 7.0, 9.0, 1.5
# EDGE_DEC = 1.5: the classical recalibration (classical_limits) fits q(sigma) up to q = 60, i.e. ~1.2 decades above the Asimov limit;
# with 0.5 a mass near its window top lost those points (vec_abs 30 eV: classical limit off by 7 %).


def window_plan(R_tot, gs, expo_max=EXPO_MAX, span_dec=SPAN_DEC, max_group_dec=MAX_GROUP_DEC, lo_margin=LO_MARGIN):
    """R_tot[i]: total rate [events/kg/yr] at coupling 1 for mass i; gs: the full coupling grid (ascending).
    Returns (windows, groups): windows[i] = (i0, i1) slice of gs or None (no rate); groups = [dict(idx=[mass indices], i0, i1)]."""
    gs = np.asarray(gs, float)
    lg = np.log10(gs)
    wins = []
    for r in R_tot:
        if not (r and r > 0 and np.isfinite(r)):
            wins.append(None)
            continue
        lo = np.log10(S_MIN / (r * expo_max) / lo_margin)
        i0 = int(max(np.searchsorted(lg, lo, side='right') - 1, 0))
        i1 = int(min(np.searchsorted(lg, lo + span_dec, side='left') + 1, len(gs)))
        wins.append((i0, i1) if i1 - i0 >= 2 else (max(len(gs) - 2, 0), len(gs)))
    step = (lg[-1] - lg[0]) / max(len(gs) - 1, 1)
    max_pts = int(round(max_group_dec / step)) + 1
    groups, cur = [], None
    for i, w in enumerate(wins):
        if w is None:
            continue
        if cur and max(cur['i1'], w[1]) - min(cur['i0'], w[0]) <= max_pts:
            cur['idx'].append(i)
            cur['i0'], cur['i1'] = min(cur['i0'], w[0]), max(cur['i1'], w[1])
        else:
            cur = dict(idx=[i], i0=w[0], i1=w[1])
            groups.append(cur)
    return wins, groups


def scan_windowed(card, label, model_tag, masses_MeV, gs, spectra, rates_dir, workdir, analysis='pattern_lowdc', variant=None,
                  sfmt='.3e', note='', mass_label=1.0, Emax_eV=50.0):
    """Adaptive-window version of write_rate_grid + scan. masses_MeV: CCDarkSens mass labels; spectra: {label: (E, R)} at coupling 1.
    Returns dict(mchi_MeV, UL (None where no limit), root_files, mass_root {label: root file}, groups, files_written)."""
    gs = np.asarray(gs, float)
    masses = [float(m) for m in masses_MeV]
    R_tot = [float(np.trapezoid(spectra[m][1], spectra[m][0])) if len(spectra[m][0]) > 1 else 0.0 for m in masses]
    wins, groups = window_plan(R_tot, gs)
    ul = {m: None for m in masses}
    mass_root, roots, written = {}, [], 0

    def run(idx, i0, i1, tag):
        nonlocal written
        ms = [masses[i] for i in idx]
        g_sub = gs[i0:i1]
        info = write_rate_grid(None, 'Si', model_tag, ms, g_sub, rates_dir, sfmt=sfmt, note=note, spectra=spectra)
        written += info['_files_written']
        out = scan(card, f'{label}_{tag}', model_tag, ms, g_sub, rates_dir, os.path.join(workdir, tag), analysis=analysis,
                   variant=variant, sfmt=sfmt, Emax_eV=Emax_eV)
        roots.append(out['root_file'])
        res = {}
        for m_, u in zip(out['mchi_MeV'], out['UL']):
            mm = min(ms, key=lambda x: abs(np.log(x / m_)))
            res[mm] = u if u < 0.9 * g_sub[-1] else None
        return res, out['root_file'], g_sub

    redo = []
    for k, g in enumerate(groups):
        res, rf, g_sub = run(g['idx'], g['i0'], g['i1'], f'g{k}')
        for mm, u in res.items():
            ul[mm] = u
            mass_root[mm] = rf
            i = masses.index(mm)
            if (u is None or np.log10(g_sub[-1] / u) < EDGE_DEC) and g['i1'] < len(gs):
                redo.append(i)
    if redo:                                   # extend to the top of the full grid
        i0 = min(wins[i][0] for i in redo)
        res, rf, g_sub = run(redo, i0, len(gs), 'edge')
        for mm, u in res.items():
            ul[mm] = u
            mass_root[mm] = rf
    return dict(mchi_MeV=masses, UL=[ul[m] for m in masses], root_files=roots, mass_root=mass_root,
                groups=[dict(masses=[masses[i] for i in g['idx']], couplings=[float(gs[g['i0']]), float(gs[g['i1'] - 1])],
                             n=g['i1'] - g['i0']) for g in groups], edge_rescanned=[masses[i] for i in redo], files_written=written)


def scan(card, label, model_tag, masses_MeV, couplings, rates_dir, workdir, analysis='pattern_lowdc', variant=None, sfmt='.3e',
         Emax_eV=50.0, ccd=None, rootpy=None, run_extra=None):
    """C++ profile-likelihood scan over (m, coupling) on the rate grid in rates_dir -> coupling_UL(m) (90% CL).
    run_extra: keys merged into the scan's "run" block (e.g. q_target_lookup_path, or mode=threshold_toys; see scan_toys)."""
    CCD_ = dmt_expand(ccd or CCD)
    ROOTPY_ = dmt_expand(rootpy or ROOTPY)
    exe = os.path.join(CCD_, 'build', 'ccdarksens_scan_generic')
    os.makedirs(workdir, exist_ok=True)
    s = json.load(open(os.path.join(CFG, ANALYSES.get(analysis, analysis))))
    s['material_card'] = os.path.abspath(card)
    if variant:
        s['ionization_variant'] = variant
    s['model'].update(type='millicharge', mediator=model_tag, rates_dir=os.path.abspath(rates_dir), filename_template=TEMPLATE,
                      Emin_eV=0.0, Emax_eV=Emax_eV, nbins=int(round(Emax_eV / DE_EV)),
                      grid={'mchi_MeV': {'values': [round(float(m), 6) for m in masses_MeV]},
                            'sigma_e_cm2': {'values': [float(format(g, sfmt)) for g in couplings]},
                            'format': {'mchi': '.6f', 'sigma': sfmt}})
    s['backgrounds'].setdefault('flat_background', {})['Emin_eV'] = 0.0
    s['run'].update(label=f'ldm_{label}', outdir=os.path.join(workdir, 'out'))
    if run_extra:
        s['run'].update(run_extra)
    threshold_mode = s['run'].get('mode') == 'threshold_toys'
    s, _ = resolve(s, CFG, CCD_)
    for blk, key in (('response', 'efficiency_mc'), ('backgrounds', None)):
        d = s[blk][key] if key else s[blk]
        for k in ('efficiency_csv', 'background_efficiency_csv'):
            if k in d and not os.path.isabs(d[k]):
                cand = os.path.join(CCD_, 'data', os.path.basename(d[k]))
                if os.path.exists(cand):
                    d[k] = cand
    ci = s['response'].get('charge_ionization', {})
    if ci.get('table_csv') and ci.get('band_gap_eV'):
        ci['table_csv'] = threshold_table(ci['table_csv'], os.path.join(workdir, 'ionization_threshold.csv'), float(ci['band_gap_eV']))
    sp = os.path.join(workdir, 'scan.json')
    json.dump(s, open(sp, 'w'), indent=1)
    r = subprocess.run([exe, sp], cwd=os.path.join(CCD_, 'build'), capture_output=True, text=True)
    open(os.path.join(workdir, 'scan.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f'{label}: scan failed (rc {r.returncode}); see {workdir}/scan.log')
    if threshold_mode:
        return os.path.join(s['run']['outdir'], 'qtarget_threshold.root')
    roots = [os.path.join(dp, f) for dp, _, fs in os.walk(os.path.join(workdir, 'out')) for f in fs if f.endswith('.root')]
    code = ("import ROOT, json, sys\nf = ROOT.TFile.Open(sys.argv[1]); g = f.Get('upper_limit_sigma_e_mchi_graph')\n"
            "print(json.dumps({'mchi_MeV': [g.GetPointX(i) for i in range(g.GetN())], 'UL': [g.GetPointY(i) for i in range(g.GetN())]}))")
    for rf in sorted(roots, key=os.path.getmtime, reverse=True):
        p = subprocess.run([ROOTPY_, '-c', code, rf], capture_output=True, text=True)
        if p.returncode == 0 and p.stdout.strip():
            out = json.loads(p.stdout.strip().splitlines()[-1])
            out['root_file'] = rf
            json.dump(out, open(os.path.join(workdir, 'result.json'), 'w'), indent=1)
            return out
    raise RuntimeError(f'{label}: no ROOT result in {workdir}/out')



# ------------------------------------------------------------------------------------------------------------------------------
# Classical (CLs) projected limits from the scan's Asimov q(sigma) table.
# Why: the scan compares the Asimov PLR with the asymptotic threshold z_0.9^2 = 1.64; with ~0 background that is S_det = 0.82
# detected events at 90% CL, against the classical 2.30 (audit P14, 2026-12-06). CCDarkSens's threshold_toys mode returns q = 0
# for every toy in this configuration (its 2D global fit never succeeds), so the calibration is done here instead, from the
# q(sigma) column the scan writes for every mass: fit an effective single counting bin, q(s) = f(eps s) - f(eps s_lo) with
# f(S) = 2[S - b ln(1 + S/b)] (Asimov data = background; the scan pins its minimum at the lowest grid coupling s_lo), which gives
# the detection efficiency eps and the effective background b; then the median expected classical (Neyman) limit with
# n_obs = b (continuous): Q(b+1, S+b) = 0.10, so S_UL -> 2.303 for b -> 0 and -> ~1.28 sqrt(b) for b >> 1 (CLs optional).
# coupling_UL = S_UL / eps.
# The single-bin reduction is exact for one background-free bin and approximate when several bins with different S/B matter.
# ------------------------------------------------------------------------------------------------------------------------------
def _q_table(root_file, rootpy=None):
    code = ("import ROOT, json, sys\nf = ROOT.TFile.Open(sys.argv[1]); h = f.Get('q_mchi_sigma')\n"
            "print(json.dumps({'m': [h.GetXaxis().GetBinCenter(i) for i in range(1, h.GetNbinsX() + 1)],"
            " 's': [h.GetYaxis().GetBinCenter(j) for j in range(1, h.GetNbinsY() + 1)],"
            " 'q': [[h.GetBinContent(i, j) for j in range(1, h.GetNbinsY() + 1)] for i in range(1, h.GetNbinsX() + 1)],"
            " 'm_grid': [f.Get('upper_limit_sigma_e_mchi_graph').GetPointX(i) for i in range(h.GetNbinsX())],"
            " 'ul': [f.Get('upper_limit_sigma_e_mchi_graph').GetPointY(i) for i in range(h.GetNbinsX())]}))")
    p = subprocess.run([dmt_expand(rootpy or ROOTPY), '-c', code, root_file], capture_output=True, text=True)
    if p.returncode or not p.stdout.strip():
        raise RuntimeError(f'cannot read q_mchi_sigma from {root_file}: {p.stderr[-400:]}')
    return json.loads(p.stdout.strip().splitlines()[-1])


def _f_asimov(S, b):
    S = np.asarray(S, float)
    return 2 * S if b <= 1e-9 else 2 * (S - b * np.log1p(S / b))


def cls_upper_limit(b, cl=0.90, method='clsb'):
    """Median expected upper limit on the detected signal for background b (n_obs = b, continuous Poisson CDF).
    method='clsb': classical Neyman, P(n <= b | S + b) = 1 - cl (2.303 at b = 0, -> 1.28 sqrt(b) at large b, i.e. the asymptotic
    limit where the asymptotics are valid); 'cls': CLs = P(n <= b | S + b)/P(n <= b | b) (LHC convention, more conservative)."""
    from scipy.optimize import brentq
    from scipy.special import gammaincc
    x = b + 1.0
    den = gammaincc(x, b) if (b > 0 and method == 'cls') else 1.0
    return brentq(lambda S: gammaincc(x, S + b) / den - (1 - cl), 1e-6, 50 + 20 * np.sqrt(b + 1) + b)


def classical_limits(root_file, masses_MeV=None, q_fit_max=60.0, rootpy=None, method='clsb'):
    """Per mass: dict(mchi_MeV, UL (CLs), UL_asym_check, eps, b) from the scan's q(sigma) table (see the block comment)."""
    from scipy.optimize import least_squares
    from scipy.stats import norm
    t = _q_table(root_file, rootpy)
    s = np.array(t['s'])
    out = dict(mchi_MeV=[], UL=[], eps=[], b=[], S_UL=[], UL_asym_check=[], flag=[])
    zq = norm.ppf(0.9) ** 2
    for m, q in zip(t['m_grid'], t['q']):          # histogram bin centres are geometric midpoints, not the grid masses
        q = np.array(q)
        sel = (q > 0.02) & (q < q_fit_max)
        # f_asimov has log-slope in [1, 2]; a steeper step means the signal spectrum changed regime on the grid (e.g. a new
        # charge bin opens at threshold masses): fit only the smooth part below the first such step
        idx = np.flatnonzero(sel)
        if idx.size > 1:
            sl = np.diff(np.log(q[idx])) / np.diff(np.log(s[idx]))
            bad = np.flatnonzero(sl > 2.2)
            if bad.size:
                s_step = s[idx[bad[0] + 1]]
                sel[idx[bad[0] + 1]:] = False
        ul = e = bb = S_ul = ua = None
        flag = 'ok'
        s_step = None
        if sel.sum() >= 3:
            def res(p):
                eps, b = np.exp(p)
                return _f_asimov(eps * s[sel], b) - _f_asimov(eps * s[0], b) - q[sel]
            j = np.argmax(q > zq) if (q > zq).any() else np.argmax(q)
            p0 = [np.log(max(zq / 2 / max(s[j] - s[0], 1e-300), 1e-300)), np.log(1e-3)]
            best = None
            for lb0 in (-8.0, -3.0, 0.0, 3.0, 6.0):
                r = least_squares(res, [p0[0], lb0], bounds=([-700, -14], [700, 14]))
                if best is None or r.cost < best.cost:
                    best = r
            e, bb = map(float, np.exp(best.x))
            S_ul = cls_upper_limit(bb, method=method)
            ul = S_ul / e + s[0]                                  # grid offset: the scan measures q from s_lo
            # consistency: the fitted model must give back the scan's own asymptotic crossing
            ss = np.geomspace(s[0], s[-1], 4000)
            qq = _f_asimov(e * ss, bb) - _f_asimov(e * s[0], bb)
            ua = float(ss[np.argmax(qq >= zq)]) if (qq >= zq).any() else None
            # report UL = scan_UL x (classical / asymptotic from the same fitted model): cancels the ~6 % offset between the
            # model's asymptotic crossing and the scan's interpolated one
            if ua:
                ul = t['ul'][len(out['UL'])] * (ul / ua)
                if not 0.85 < ua / t['ul'][len(out['UL'])] < 1.15:
                    flag = 'poor_fit'
            if s_step is not None and ul > s_step:
                flag = 'step'   # the limit lies beyond a regime change of the grid: extrapolated, not trusted
            if ul > 0.9 * s[-1]:
                ul, flag = None, 'off_grid'
        else:
            flag = 'no_fit'
        for k, v in (('mchi_MeV', m), ('UL', ul), ('eps', e), ('b', bb), ('S_UL', S_ul), ('UL_asym_check', ua), ('flag', flag)):
            out[k].append(v)
    return out


def scan_toys(card, label, model_tag, masses_MeV, couplings, rates_dir, workdir, n_toys=2000, iterations=2, seed=23456, **kw):
    """Toy-calibrated (Neyman-like) projected limit with CCDarkSens's own machinery, CCDarkSens unchanged.

    The default scan compares the Asimov profile-likelihood ratio with the asymptotic threshold z_0.9^2 = 1.64 (Wilks), which is
    wrong for a Poisson count with ~0 background (the asymptotic limit is ~1 signal event instead of the classical 2.30). Here:
      0. asymptotic scan -> sigma_0(m);
      1. run.mode = threshold_toys: Poisson toys of signal(sigma_i) + background at every mass, one-sided q, its 90th percentile
         c(m) (the Neyman critical value of the PLR at sigma_i);
      2. rescan with run.q_target_lookup_path = c(m) -> sigma_{i+1}(m); repeat 1-2 `iterations` times (c depends on sigma).
    Returns the last scan's result dict plus 'UL_asymptotic' and 'q_target' (per mass)."""
    res0 = scan(card, f'{label}_asym', model_tag, masses_MeV, couplings, rates_dir, os.path.join(workdir, 'it0'), **kw)
    graph, res, qt = res0['root_file'], res0, None
    for it in range(1, iterations + 1):
        qroot = scan(card, f'{label}_thr{it}', model_tag, masses_MeV, couplings, rates_dir, os.path.join(workdir, f'thr{it}'),
                     run_extra={'mode': 'threshold_toys', 'threshold_toys': {
                         'sigma_threshold_graph_path': graph, 'n_threshold_toys': int(n_toys), 'percentile': 0.90,
                         'rng_seed': int(seed) + it, 'one_sided': True}}, **kw)
        res = scan(card, f'{label}_toy{it}', model_tag, masses_MeV, couplings, rates_dir, os.path.join(workdir, f'it{it}'),
                   run_extra={'q_target_lookup_path': qroot}, **kw)
        graph = res['root_file']
        code = ("import ROOT, json, sys\nf = ROOT.TFile.Open(sys.argv[1]); g = f.Get('q_target_per_mass')\n"
                "print(json.dumps([g.GetPointY(i) for i in range(g.GetN())]))")
        p = subprocess.run([dmt_expand(kw.get('rootpy') or ROOTPY), '-c', code, qroot], capture_output=True, text=True)
        qt = json.loads(p.stdout.strip().splitlines()[-1]) if p.returncode == 0 and p.stdout.strip() else None
    out = dict(res, UL_asymptotic=res0['UL'], q_target=qt, n_toys=int(n_toys), iterations=int(iterations))
    json.dump(out, open(os.path.join(workdir, 'result_toys.json'), 'w'), indent=1)
    return out
