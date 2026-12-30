"""Bridge from any model in this package to CCDarkSens.

CCDarkSens separates physics from detector and statistics: a model only has to provide dR/dE tables (CSV, events/kg/yr/eV), one per
(mass, coupling) grid point. The C++ scan then applies the ionisation model P(n_e|E), the pattern response, dark current and the
profile likelihood. Every model here is linear in one coupling once its other parameters are fixed, so the spectrum is computed once
per mass at coupling 1 and written, rescaled, at every coupling of the grid.

No CCDarkSens source is changed: the stock model type "dm_electron" reads full spectra from `rates_dir` through `filename_template`,
whatever produced them; only the `model` block of a stock scan configuration is replaced. The coupling axis keeps the name
"sigma_e_cm2", but it holds whatever coupling the files were written in (sigma_n, f*sigma_e, kappa^2, g_aee^2, ...).

Typical use (see the notebooks):
    files = write_rate_grid(lambda m: spectrum(m), 'IDMexo10', masses_MeV, couplings, 'rates/idm_exo10')
    cfg = make_scan_config(CCDARKSENS_ROOT, 'IDMexo10', masses_MeV, couplings, 'rates/idm_exo10', 'out/idm_exo10')
    run_scan(cfg, 'scan.json', CCDARKSENS_ROOT)   # = cd $CCDARKSENS_ROOT/build && ./ccdarksens_scan_generic /abs/path/scan.json
    ul = read_limit('out/idm_exo10')              # needs PyROOT

Checked: with the stock example configuration this reproduces the report's projections exactly (iDM, delta = -10 eV, 1-100 MeV).
"""
import copy
import json
import os

import numpy as np

TEMPLATE = 'dRdE_{material}_{mediator}_m{mchi_MeV}_s{sigma_e_cm2}.csv'
STOCK_EXAMPLE = os.path.join('configs', 'examples', 'dm_electron_heavy_projection_1kgyear.json')
DE_EV = 0.01      # energy step of the rate files and of the scan histogram. CCDarkSens samples dR/dE at bin centres and treats a centre
                  # above the file's last energy as zero; with its default 0.09 eV bins, narrow lines (absorption, inelastic DM) and the
                  # spectra of the lightest masses would be lost.


def write_rate_grid(spec_fn, tag, masses_MeV, couplings, out_dir, material='Si', gap_eV=1.12, sfmt='.3e', mfmt='.6f'):
    """spec_fn(m_MeV) -> (E [eV], dR/dE [events/kg/yr/eV] at coupling 1). Writes one CSV per (m, coupling), dR/dE * coupling.
    Masses are written with six decimals in MeV (CCDarkSens's format), so masses below ~1 keV need a rescaled label (see notebook 05)."""
    os.makedirs(out_dir, exist_ok=True)
    n = 0
    for m in masses_MeV:
        E, R = spec_fn(m)
        E, R = np.asarray(E, float), np.asarray(R, float)
        Ef = np.concatenate([[0.0, max(gap_eV - 1e-6, 0.0)], E]) if len(E) else np.array([0.0, 1.0])
        for g in couplings:
            Rf = np.concatenate([[0.0, 0.0], R * g]) if len(E) else np.zeros(2)
            fn = os.path.join(out_dir, TEMPLATE.format(material=material, mediator=tag, mchi_MeV=format(m, mfmt),
                                                       sigma_e_cm2=format(g, sfmt)))
            with open(fn, 'w') as fh:
                fh.write(f'# Differential Rates ({tag})\n# mX (MeV) = {m}, coupling = {g:{sfmt}}\n'
                         '# Output units: dR/dE in events / kg / year / eV\nE,dRdE\n')
                for e, r in zip(Ef, Rf):
                    fh.write(f'{e:.8g},{r:.10g}\n')
            n += 1
    return n


def model_block(tag, masses_MeV, couplings, rates_dir, Emax_eV=50.0, sfmt='.3e', mfmt='.6f'):
    """The only block of the stock scan configuration that changes: stock model type dm_electron, pointed at our files."""
    return dict(type='dm_electron', material='Si', mediator=tag, rates_dir=os.path.abspath(rates_dir),
                filename_template=TEMPLATE, Emin_eV=0.0, Emax_eV=Emax_eV, nbins=int(round(Emax_eV / DE_EV)),
                grid={'mchi_MeV': {'values': [float(format(m, mfmt)) for m in masses_MeV]},
                      'sigma_e_cm2': {'values': [float(format(g, sfmt)) for g in couplings]},
                      'format': {'mchi': mfmt, 'sigma': sfmt}})


def make_scan_config(ccdarksens_root, tag, masses_MeV, couplings, rates_dir, outdir, example=STOCK_EXAMPLE, Emax_eV=50.0,
                     sfmt='.3e', mfmt='.6f', ionization='report'):
    """The stock 1 kg-yr Si projection (pattern analysis, 4.1e-4 e-/pixel/yr dark current, default Si ionisation) with its model block
    pointed at our rate files. Relative efficiency/background paths of the example are made absolute where CCDarkSens ships them.
    ionization: 'report' (default) = the p100K table with the exact single-pair step at Eg = 1.11 eV (threshold_table), Si density
    2.33 g/cm^3: the settings of every limit in the report; 'stock' = CCDarkSens's own p100K table, unmodified;
    or a path to any P(n|E) CSV."""
    s = copy.deepcopy(json.load(open(os.path.join(ccdarksens_root, example))))
    s['model'] = model_block(tag, masses_MeV, couplings, rates_dir, Emax_eV, sfmt, mfmt)
    s['backgrounds'].setdefault('flat_background', {})['Emin_eV'] = 0.0
    s['run'].update(label=f'ldm_{tag}', outdir=os.path.abspath(outdir))
    for blk in (s.get('response', {}).get('efficiency_mc', {}), s.get('backgrounds', {})):
        for k in ('efficiency_csv', 'background_efficiency_csv'):
            if isinstance(blk, dict) and k in blk and not os.path.isabs(blk[k]):
                for cand in (os.path.join(ccdarksens_root, 'build', blk[k]), os.path.join(ccdarksens_root, 'data', os.path.basename(blk[k]))):
                    if os.path.exists(cand):
                        blk[k] = cand
                        break
    if ionization == 'report':
        src = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'p100K_table.csv')
        os.makedirs(os.path.abspath(outdir), exist_ok=True)
        tab = threshold_table(src, os.path.join(os.path.abspath(outdir), 'ionization_threshold.csv'), 1.11)
        s['response']['charge_ionization'] = dict(table_csv=tab, band_gap_eV=1.11, eh_pair_eV=3.8)
        s['detector']['density_g_cm3'] = 2.33
    elif ionization == 'stock':     # the default table, as an absolute path (the scan runs in build/, where data/ does not resolve)
        s['response'].setdefault('charge_ionization', {})['table_csv'] = os.path.join(ccdarksens_root, 'data', 'p100K_table.csv')
    else:
        s['response']['charge_ionization'] = dict(table_csv=os.path.abspath(ionization), band_gap_eV=1.11, eh_pair_eV=3.8)
    return s


def threshold_table(src, dst, Eg=1.11):
    """Copy a P(n|E) table with the single-pair region made exact. Between Eg and 2 Eg exactly one pair is possible, so P(1|E) = 1 there.
    The shipped p100K table has nodes every 0.05 eV starting at 1.1 eV with P(1) = 1 from 1.2 eV; CCDarkSens interpolates linearly
    between nodes, which turns the onset into a ramp. Here: a node at Eg - 1e-4 with P = 0, a node at Eg with P(1) = 1, and P(1) = 1 on
    every node in [Eg, 2 Eg). Only the lightest masses (sub-MeV elastic scattering, deposits within ~0.1 eV of the gap) notice."""
    rows = [list(map(float, l.split(','))) for l in open(src) if l.strip() and not l.startswith('#')]
    k = max(len(r) for r in rows) - 1
    rows = [r + [0.0] * (k + 1 - len(r)) for r in rows]
    keep = [r for r in rows if r[0] < Eg - 1e-6 or r[0] >= Eg + 1e-6]
    at = [Eg, 1.0] + [0.0] * (k - 1)
    below = [Eg - 1e-4] + [0.0] * k
    out = sorted([r for r in keep if not (Eg - 1e-4 <= r[0] < Eg)] + [below, at], key=lambda r: r[0])
    out = [r if not (Eg <= r[0] < 2 * Eg) else [r[0], 1.0] + [0.0] * (k - 1) for r in out]
    with open(dst, 'w') as f:
        for r in out:
            f.write(','.join([f'{r[0]:.6f}'] + [f'{v:.6g}' for v in r[1:]]) + '\n')
    return dst


def run_scan(cfg, path, ccdarksens_root):
    """Write the configuration to `path` and run ccdarksens_scan_generic on it (from build/, as CCDarkSens expects). A grid of a few
    tens of masses and ~130 couplings takes seconds to a minute."""
    import subprocess
    json.dump(cfg, open(path, 'w'), indent=1)
    build = os.path.join(ccdarksens_root, 'build')
    r = subprocess.run([os.path.join(build, 'ccdarksens_scan_generic'), os.path.abspath(path)], cwd=build, capture_output=True, text=True)
    open(os.path.splitext(path)[0] + '.log', 'w').write(r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f'scan failed (rc {r.returncode}); see {os.path.splitext(path)[0]}.log')
    return cfg['run']['outdir']


def read_limit(outdir, graph='upper_limit_sigma_e_mchi_graph', rootpy=None):
    """90 % CL coupling limit per mass from the newest ROOT file of a scan. Uses PyROOT if this Python has it, otherwise the Python
    given by `rootpy` or $ROOTPY (any interpreter with PyROOT, e.g. the one CCDarkSens was built with)."""
    roots = [os.path.join(dp, f) for dp, _, fs in os.walk(outdir) for f in fs if f.endswith('.root')]
    if not roots:
        raise FileNotFoundError(f'no ROOT file under {outdir}')
    rf = max(roots, key=os.path.getmtime)
    code = ("import ROOT, json, sys\nf = ROOT.TFile.Open(sys.argv[1]); g = f.Get(sys.argv[2])\n"
            "print(json.dumps({'mchi_MeV': [g.GetPointX(i) for i in range(g.GetN())], 'UL': [g.GetPointY(i) for i in range(g.GetN())]}))")
    try:
        import ROOT  # noqa: F401
        exe = None
    except ImportError:
        exe = rootpy or os.environ.get('ROOTPY')
        if not exe:
            raise RuntimeError('PyROOT not importable here: set ROOTPY to a Python with PyROOT')
    if exe is None:
        ns = {}
        import io, contextlib, sys
        buf = io.StringIO()
        argv, sys.argv = sys.argv, ['x', rf, graph]
        try:
            with contextlib.redirect_stdout(buf):
                exec(code, ns)
        finally:
            sys.argv = argv
        out = buf.getvalue()
    else:
        import subprocess
        out = subprocess.run([exe, '-c', code, rf, graph], capture_output=True, text=True, check=True).stdout
    return json.loads(out.strip().splitlines()[-1])
