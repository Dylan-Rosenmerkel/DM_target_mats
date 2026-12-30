"""Final-state onset for the impulse-approximation (IA) large-q tail, calibrated on QCDark2 (Si, Ge, GaAs), 2026-12-06.

Problem: dmtargets.large_q counts free-electron final states from each binding energy E_b up, so every shell switches on as a step.
For the valence shell (aligned at the gap) the IA loss function at q > 5 A^-1 is flat in omega from the gap; QCDark2 (all-electron
RPA with real conduction bands; Dreyer et al., arXiv:2603.12326, CC0) rises from zero like the joint density of states. At
omega - E_gap < 3 eV the step is 10-650x too large. This dominates the near-gap Migdal weight (12x at 1.5 eV in Si,
research/ldm_models/audit/validation_qcdark2.py) and the 1 e- DM-e bin of any material that relies on the tail (dmchain default:
large_q.enabled = True, i.e. every new candidate without a QCDark2 table).
Fix (prototype, opt-in): multiply each shell by g(x) = x^n / (x^n + Delta^n), x = omega - E_b (dmtargets.large_q.onset_factor).
Calibration: (Delta, n) minimising the squared log ratio IA*g / QCDark2 of 0.5 eV window integrals for x in (0, 10] eV,
q = 5.5-20 A^-1, jointly over Si, Ge, GaAs (each material's own QCDark2 onset as E_gap); per-material fits show the spread.
Validation (Si): the production Si package (GPAW DarkELF recipe, DFT up to 4.975 A^-1) re-extended with the calibrated onset vs QCDark2:
Migdal weight Int dk k^3 Z_ion^2 W at omega = 1.5-12 eV, and DM-e rates per charge bin (heavy and light mediator, 1 MeV - 1 GeV).
Input: QCDark2 composite tables in research/ldm_models/data/ext ({Si,Ge,GaAs}_comp.h5, scripts/fetch_ext_data.sh).
Output: data/benchmarks/large_q_onset_calibration.json
Run: python src/analysis/large_q_onset_calibration.py
"""
import json, os, sys, tempfile
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
RM = os.path.join(ROOT, 'research', 'ldm_models')
sys.path[:0] = [os.path.join(ROOT, 'src'), RM, os.path.join(RM, 'audit')]
from dmtargets.material_response import from_qcdark2, MaterialResponse   # noqa: E402
from dmtargets.large_q import ia_loss, onset_factor, extend_large_q    # noqa: E402

EXT = os.path.join(RM, 'data', 'ext')
CELLS = {'Si': ['Si', 'Si'], 'Ge': ['Ge', 'Ge'], 'GaAs': ['Ga', 'As']}
QS = (5.5, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0)
WIN = 0.5
XMAX = 10.0
SI_BASE = os.environ.get('LDM_SI_BASE', os.path.join(os.path.dirname(ROOT), 'DM_target_mats', 'data', 'dmchain', 'Si', 'darkelf_recipe',
                                                     'Si_darkelf_recipe.mrp.h5'))


def prepare(mat):
    r = from_qcdark2(os.path.join(EXT, f'{mat}_comp.h5'), mat)
    on = (r.elf > 1e-6 * r.elf.max()).any(axis=0)
    gap = float(r.omega_eV[np.argmax(on)])
    w = r.omega_eV
    rows = []
    for qq in QS:
        if qq > r.q_invA[-1]:
            continue
        i = int(np.argmin(abs(r.q_invA - qq)))
        Wia = ia_loss([r.q_invA[i]], w, CELLS[mat], r.cell_volume_A3, gap, binding_eV='measured')[0]   # step (onset None)
        rows.append(dict(q=float(r.q_invA[i]), Wia=Wia, Wqc=r.elf[i]))
    return dict(gap=gap, w=w, rows=rows)


def windows(gap):
    lo = gap + np.arange(0.0, XMAX, WIN)
    return list(zip(lo, lo + WIN))


def log_ratios(P, onset):
    """log(IA*g / QCDark2) per (q, window), g(omega - E_gap). Inside the fit window (E_gap + 10 eV) only the valence shell contributes
    (next shells: Ga 4s at E_gap + 10.1 eV, Si 3s + 11.8, Ge 4s + 12.6), so this equals g per shell as in extend_large_q(onset=...)."""
    out = []
    g = onset_factor(P['w'] - P['gap'], onset)
    for r in P['rows']:
        for a, b in windows(P['gap']):
            s = (P['w'] > a) & (P['w'] <= b)
            num = np.trapezoid((r['Wia'] * g)[s], P['w'][s]) if s.sum() > 1 else 0
            den = np.trapezoid(r['Wqc'][s], P['w'][s]) if s.sum() > 1 else 0
            if num > 0 and den > 0:
                out.append(np.log(num / den))
    return np.array(out)


def fit(Ps):
    best = None
    for d in np.geomspace(0.3, 30, 81):
        for n in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0):
            L = np.concatenate([log_ratios(P, (d, n)) for P in Ps])
            c = float(np.mean(L ** 2))
            if best is None or c < best[0]:
                best = (c, float(d), n)
    return best


def summary_table(P, onset):
    """median ratio IA/QCDark2 over q per window group, step vs onset."""
    groups = ((0, 1), (1, 2), (2, 3), (3, 5), (5, 10))
    out = {}
    for lab, ons in (('step', None), ('onset', onset)):
        g = onset_factor(P['w'] - P['gap'], ons)
        row = {}
        for a, b in groups:
            s = (P['w'] > P['gap'] + a) & (P['w'] <= P['gap'] + b)
            rr = [np.trapezoid((r['Wia'] * g)[s], P['w'][s]) / np.trapezoid(r['Wqc'][s], P['w'][s]) for r in P['rows']
                  if np.trapezoid(r['Wqc'][s], P['w'][s]) > 0]
            row[f'{a}-{b}eV'] = dict(median=float(np.median(rr)), min=float(np.min(rr)), max=float(np.max(rr)))
        out[lab] = row
    return out


def si_validation(onset):
    """Production Si package re-extended with and without the onset vs QCDark2: Migdal weight and DM-e charge-bin rates."""
    from ldm import core, migdal_phonon as MP
    from ldm.core import HBARC_EV_A
    import validation_recasts as V
    base = MaterialResponse.load(SI_BASE)
    tmp = tempfile.mkdtemp()
    resp = {}
    for lab, ons in (('step', None), ('onset', onset)):
        p = os.path.join(tmp, f'Si_{lab}.mrp.h5')
        extend_large_q(base, q_max_invA=50.0, binding_eV='measured', onset=ons).save(p)
        resp[lab] = core.load_response(p)
    qc = core.qcdark2_response()
    kk = np.geomspace(1e3, 9e4, 600)
    Z2 = MP.zion_fn('slater')(kk) ** 2
    mw = []
    for om in (1.5, 2.0, 3.0, 4.0, 5.0, 8.0, 12.0):
        wq = np.trapezoid(kk ** 3 * Z2 * qc['table'](kk, np.full_like(kk, om)), np.log(kk))
        row = dict(omega=om)
        for lab in resp:
            row[lab] = float(np.trapezoid(kk ** 3 * Z2 * resp[lab]['table'](kk, np.full_like(kk, om)), np.log(kk)) / wq)
        mw.append(row)
        print(f'Migdal weight / QCDark2 at {om:5.1f} eV: step {row["step"]:.2f}  onset {row["onset"]:.2f}', flush=True)
    dme = []
    for med, mlab in ((np.inf, 'heavy'), (0.0, 'light')):
        for m in (1.0, 2.0, 5.0, 10.0, 100.0, 1000.0):
            Eq, Rq = core.spectrum(qc, m * 1e6, m_med_eV=med)
            bq = V.bin_rates(Eq, Rq, V.rk_probs(Eq))
            row = dict(mediator=mlab, m_MeV=m)
            for lab in resp:
                E, R = core.spectrum(resp[lab], m * 1e6, m_med_eV=med)
                b = V.bin_rates(E, R, V.rk_probs(E))
                row[lab] = {f'{n}e': (float(b[n] / bq[n]) if bq[n] > 0 else None) for n in (1, 2, 3, 4)}
            dme.append(row)
            print(f'DM-e {mlab:5s} {m:6g} MeV ratio to QCDark2  step', {k: round(v, 2) if v else None for k, v in row['step'].items()},
                  ' onset', {k: round(v, 2) if v else None for k, v in row['onset'].items()}, flush=True)
    mig = []
    sf = MP.LatticeSF()
    for m in (1.0, 2.0, 5.0, 10.0, 100.0):
        Eq, Rq = MP.spectrum(qc, m * 1e6, 1.0, sf=sf)
        bq = V.bin_rates(Eq, Rq, V.rk_probs(Eq))
        row = dict(m_MeV=m)
        for lab in resp:
            E, R = MP.spectrum(resp[lab], m * 1e6, 1.0, sf=sf)
            b = V.bin_rates(E, R, V.rk_probs(E))
            row[lab] = {f'{n}e': (float(b[n] / bq[n]) if bq[n] > 0 else None) for n in (1, 2, 3)}
        mig.append(row)
        print(f'Migdal {m:6g} MeV ratio to QCDark2  step', {k: round(v, 2) if v else None for k, v in row['step'].items()},
              ' onset', {k: round(v, 2) if v else None for k, v in row['onset'].items()}, flush=True)
    return dict(migdal_weight=mw, dme_rates=dme, migdal_rates=mig)


if __name__ == '__main__':
    sys.argv = sys.argv[:1]
    Ps = {m: prepare(m) for m in CELLS}
    for m, P in Ps.items():
        print(f'{m}: QCDark2 onset {P["gap"]:.2f} eV, {len(P["rows"])} q values', flush=True)
    c, d, n = fit(list(Ps.values()))
    print(f'joint fit: Delta = {d:.2f} eV, n = {n}, rms log ratio {np.sqrt(c):.2f}', flush=True)
    res = dict(doc=__doc__.split('Output')[0].strip(), joint=dict(Delta_eV=d, n=n, rms_log=float(np.sqrt(c))), per_material={},
               q_invA=QS, x_max_eV=XMAX, window_eV=WIN)
    for m, P in Ps.items():
        cm, dm, nm = fit([P])
        res['per_material'][m] = dict(fit=dict(Delta_eV=dm, n=nm, rms_log=float(np.sqrt(cm))),
                                      rms_log_step=float(np.sqrt(np.mean(log_ratios(P, None) ** 2))),
                                      rms_log_joint=float(np.sqrt(np.mean(log_ratios(P, (d, n)) ** 2))),
                                      ratio_IA_over_QCDark2=summary_table(P, (d, n)))
        print(m, json.dumps(res['per_material'][m]['fit']), 'rms log: step %.2f joint %.2f' % (res['per_material'][m]['rms_log_step'],
              res['per_material'][m]['rms_log_joint']), flush=True)
        for lab, row in res['per_material'][m]['ratio_IA_over_QCDark2'].items():
            print('   ', lab, {k: round(v['median'], 2) for k, v in row.items()}, flush=True)
    res['si_validation'] = si_validation((d, n))
    out = os.path.join(ROOT, 'data', 'benchmarks', 'large_q_onset_calibration.json')
    json.dump(res, open(out, 'w'), indent=1)
    print('wrote', out)
