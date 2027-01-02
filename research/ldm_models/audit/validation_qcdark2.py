"""Finding F1 (near-gap, large-momentum Si loss function) against an independent all-electron calculation: QCDark2
(Dreyer, Essig, Fernandez-Serra, Hott & Singal, arXiv:2603.12326; github.com/meganhott/QCDark2, CC0), RPA with local-field
effects up to q_LFE and without them at larger q, Gaussian-basis DFT (PySCF), q = 0.01-25 alpha m_e, omega = 0-50 eV.
File: data/ext/Si_comp.h5 (scripts/fetch_ext_data.sh). Writes audit/validation_qcdark2.json.

Compared with this package's Si response (DarkELF recipe + dmtargets.large_q impulse-approximation tail):
  1. the loss function at large k and omega < 5 eV (where F1 lives) and the Migdal weight Int dk k^2 Z_ion^2 ELF(k, omega);
  2. phonon-aware Migdal spectra (Higgs portal, heavy mediator) at 1, 2, 5, 10, 100 MeV;
  3. DM-electron rates per charge bin (heavy and light mediator) and the DAMIC-M / SENSEI recasts.
Run: python research/ldm_models/audit/validation_qcdark2.py"""
import json, os, sys
import numpy as np
import h5py

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
sys.argv = sys.argv[:1]
from ldm import core, migdal_phonon as MP, higgs_portal as H   # noqa: E402
from ldm.core import response_from_arrays, HBARC_EV_A, ALPHA, ME   # noqa: E402
import validation_recasts as V   # noqa: E402

AME = ALPHA * ME                                           # 3.7289 keV


def qcdark2_response():
    r = core.qcdark2_response()
    import h5py
    with h5py.File(os.path.join(HERE, '..', 'data', 'ext', 'Si_comp.h5'), 'r') as f:
        E, q, eps = f['E'][()], f['q'][()], f['epsilon'][()]
    return r, E, q * AME, np.nan_to_num(np.imag(-1.0 / eps))


if __name__ == '__main__':
    out = {}
    ours = core.si_response()
    qc, E, k_eV, elf = qcdark2_response()
    print('QCDark2 gap used: %.2f eV' % qc['E_gap_eV'])
    # 1. large-k, low-omega loss function and the Migdal weight
    w = np.array([1.5, 2.0, 3.0, 4.0, 5.0, 8.0, 12.0])
    kk = np.geomspace(1e3, 9e4, 600)
    zion = MP.zion_fn('slater')
    rows = []
    for om in w:
        a = ours['table'](kk, np.full_like(kk, om))
        b = qc['table'](kk, np.full_like(kk, om))
        Z2 = zion(kk) ** 2
        wa = np.trapezoid(kk ** 3 * Z2 * a, np.log(kk))
        wb = np.trapezoid(kk ** 3 * Z2 * b, np.log(kk))
        hi = kk > 5 * HBARC_EV_A                            # k > 5 1/A: the impulse-approximation tail of the package
        fa = np.trapezoid((kk ** 3 * Z2 * a)[hi], np.log(kk[hi])) / wa if wa > 0 else 0
        fb = np.trapezoid((kk ** 3 * Z2 * b)[hi], np.log(kk[hi])) / wb if wb > 0 else 0
        rows.append(dict(omega=float(om), migdal_weight_ratio_ours_over_qcdark2=float(wa / wb) if wb > 0 else None,
                         frac_k_gt_5_ours=float(fa), frac_k_gt_5_qcdark2=float(fb)))
        print(f'omega={om:5.1f} eV: Migdal weight ours/QCDark2 = {wa / wb if wb > 0 else float("nan"):.2f};'
              f' fraction from k>5/A: ours {fa:.2f}, QCDark2 {fb:.2f}')
    out['migdal_weight'] = rows
    # 2. phonon-aware Migdal spectra
    sf = MP.LatticeSF()
    mig = []
    for m in (1.0, 2.0, 5.0, 10.0, 100.0):
        Eo, Ro = MP.spectrum(ours, m * 1e6, 1.0, sf=sf)
        Eq, Rq = MP.spectrum(qc, m * 1e6, 1.0, sf=sf)
        r = {}
        for ne in (1, 2, 3):
            P = V.rk_probs
            no = V.bin_rates(Eo, Ro, P(Eo))[ne] if len(Eo) else 0.0
            nq = V.bin_rates(Eq, Rq, P(Eq))[ne] if len(Eq) else 0.0
            r[f'{ne}e'] = float(no / nq) if nq > 0 else None
        mig.append(dict(m_MeV=m, ratio_ours_over_qcdark2=r))
        print(f'Migdal m={m:6g} MeV: rate ours/QCDark2 per charge bin', {k: (round(v, 2) if v else None) for k, v in r.items()})
    out['migdal_rates'] = mig
    # 3. DM-electron rates and recasts
    dme = []
    for med, lab in ((np.inf, 'heavy'), (0.0, 'light')):
        for m in (1.0, 2.0, 5.0, 10.0, 100.0, 1000.0):
            Eo, Ro = core.spectrum(ours, m * 1e6, m_med_eV=med)
            Eq, Rq = core.spectrum(qc, m * 1e6, m_med_eV=med)
            r = {}
            for ne in (1, 2, 3, 4):
                no = V.bin_rates(Eo, Ro, V.rk_probs(Eo))[ne] if len(Eo) else 0.0
                nq = V.bin_rates(Eq, Rq, V.rk_probs(Eq))[ne] if len(Eq) else 0.0
                r[f'{ne}e'] = float(no / nq) if nq > 0 else None
            dme.append(dict(mediator=lab, m_MeV=m, ratio_ours_over_qcdark2=r))
            print(f'DM-e {lab:5s} m={m:6g} MeV: ours/QCDark2', {k: (round(v, 2) if v else None) for k, v in r.items()})
    out['dme_rates'] = dme
    rec = {}
    V.resp = qc
    for key, fn, curve in (('damicm_heavy', lambda m: V.damicm_dme(m, np.inf), 'heavy_mediator/DAMIC-M_2025_QEDark_DMe_heavymediator.txt'),
                           ('damicm_light', lambda m: V.damicm_dme(m, 0.0), 'light_mediator/DAMIC-M_2025_QEDark_DMe_ulightmediator.txt'),
                           ('sensei_heavy', lambda m: V.sensei_sigma(m, np.inf), 'heavy_mediator/SENSEI.csv'),
                           ('sensei_light', lambda m: V.sensei_sigma(m, 0.0), 'light_mediator/SENSEI.csv'),
                           ('damicm_migdal', lambda m: V.damicm_dme(m, np.inf) and V.damicm_limit(
                               V.bin_rates(*MP.spectrum(qc, m * 1e6, 1.0, sf=sf, halo=V.DAMICM_HALO),
                                           V.rk_probs(MP.spectrum(qc, m * 1e6, 1.0, sf=sf, halo=V.DAMICM_HALO)[0]))),
                            'Migdal_heavy/DAMIC-M_2025_DMn-Migdal_heavymediator.txt')):
        masses = [2.0, 5.0, 10.0, 30.0] if 'migdal' in key else [2.0, 5.0, 10.0, 30.0, 100.0]
        rec[key] = V.compare(f'QCDark2 response: {key}', masses, fn, V.load_prev(curve), '')
    out['recasts_with_qcdark2'] = rec
    json.dump(out, open(os.path.join(HERE, 'validation_qcdark2.json'), 'w'), indent=1)
