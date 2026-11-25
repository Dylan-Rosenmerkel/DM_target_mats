"""Transport cards for every target: what a CCD-like sensor made of each material would need (dmtargets.transport).

Values marked ASSUMED are order-of-magnitude literature/typical numbers, not measurements of these crystals; the conclusions are
driven by the band gap (dark current) and the net carrier density (depletion), which span many orders of magnitude, so they are
robust to factor-of-several errors in the others. Output: data/transport/cards.json and a printed table.
Run: python src/analysis/transport_cards.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from dmtargets.transport import TransportCard, SI_DAMICM   # noqa: E402

DC_TARGET = 1e-3          # e-/pix/day (the ne20_dc1e3 analysis)
cards = [
    SI_DAMICM,
    TransportCard('GaAs', eps_r=12.9, Eg_eV=1.50, N_net_cm3=1e13, mu_cm2Vs=400, tau_s=1e-8, tau_gen_s=1e-8, m_dos_e=0.067, m_dos_h=0.48,
                  note='ASSUMED: best detector-grade epi/SI material N ~1e13 (compensated), hole mu 400, tau ~10 ns (GaAs X-ray detectors)'),
    TransportCard('SrCd2Sb2', eps_r=15.0, Eg_eV=0.63, N_net_cm3=1e17, mu_cm2Vs=100, tau_s=1e-9, tau_gen_s=1e-9, m_dos_e=0.3, m_dos_h=0.6,
                  note='ASSUMED: Zintl antimonides grow p-type ~1e17-1e19 (native defects); eps_r and masses estimated'),
    TransportCard('SrCd2As2', eps_r=13.0, Eg_eV=0.99, N_net_cm3=1e17, mu_cm2Vs=100, tau_s=1e-9, tau_gen_s=1e-9, m_dos_e=0.3, m_dos_h=0.6,
                  note='ASSUMED as SrCd2Sb2'),
    TransportCard('SrSn2Sb2', eps_r=12.7, Eg_eV=0.032, N_net_cm3=1e19, mu_cm2Vs=500, tau_s=1e-10, tau_gen_s=1e-10, m_dos_e=0.05, m_dos_h=0.1,
                  note='eps_r = DFT kappa_bg; ASSUMED p ~1e19 (Sn vacancies, as SrSn2As2)'),
    TransportCard('SrSn2As2', eps_r=15.0, Eg_eV=0.047, N_net_cm3=1e19, mu_cm2Vs=500, tau_s=1e-10, tau_gen_s=1e-10, m_dos_e=0.05, m_dos_h=0.1,
                  note='eps_r ~ DFT kappa_bg (19 x, 11 z); grown crystals are degenerate p-type (Sn vacancies); ASSUMED p ~1e19'),
]
rows = []
for c in cards:
    r = c.report(DC_TARGET)
    r['N_max_670um_100V_cm3'] = c.N_max_cm3(670, 100)
    r['N_max_10um_100V_cm3'] = c.N_max_cm3(10, 100)
    rows.append(r)
os.makedirs(os.path.join(HERE, '..', '..', 'data', 'transport'), exist_ok=True)
json.dump(rows, open(os.path.join(HERE, '..', '..', 'data', 'transport', 'cards.json'), 'w'), indent=1)
print(f"{'material':12s} {'Eg':>6s} {'N_net':>8s} {'V_fd(670um)':>12s} {'N_max 670/10um @100V':>22s} {'T(DC=1e-3/pix/day)':>19s} {'L_coll um':>10s}")
for r in rows:
    c = r['card']
    print(f"{c['name'][:12]:12s} {c['Eg_eV']:6.3f} {c['N_net_cm3']:8.1e} {r['V_full_depletion_V']:12.3g} "
          f"{r['N_max_670um_100V_cm3']:10.1e}/{r['N_max_10um_100V_cm3']:9.1e}   {r['T_for_dc_target_K']:15.2f} K {r['collection_length_um']:10.3g}")
