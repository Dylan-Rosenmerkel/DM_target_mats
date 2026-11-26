"""Surface recombination velocity S of the CCD back contact from polysilicon-contact (poly-emitter) theory, at 135 K. 2026-11-26.
First-principles item 6 of docs/theory/first_principles_directions_2026-11-26.md.

The back of the high-resistivity Si is an n+ (P, ~3e20 /cm3) contact: a thin interfacial (native) oxide, then in-situ doped
polysilicon, then the rest of the dead stack. Holes (the signal carriers, minority here) reaching the Si surface are lost by
  (1) recombination at the Si/SiO2 interface states:  S_it = sigma_p v_th N_it;
  (2) tunnelling through the interfacial oxide into the poly, where they recombine (grain boundaries, the outer contact):
        S_tun = (v_th / 4) exp(-2 t_ox sqrt(2 m_ox phi_h) / hbar)        (WKB, rectangular barrier),
        S_poly = (D_poly / L_poly) [S_c + (D/L) tanh(W/L)] / [D/L + S_c tanh(W/L)]   (finite poly of width W, outer S_c),
      in series: 1/S_ox_path = 1/S_tun + 1/S_poly;
  total S = S_it + S_ox_path.
Where the oxide is broken up (pinholes after the anneal, a fraction f_open of the area), the open part acts as S_poly directly.
Parameter ranges are the standard literature ranges for poly contacts; they are not fitted. The 210Pb few-electron background of each
S follows from the H4 S-scan (data/pcc/... via docs/theory table: 40 / 45 / 73 / 130 / 148 per kg-yr at S = 1e3..1e7).
Output: data/pcc/poly_contact_S.json
"""
import json, os
import numpy as np

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
KB, Q, ME, HBAR = 1.380649e-23, 1.602176634e-19, 9.1093837e-31, 1.054571817e-34
T = 135.0
M_H = 0.55                                      # hole thermal (DOS) mass
v_th = np.sqrt(8 * KB * T / (np.pi * M_H * ME)) * 100       # cm/s
S_TAB = (np.array([1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7]), np.array([40.0, 40.1, 40.6, 45.4, 72.5, 129.5, 147.5]))   # H4 S scan


def s_tunnel(t_nm, phi=4.5, m_ox=0.4):
    kappa = np.sqrt(2 * m_ox * ME * phi * Q) / HBAR                  # 1/m
    return v_th / 4 * np.exp(-2 * kappa * t_nm * 1e-9)


def s_poly(W_um, L_um, D_cm2, S_c=1e7):
    DL = D_cm2 / (L_um * 1e-4); th = np.tanh(W_um / L_um)
    return DL * (S_c + DL * th) / (DL + S_c * th)


def feed(S):
    return float(np.interp(np.log10(S), np.log10(S_TAB[0]), S_TAB[1]))


def main():
    out = dict(T_K=T, v_th_cm_s=v_th, ceiling_vth_over_4=v_th / 4, rows=[])
    # interface states: sigma_p 1e-16..1e-15 cm2, N_it 1e10 (good thermal oxide) .. 1e12 (native/as-deposited) per cm2
    S_it = {f'{s:.0e}_{n:.0e}': s * v_th * n for s in (1e-16, 1e-15) for n in (1e10, 1e11, 1e12)}
    # poly: hole D in n+ poly ~ 1-3 cm2/s (grain-boundary limited), L 0.03-0.3 um; W = 1 um; outer surface S_c 1e7
    cases = []
    for t in (0.0, 0.8, 1.2, 1.6, 2.0):
        for L in (0.03, 0.1, 0.3):
            for Dp in (1.0, 3.0):
                sp = s_poly(1.0, L, Dp)
                st = s_tunnel(t) if t > 0 else np.inf
                cases.append(dict(t_ox_nm=t, L_poly_um=L, D_poly=Dp, S_tun=float(min(st, 1e30)), S_poly=float(sp),
                                  S_ox_path=float(1 / (1 / st + 1 / sp))))
    out['S_interface_states'] = {k: float(v) for k, v in S_it.items()}
    out['oxide_path'] = cases
    print(f'T {T:.0f} K: v_th {v_th:.2e} cm/s, ceiling v_th/4 = {v_th / 4:.2e}')
    print('interface states S_it (sigma_p, N_it):', {k: f'{v:.1e}' for k, v in S_it.items()})
    for t in (0.0, 0.8, 1.2, 1.6, 2.0):
        sel = [c['S_ox_path'] for c in cases if c['t_ox_nm'] == t]
        print(f't_ox {t:.1f} nm: S_tun {s_tunnel(t) if t else np.inf:.1e}; oxide path S {min(sel):.1e} - {max(sel):.1e} cm/s')
    # scenarios: total S and the 210Pb point background
    scen = {'intact 1.2-1.6 nm native oxide, N_it 1e11-1e12': (S_it['1e-15_1e+11'] * 0.1, S_it['1e-15_1e+12']),
            'intact oxide, good passivation (N_it 1e10-1e11)': (S_it['1e-16_1e+10'], S_it['1e-15_1e+11']),
            'oxide broken up (1-10 % open area)': (0.01 * min(c['S_poly'] for c in cases), 0.10 * max(c['S_poly'] for c in cases)),
            'no interfacial oxide (direct poly contact)': (min(c['S_poly'] for c in cases), max(c['S_poly'] for c in cases))}
    out['scenarios'] = {}
    for k, (lo, hi) in scen.items():
        out['scenarios'][k] = dict(S_lo=float(lo), S_hi=float(hi), pb210_points_lo=feed(lo), pb210_points_hi=feed(hi))
        print(f'{k:50s}: S {lo:.1e} - {hi:.1e} cm/s -> 210Pb points (1-5 e-) {feed(lo):.0f} - {feed(hi):.0f} /kg-yr')
    json.dump(out, open(os.path.join(R, 'data', 'pcc', 'poly_contact_S.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
