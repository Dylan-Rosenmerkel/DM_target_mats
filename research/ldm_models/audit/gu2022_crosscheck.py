"""Why does our recast of the SENSEI@MINOS 2020 data for exothermic inelastic DM (3e-38 cm^2 at 10 MeV, delta = -10 eV) lie about 3
times above Gu, Wu & Zhu (arXiv:2203.06664, ~1e-38)? Switch, one at a time and together, the conventions in which the two
calculations differ, and report each factor relative to our baseline.

Switches
  scr     : W = Im[-1/eps] (ours, screened)  |  Im eps (unscreened; QEdark-like crystal form factor, as Gu et al. used QEdark)
  vmin    : |(w+delta)/q + q/2m| (ours, exact)  |  signed, clipped at 0 (Gu et al. Eq. 11 has no absolute value: for w+delta<0 the
            small-q region with cos(theta) < -1 is then counted, with eta(0))
  halo    : SENSEI 2020 (230/240/600 km/s, rho 0.3; ours)  |  220/232/544 km/s, rho 0.4 (common pheno convention; an assumption
            about Gu et al., to be checked against their text)
  stat    : our combination (1e, 2e single; 3e+4e joint)  |  best single bin (SENSEI 2020's own way of quoting limits)
The ionisation model is the SENSEI step model in both (n = 1 + floor((E - 1.2 eV)/3.8 eV)).
Output: audit/gu2022_crosscheck.json. Run: python audit/gu2022_crosscheck.py
"""
import itertools, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from ldm import core, eft as EFT
import validation_recasts as V

R_SCR = V.resp
R_UNS = dict(EFT.attach_unscreened(V.resp)); R_UNS['table'] = R_UNS['table_unscreened']
HALOS = {'sensei': (dict(v0_kms=230., vE_kms=240., vesc_kms=600.), 0.3), 'pheno': (dict(v0_kms=220., vE_kms=232., vesc_kms=544.), 0.4)}


def dRdw(resp, w_arr, m, delta, halo, rho, signed):
    """core.dRdomega with an optional signed v_min (Gu et al. Eq. 11) and a widened q window for it."""
    if not signed:
        return core.dRdomega(resp, w_arr, m, delta_eV=delta, halo=halo, rho_gev_cm3=rho)
    v0, vE, vesc = core.halo_c(halo)
    vmax = vE + vesc
    tab = resp['table']
    mu = core.reduced_mass(m, core.ME)
    pref = (rho * 1e9 / core.CM ** 3) * core.CM ** 2 / (m * resp['density_g_cm3'] * core.GRAM / core.CM ** 3 * mu ** 2 * 8 * np.pi ** 2
                                                          * core.ALPHA)
    out = np.zeros(len(w_arr))
    for i, w in enumerate(w_arr):
        win = core.q_window(w, m, delta, vmax)
        if win is None:
            continue
        qlo = 1e-3 * win[0] if (w + delta) < 0 else win[0]        # signed v_min admits q below the physical lower edge
        q = np.geomspace(max(qlo, 1.0), win[1], 800)
        vs = np.maximum((w + delta) / q + q / (2 * m), 0.0)
        integ = q ** 4 * tab(q, np.full_like(q, w)) * core.eta_shm(vs, v0, vE, vesc)
        out[i] = pref * np.trapezoid(integ, np.log(q))
    return out * core.KG * core.YEAR


def limit(m, delta, scr, signed, halo_key, stat):
    halo, rho = HALOS[halo_key]
    resp = R_SCR if scr else R_UNS
    E = core.energy_grid(resp, m, delta, 0.02, 50.0, halo)
    if not len(E):
        return None, None
    r = V.bin_rates(E, dRdw(resp, E, m, delta, halo, rho, signed), V.step_probs(E)) * V.GDAY
    single = {n: V.SENSEI_RUL[n] / r[n] for n in (1, 2, 3, 4) if r[n] > 0}
    if stat == 'single':
        n = min(single, key=single.get)
        return float(single[n]), n
    c34 = V.combined_ul([r[n] * V.SENSEI_EXPO[n] for n in (3, 4)], [0, 0], [0.0, 0.0]) if r[3] + r[4] > 0 else np.inf
    best = min([(single.get(1, np.inf), 1), (single.get(2, np.inf), 2), (c34, 34)])
    return float(best[0]), best[1]


MASSES = [1.0, 3.0, 10.0, 30.0, 100.0]
DELTAS = [-5.0, -10.0, -20.0]
if __name__ == '__main__':
    out = dict(doc=__doc__.strip(), gu2022_quoted={'m10_dm10': 1e-38}, rows=[])
    for d in DELTAS:
        for mm in MASSES:
            base = None
            for scr, signed, hk, st in itertools.product((True, False), (False, True), ('sensei', 'pheno'), ('ours', 'single')):
                ul, nb = limit(mm * 1e6, d, scr, signed, hk, st)
                if scr and not signed and hk == 'sensei' and st == 'ours':
                    base = ul
                row = dict(m_MeV=mm, delta=d, screened=scr, signed_vmin=signed, halo=hk, stat=st, UL=ul, bin=nb,
                           ratio_to_baseline=(ul / base if (ul and base) else None))
                out['rows'].append(row)
                print(f"d={d:+.0f} m={mm:g} scr={int(scr)} signed={int(signed)} {hk:6s} {st:6s} UL={ul if ul is None else f'{ul:.3g}'} "
                      f"bin={nb} r={row['ratio_to_baseline'] and round(row['ratio_to_baseline'], 3)}", flush=True)
            json.dump(out, open(os.path.join(HERE, 'gu2022_crosscheck.json'), 'w'), indent=1)
    print('DONE')
