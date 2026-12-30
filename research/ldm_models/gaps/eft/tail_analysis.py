"""Gap A(2): large-q tail of the Si response beyond the QCDark2 table (q > 25 alpha m_e = 93 keV), validation of the impulse approximation.

At q >> the valence momenta the impulse approximation (IA) is the controlled limit: S(q, w) = sum_i occ_i J_i(p_z)/q,
p_z = w/q - q/2 (a.u.), Im eps = (4 pi/q^2)(pi/V_cell) S. For w <= 50 eV only the valence shells (3s, 3p) are open (Si 2p edge 99 eV),
so the tail shape is set by the high-momentum valence Compton profile J_v(p) at p ~ q/2 (core-orthogonality region of the valence
orbitals: atomic-like even in the crystal).
Checks:
 1. J_3s, J_3p: Biggs-Mendelsohn-Mann HF tables (Slater orbitals) vs the project's PySCF ANO-RCC X2C orbitals (dmtargets.large_q cache).
 2. Local slope d ln W / d ln q of QCDark2 (smoothed over 2-eV omega windows, fitted on q = 15-25 a.u.) vs IA slope at the same q.
 3. Absolute level: QCDark2 Im eps integrated over omega windows at q = 20-25 a.u. vs the un-normalised IA (atomic occupations,
    no shell thresholds, i.e. s-p mixed valence; and with the atomic 3s threshold).
Output: gaps/eft/tail_analysis.json.  Run: python -I gaps/eft/tail_analysis.py
"""
import json, os
import numpy as np
import h5py
HERE = os.path.dirname(os.path.abspath(__file__))
RM = os.path.abspath(os.path.join(HERE, '..', '..'))
HA = 27.211386245988


def biggs_si():
    """Per-electron J(p_z) of Si 3s, 3p from the DABAX copy of Biggs et al. (1975)."""
    lines = open(os.path.join(RM, 'data', 'ext', 'xraylib_compton', 'ComptonProfiles.dat')).read().splitlines()
    i0 = next(i for i, l in enumerate(lines) if l.split()[:3] == ['#S', '14', 'Si'])
    rows = []
    for l in lines[i0 + 1:]:
        if l.startswith('#S'):
            break
        if l.strip() and not l.startswith('#'):
            rows.append([float(x) for x in l.split()])
    a = np.array(rows)
    return a[:, 0], a[:, 5], a[:, 6]          # p, J_3s, J_3p (per electron)


def pyscf_si():
    cache = os.environ.get('DMTARGETS_ATOM_CACHE', os.path.join(os.path.expanduser('~'), '.cache', 'dmtargets_atoms'))   # dmtargets.large_q.CACHE
    d = np.load(os.path.join(cache, 'Si_ano-rcc.npz'))
    p, rho = d['p'], d['rho']
    g = 2 * np.pi * p * rho
    cum = np.concatenate([np.zeros((len(rho), 1)), np.cumsum(0.5 * (g[:, 1:] + g[:, :-1]) * np.diff(p), axis=1)], axis=1)
    J = cum[:, -1:] - cum
    i3s = [i for i in range(len(d['n'])) if d['n'][i] == 3 and d['l'][i] == 0][0]
    i3p = [i for i in range(len(d['n'])) if d['n'][i] == 3 and d['l'][i] == 1][0]
    return p, J[i3s], J[i3p]


def logi(x, xp, fp):
    return np.exp(np.interp(np.log(x), np.log(xp), np.log(fp)))


if __name__ == '__main__':
    out = dict(doc=__doc__.split('Output')[0].strip())
    pb, s_b, p_b = biggs_si()
    pp, s_p, p_p = pyscf_si()
    P = np.array([5., 8., 10., 12.5, 15., 20., 30., 40., 50.])            # PySCF grid ends at 60 a.u.
    out['J_compare'] = dict(p=P.tolist(), biggs_3s=logi(P, pb[pb > 0], s_b[pb > 0]).tolist(), pyscf_3s=logi(P, pp[1:], s_p[1:]).tolist(),
                            biggs_3p=logi(P, pb[pb > 0], p_b[pb > 0]).tolist(), pyscf_3p=logi(P, pp[1:], p_p[1:]).tolist())
    print('p     J3s Biggs/PySCF   J3p Biggs/PySCF')
    for i, x in enumerate(P):
        c = out['J_compare']
        print(f'{x:5.1f}  {c["biggs_3s"][i]:.2e} {c["biggs_3s"][i] / c["pyscf_3s"][i]:.2f}   {c["biggs_3p"][i]:.2e} {c["biggs_3p"][i] / c["pyscf_3p"][i]:.2f}')
    # valence profile per cell (2 atoms: 4 x 3s + 4 x 3p electrons)
    Jv = lambda p: 4 * logi(p, pb[pb > 0], s_b[pb > 0]) + 4 * logi(p, pb[pb > 0], p_b[pb > 0])
    with h5py.File(os.path.join(RM, 'data', 'ext', 'Si_comp.h5'), 'r') as f:
        E, q, eps, V = f['E'][()], f['q'][()], f['epsilon'][()], float(f.attrs['V_cell'])
    W = np.clip(np.nan_to_num(np.imag(eps)), 0, None)
    ia = lambda qq, w: (4 * np.pi / qq ** 2) * (np.pi / V) * Jv(np.abs(w / HA / qq - qq / 2)) / qq
    wins = [(a, a + 2.0) for a in np.arange(2.0, 50.0, 2.0)]
    rows = []
    for a, b in wins:
        jw = (E >= a) & (E < b)
        Wq = W[:, jw].mean(axis=1)
        wc = 0.5 * (a + b)
        r = dict(omega=[a, b])
        for lo, hi in ((15, 25.02), (20, 25.02)):
            sel = (q >= lo) & (q <= hi) & (Wq > 0)
            r[f'slope_qcd_{lo}'] = float(np.polyfit(np.log(q[sel]), np.log(Wq[sel]), 1)[0]) if sel.sum() > 5 else None
            qq = np.geomspace(lo, 25.0, 20)
            r[f'slope_ia_{lo}'] = float(np.polyfit(np.log(qq), np.log(ia(qq, wc)), 1)[0])
        sel = (q >= 20) & (q <= 25.02)
        r['qcd_over_ia_q20_25'] = float(np.mean(Wq[sel]) / np.mean([ia(x, wc) for x in q[sel]]))
        rows.append(r)
    out['windows'] = rows
    print('omega   slope QCDark2 [15-25] [20-25]   slope IA [15-25] [20-25]   QCDark2/IA abs (q 20-25)')
    for r in rows:
        f = lambda x: f'{x:6.2f}' if x is not None else '  None'
        print(f'{r["omega"][0]:4.0f}-{r["omega"][1]:<4.0f} {f(r["slope_qcd_15"])} {f(r["slope_qcd_20"])}    {f(r["slope_ia_15"])} {f(r["slope_ia_20"])}'
              f'    {r["qcd_over_ia_q20_25"]:.2f}')
    # IA local slope continuing beyond the table
    qq = np.array([25., 30., 40., 60., 100., 200.])
    out['ia_slope_beyond'] = dict(q_au=qq.tolist(), slope=[float(np.gradient(np.log(ia(np.array([x * 0.99, x, x * 1.01]), 10.0)),
                                                                            np.log([x * 0.99, x, x * 1.01]))[1]) for x in qq])
    print('IA slope at q (a.u.)', dict(zip(qq.tolist(), np.round(out['ia_slope_beyond']['slope'], 2))))
    json.dump(out, open(os.path.join(HERE, 'tail_analysis.json'), 'w'), indent=1)
