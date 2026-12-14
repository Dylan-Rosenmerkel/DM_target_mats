"""Wide tier-0 screen: which narrow-gap absorbers can hand holes to a Si(001) p-channel Skipper CCD?

The reverse-bias rules (backside_candidates.py) in one line: Si's valence-band top must lie inside the absorber's gap,
    Ev(X) <= Ev(Si)              (hole drop >= 0: holes roll into Si)
    Ec(X) - Ev(Si) >= phi_min(T) (no hole injection from Si under bias; 0.05 eV at 10 K, 0.21 eV at 40 K)
so the absorber's electron affinity must sit in a window chi in [IP(Si) - Eg, IP(Si) - phi_min] of width Eg - phi_min.
An error in chi moves both edges together, so with a Gaussian error sigma the chance that the true edges satisfy both is
P = Phi((inj - phi)/sigma) - Phi(-hole_drop/sigma). The table ranks by P(10 K). Rows with DFT edges (backside_candidates.json:
explicit interface sigma 0.10 eV, vacuum route sigma 0.25 eV) override the electron-affinity rule, whose sigma adds
0.20 eV for the interface dipole it ignores (InAs: EA rule +0.15 vs explicit interface -0.08 eV) to the chi spread. Natively p-type absorbers
fail regardless (a hole reservoir under bias) unless the doping can be inverted. Only Eg < Eg(Si) is screened: a wider gap has
no threshold advantage over Si itself. Writes results/wide_screen.{json,md}."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
from ifx import materials as M, lowT
import backside_candidates as BC

TS = (10, 40, 77, 135)   # 135 K: normal Skipper-CCD operation
RES = os.path.join(ROOT, 'results'); EXTRA = os.path.join(ROOT, 'data', 'wide_screen_materials.json')
SIG = {'explicit': 0.10, 'vacuum': 0.25, 'default': 0.30, 'dipole': 0.20}   # dipole: InAs EA rule vs explicit interface differ by 0.23 eV
ALLOY_NATIVE = {frozenset(k): v for k, v in [(('InAs', 'GaAs'), 'n'), (('InAs', 'InSb'), 'n'), (('GaSb', 'InSb'), 'p'),
                (('GaAs', 'GaP'), 'n/p'), (('Bi2Se3', 'Bi2Te3'), 'n'), (('Ge', 'a-Sn'), 'p'), (('Si', 'Ge'), 'n/p')]}


def Phi(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def p_window(hd, inj, phi, sig):
    lo, hi = -hd, inj - phi              # allowed shift d of both edges: hd + d >= 0 and inj - d >= phi
    return max(0.0, Phi(hi / sig) - Phi(lo / sig)) if hi > lo else 0.0


def growth(m, info):
    if 'growth001' in info:
        return info['growth001']
    if m.name in BC.DEPO:
        return BC.DEPO[m.name]
    if m.vdw:
        return 'vdW epitaxy / transfer'
    if m.struct in ('zincblende', 'diamond') and m.a:
        return f'epitaxy on Si(001), {100 * (m.a - 5.431) / 5.431:+.1f} % mismatch; or bonding'
    return ''


def main():
    extra = {d['name']: d for d in json.load(open(EXTRA))['materials']}
    ms = M.load(with_alloys=True, extra_json=EXTRA)
    Si = next(m for m in ms if m.name == 'Si'); EvSi = Si.Ev; egSi = BC.EG_LOWT['Si']
    dft = {r['name']: r for r in json.load(open(os.path.join(RES, 'backside_candidates.json')))['candidates']
           if r['source'] != 'EA rule'}
    phi = {T: lowT.phi_min(T) for T in TS}
    rows = []
    for m in ms:
        if m.struct == 'amorphous' or m.name == 'Si':
            continue
        info = extra.get(m.name, {})
        Eg = BC.EG_LOWT.get(m.name, m.Eg)
        if not 0 < Eg < egSi:
            continue
        if m.name in dft:
            r = dft[m.name]; hd, inj, src = r['hole_drop'], r['inj'], r['source']
            sig = SIG['explicit'] if 'interface' in src else SIG['vacuum']
        else:
            Ec = m.Ec; hd, inj = EvSi - (Ec - Eg), Ec - EvSi
            src = {'lit': 'EA (lit)', 'butler-ginley': 'EA (Butler-Ginley)', 'alloy': 'EA (alloy interp.)'}.get(m.chi_source, f'EA ({m.chi_source})')
            sig = math.hypot(m.chi_unc or SIG['default'], SIG['dipole'])   # chi spread + the interface dipole the EA rule ignores
        native = info.get('native') or BC.NATIVE.get(m.name) or (ALLOY_NATIVE.get(frozenset(m.alloy_of[:2]), '?') if m.alloy_of else '?')
        P = {T: p_window(hd, inj, phi[T], sig) for T in phi}
        rows.append(dict(name=m.name, Eg=Eg, hole_drop=hd, inj=inj, sigma=sig, P10=P[10], P40=P[40], P77=P[77], P135=P[135], native=native,
                         p_type=native.split()[0] in ('p', 'p+'), growth001=growth(m, info), source=src,
                         T_max_K_0p2um=lowT.T_max(Eg, m.me, m.mh, target_e_pix_day=1e-3, t_um=0.2), alloy=bool(m.alloy_of)))
    rows.sort(key=lambda r: (-(r['P10'] * (0.2 if r['p_type'] else 1)), r['Eg']))
    short = [r for r in rows if r['P10'] >= 0.25 and not r['p_type']]
    json.dump(dict(rows=rows, shortlist=[r['name'] for r in short], phi_min=phi, Ev_Si=EvSi), open(os.path.join(RES, 'wide_screen.json'), 'w'), indent=1)
    f = lambda r: (f"| {r['name']} | {r['Eg']:.2f} | {r['hole_drop']:+.2f} | {r['inj']:+.2f} | {r['sigma']:.2f} | {r['P10']:.2f} | "
                   f"{r['P40']:.2f} | {r['P77']:.2f} | {r['P135']:.2f} | {r['native']} | {r['T_max_K_0p2um']:.0f} | {r['source']} | {r['growth001']} |")
    H = ['| material | Eg (eV) | hole drop | inj | sigma | P(10 K) | P(40 K) | P(77 K) | P(135 K) | native | T_max (K) | edges | onto Si(001) |',
         '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    L = ['# Wide screen: absorbers that can hand holes to a Si(001) Skipper CCD', '',
         'Generated by scripts/wide_screen.py. Requirement: Si\'s valence-band top inside the absorber gap, '
         'Ev(X) <= Ev(Si) and Ec(X) - Ev(Si) >= phi_min(T) (' + ', '.join(f'{T} K: {phi[T]:.2f}' for T in TS) + ' eV). '
         'P = chance that the true edges satisfy both, given the edge error sigma. hole drop = Ev(Si) - Ev(X); '
         'inj = Ec(X) - Ev(Si). Low-T gaps; alloys use room-temperature gaps. T_max: 0.2-um layer, 1e-3 e/pix/day.', '',
         f'## Shortlist (P(10 K) >= 0.25, not natively p-type): {len(short)}', ''] + H + [f(r) for r in short] + \
        ['', '## Everything screened (Eg < Eg(Si)), ranked by P(10 K) (p-type rows down-weighted)', ''] + H + [f(r) for r in rows]
    open(os.path.join(RES, 'wide_screen.md'), 'w').write('\n'.join(L) + '\n')
    for r in short:
        print(f(r))


if __name__ == '__main__':
    main()
