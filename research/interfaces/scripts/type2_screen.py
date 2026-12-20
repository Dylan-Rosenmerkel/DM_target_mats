"""Type-II (interface-transition) screen: which layers on Si(001) let a p-channel Skipper CCD count holes below Si's gap?

Idea (user, 2026-12-20: many thin layers of another material in Si). Across an absorber/Si interface an electron can be lifted
from Si's valence band into the absorber's conduction band (or above a metal's Fermi level), leaving the hole in Si, where the
p-channel collects it. That transition starts at
    E_int = Ec(X) - Ev(Si) = IP(Si) - chi(X)          (semiconductor X;  = phi_Bp, the hole Schottky barrier, for a metal)
which can lie far below both gaps, so X's own gap does not have to be small: it needs a high electron affinity and a valence
band below Si's (hole drop = Ev(Si) - Ev(X) >= 0). Thermal generation over the same step sets the dark current, so
E_int >= phi_min(T) (lowT.phi_min: thermionic emission, 1e-3 e/pix/day): the threshold is set by temperature; the layering
only removes the need for a narrow-gap X with a Si-aligned valence band. The transition lives within ~1 nm of each interface,
so a real absorber needs many thin layers or a high-area interface (textured Si + conformal film); for metals it is internal
photoemission (PtSi/IrSi Schottky-barrier IR CCD precedent), with a few-% yield near threshold.
Same window as wide_screen.py (P = Phi((E_int - phi)/sigma) - Phi(-hole_drop/sigma), sigma = chi spread (+) 0.2 eV dipole), but
no Eg < Eg(Si) cut. Natively p-type X is a hole reservoir (dark) and is flagged. Writes results/type2_screen.{json,md}."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
from ifx import materials as M, lowT
import backside_candidates as BC
from wide_screen import p_window, Phi, SIG, growth, EXTRA as WIDE

TYPE2 = os.path.join(ROOT, 'data', 'type2_materials.json')
RES = os.path.join(ROOT, 'results')
TS = (20, 40, 77, 100, 135)


def main():
    t2 = json.load(open(TYPE2))
    info = {d['name']: d for f in (WIDE, TYPE2) for d in json.load(open(f))['materials']}
    ms = M.load(with_alloys=True, extra_json=[WIDE, TYPE2])
    for m in ms:                                           # this repo's DFT line-ups (BPE+HSE, slab, literature ab initio)
        if m.name in t2['dft_chi']:
            m.chi, m.chi_unc = t2['dft_chi'][m.name]; m.chi_source = 'dft-repo'
    Si = next(m for m in ms if m.name == 'Si'); EvSi = Si.Ev; egSi = BC.EG_LOWT['Si']
    dft = {r['name']: r for r in json.load(open(os.path.join(RES, 'backside_candidates.json')))['candidates'] if r['source'] != 'EA rule'}
    phi = {T: lowT.phi_min(T) for T in TS}
    rows = []
    for m in ms:
        if m.name == 'Si' or m.Eg <= 0:
            continue
        Eg = BC.EG_LOWT.get(m.name, m.Eg)
        if m.name in dft:
            r = dft[m.name]; hd, inj, src = r['hole_drop'], r['inj'], r['source']
            sig = SIG['explicit'] if 'interface' in src else SIG['vacuum']
        else:
            hd, inj = EvSi - (m.Ec - Eg), m.Ec - EvSi
            src = {'lit': 'EA (lit)', 'butler-ginley': 'EA (Butler-Ginley)', 'alloy': 'EA (alloy interp.)',
                   'dft-repo': 'DFT (this repo)'}.get(m.chi_source, m.chi_source)
            sig = math.hypot(m.chi_unc or SIG['default'], SIG['dipole'])
        d = info.get(m.name, {})
        native = d.get('native') or BC.NATIVE.get(m.name, '?')
        P = {T: p_window(hd, inj, phi[T], sig) for T in TS}
        rows.append(dict(name=m.name, kind='semiconductor', Eg=Eg, E_int=inj, hole_drop=hd, sigma=sig, native=native,
                         p_type=native.split()[0].rstrip('/') in ('p', 'p+'), amorphous=m.struct == 'amorphous',
                         mechanism='bulk (valence bands aligned)' if Eg - inj < 0.05 else 'interface (type II)',
                         source=src, growth001=growth(m, d), **{f'P{T}': P[T] for T in TS}))
    for s in t2['schottky']:
        P = {T: Phi((s['phi_Bp'] - phi[T]) / s['unc']) for T in TS}
        rows.append(dict(name=s['name'], kind='metal / silicide', Eg=0.0, E_int=s['phi_Bp'], hole_drop=None, sigma=s['unc'],
                         native='metal', p_type=False, amorphous=False, mechanism='internal photoemission (Schottky)',
                         source='measured barrier', growth001=s['growth001'], **{f'P{T}': P[T] for T in TS}))
    rows.sort(key=lambda r: r['E_int'])
    useful = lambda r, T: r[f'P{T}'] >= 0.5 and not r['p_type'] and r['E_int'] < egSi
    short = {T: [r['name'] for r in rows if useful(r, T)] for T in TS}
    best = {T: min((r for r in rows if useful(r, T)), key=lambda r: r['E_int'], default=None) for T in TS}
    json.dump(dict(rows=rows, phi_min=phi, Ev_Si=EvSi, shortlist=short, n_screened=len(rows)),
              open(os.path.join(RES, 'type2_screen.json'), 'w'), indent=1)
    L = [f'# Type-II / interface-transition screen ({len(rows)} materials)', '',
         'Threshold E_int = Ec(X) - Ev(Si) (semiconductors) or phi_Bp (metals). Works at T if E_int >= phi_min(T) and X\'s valence band is '
         'below Si\'s. phi_min: ' + ', '.join(f'{T} K {phi[T]:.2f}' for T in TS) + ' eV. P = chance the window holds given sigma. '
         'Generated by scripts/type2_screen.py.', '', '## Lowest working threshold per temperature (P >= 0.5, not p-type)', '']
    for T in TS:
        b = best[T]
        L.append(f'- {T} K: ' + (f"**{b['name']}** E_int {b['E_int']:.2f} eV ({b['mechanism']}); {len(short[T])} pass: "
                                  + ', '.join(short[T][:25]) + (' ...' if len(short[T]) > 25 else '') if b else 'none'))
    L += ['', '## All rows, sorted by threshold', '',
          '| material | kind | Eg | E_int | hole drop | sigma | ' + ' | '.join(f'P({T} K)' for T in TS) + ' | native | mechanism | edges | onto Si(001) |',
          '|---' * (10 + len(TS)) + '|']
    for r in rows:
        hd = '' if r['hole_drop'] is None else f"{r['hole_drop']:+.2f}"
        L.append(f"| {r['name']} | {r['kind']} | {r['Eg']:.2f} | {r['E_int']:+.2f} | {hd} | {r['sigma']:.2f} | "
                 + ' | '.join(f"{r[f'P{T}']:.2f}" for T in TS) + f" | {r['native']} | {r['mechanism']} | {r['source']} | {r['growth001']} |")
    open(os.path.join(RES, 'type2_screen.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L[:12 + len(TS)]))


if __name__ == '__main__':
    main()
