"""Rank backside-absorber candidates for a thinned Si CCD by the direction of their band offset with Si.

p-channel (Skipper) CCD collects holes: a hole leaves the absorber by itself if Ev(X) <= Ev(Si) ("deep valence band").
n-channel collects electrons: Ec(X) >= Ec(Si). Otherwise the step is a barrier phi; it can still be used as an energy filter
(hot-carrier internal emission, PtSi-type) if phi >= phi_min(T) for the dark-current target. Every absorber also needs
T <= T_max(Eg) for its own thermal generation (ifx.lowT). Band edges: DFT (results/dft_ip.json, relative to DFT Si), corrected by G0W0
(results/dft_gw_edges.json) or, where PBE closes the gap, HSE06 (results/dft_hse_edges.json), where available, else the electron-affinity database (+-0.3 eV). Writes results/backside_candidates.{json,md}.
An explicit interface calculation, where one exists, overrides the vacuum (ionization-potential) route: InAs from the Si|AlAs +
AlAs|InAs(110) superlattices (scripts/si_inas_offset.py -> results/si_inas_offset.json; mean of the natural and core routes,
with SOC and HSE06), since it contains the interface dipole the vacuum route leaves out. The vacuum-route value stays in the
json ('hole_drop_ip_route') and in a note.
"""
from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from ifx import lowT                # noqa: E402
from ifx import materials as M      # noqa: E402

HERE = os.path.join(os.path.dirname(__file__), '..', 'results')
# deposition notes: method / max substrate temperature compatible with a finished CCD (Al metal: <~400-450 C)
DEPO = {'Bi2Se3': 'vdW epitaxy (MBE ~250-300 C), any substrate orientation', 'Bi2Te3': 'vdW epitaxy / sputter, ~250 C',
        'Sb2Te3': 'vdW epitaxy / sputter, ~200-250 C', 'SnTe': 'MBE/thermal evaporation ~250 C (rocksalt, polycrystalline on Si(100))',
        'InAs': 'MBE ~400-450 C (11.6% mismatch: relaxed, defective) or bonding', 'Ge': 'low-T CVD/MBE ~350-450 C or a-Ge sputter',
        'SrSn2As2': 'no thin-film growth reported; flux crystals -> transfer / bonding',
        'PtSi': 'Pt sputter + 300-450 C silicidation (standard IR-CCD process)'}
# native (as-grown) majority carrier. Under the CCD's strong reverse bias the absorber must not be a hole reservoir:
# a p-type or degenerate layer, or one whose CB lies near/below Si's VB, injects holes (dark current) into the Si.
NATIVE = {'Bi2Se3': 'n', 'Bi2Te3': 'n/p', 'Sb2Te3': 'p', 'SnTe': 'p', 'InAs': 'n', 'GaSb': 'p', 'Ge': 'p',
          'SrSn2As2': 'p', 'PbTe': 'n/p', 'PbSe': 'n/p', 'InSb': 'n', 'HgCdTe': 'n/p'}
SCREEN_T = (10, 40)
# slab ionization potentials that the free-surface dipole dominates: not used as offsets (EA rule instead)
IP_UNUSABLE = {'SrSn2As2': 'half-Sr faces: Ev_vac -2.31 eV, work function 2.48 eV (Sr surface dipole), queue 74'}
# Low-temperature band gaps (eV). The screen judges the absorber at 10-40 K, where gaps are larger than the room-temperature
# values in ifx.materials (InAs 0.354 -> 0.417 eV: the size of the 40 K margin). III-V: Vurgaftman, Meyer & Ram-Mohan,
# J. Appl. Phys. 89, 5815 (2001); Si, Ge: 0 K values (Si 1.170, Ge 0.744). Lead salts and SnTe have the anomalous sign
# (gap shrinks on cooling): PbTe 0.19, PbSe 0.146 at 4 K. Tetradymites: the same low-T values as the DFT tables.
EG_LOWT = {'Si': 1.170, 'Ge': 0.744, 'InAs': 0.417, 'GaSb': 0.812, 'InSb': 0.235, 'GaAs': 1.519, 'InP': 1.424,
           'PbTe': 0.19, 'PbSe': 0.146, 'SnTe': 0.19, 'Bi2Se3': 0.30, 'Bi2Te3': 0.15, 'Sb2Te3': 0.21}


def bias_screen(r, Si_Ev):
    """Reverse-bias screen. inj = Ec(X) - Ev(Si): the barrier for a Si valence electron to leave into the absorber's CB
    (= hole injection into Si). Needs inj >= phi_min(T). Hole collection also needs 0 <= hole drop; together
    0 <= hole_drop <= Eg - phi_min. Absorber must not be natively p-type (tunable alloys pass with a note)."""
    inj = r['Ec'] - Si_Ev
    typ = NATIVE.get(r['name'], 'tunable' if r['name'].startswith('BST') else '?')
    out = dict(inj=inj, native=typ)
    for T in SCREEN_T:
        out[f'pass_{T}K'] = bool(r['hole_drop'] >= 0 and inj >= lowT.phi_min(T) and typ != 'p')
    return out


def main():
    ms = {m.name: m for m in M.load()}
    dft = json.load(open(os.path.join(HERE, 'dft_ip.json'))) if os.path.exists(os.path.join(HERE, 'dft_ip.json')) else {}
    gwf = os.path.join(HERE, 'dft_gw_edges.json')
    gw = json.load(open(gwf)) if os.path.exists(gwf) else {}
    hsf = os.path.join(HERE, 'dft_hse_edges.json')   # HSE06 edge shifts (hybrid_edge_shift.py): for PBE-gapless InAs, Ge
    hse = json.load(open(hsf)) if os.path.exists(hsf) else {}
    Si = ms['Si']
    # vacuum-route Si reference: Si(001)-H 2x1 (the CCD backside; user 2026-12-14: only Si(100)); Si(111)-H if absent
    SIREF = 'Si_001' if 'Si_001' in dft else 'Si'
    eg = lambda n: EG_LOWT.get(n, ms[n].Eg)
    explicit = {}                                     # name -> (dEv = Ev(X) - Ev(Si), label)
    sif = os.path.join(HERE, 'si_inas_offset.json')
    if os.path.exists(sif):
        d = json.load(open(sif))
        br = [v['dEv'] for k, v in d['routes'].items() if k.startswith('AlAs bridge')]
        if br:
            explicit['InAs'] = (sum(br) / len(br), 'DFT interface (AlAs bridge)+SOC+HSE')
    Si_Ec = Si.Ev + eg('Si')
    def edges(n, use_explicit=True):
        m = ms[n]
        if use_explicit and n in explicit:
            Ev = Si.Ev + explicit[n][0]
            return Ev, Ev + eg(n), explicit[n][1]
        if n in dft and 'Si' in dft and n not in IP_UNUSABLE:
            dEv = dft[n]['Ev_vac'] - dft[SIREF]['Ev_vac']
            src = 'DFT'
            if n in gw and 'Si' in gw:        # G0W0 quasiparticle shift of each bulk VBM (yambo_edge_shift.py)
                dEv += gw[n]['dEv'] - gw['Si']['dEv']
                src = 'DFT+GW'
            elif n in hse and 'Si' in hse:    # same correction, HSE06 for both X and Si (consistent pair)
                dEv += hse[n]['dEv'] - hse['Si']['dEv']
                src = 'DFT+HSE'
            Ev = Si.Ev + dEv
            return Ev, Ev + eg(n), src
        return m.Ec - eg(n), m.Ec, 'EA rule'          # electron affinity fixes Ec; the low-T gap sets Ev
    rows = []
    for n, m in ms.items():
        if m.struct == 'amorphous' or m.Eg > 0.8 or n in ('Si',) or m.alloy_of:
            continue
        Ev, Ec, src = edges(n)
        hole_drop = Si.Ev - Ev            # >0: holes roll into Si
        elec_drop = Ec - Si_Ec            # >0: electrons roll into Si
        Tm = lowT.T_max(eg(n), m.me, m.mh, target_e_pix_day=1e-3, t_um=0.2)
        rows.append(dict(name=n, Eg=eg(n), Ev=Ev, Ec=Ec, source=src, hole_drop=hole_drop, elec_drop=elec_drop,
                         T_max_K_0p2um=Tm, vdw=bool(m.vdw), deposition=DEPO.get(n, '')))
        if n in explicit:
            Ev_ip, _, src_ip = edges(n, use_explicit=False)
            rows[-1].update(hole_drop_ip_route=Si.Ev - Ev_ip, source_ip_route=src_ip)
    # (Bi1-ySby)2Te3 virtual-crystal alloys (dft/qe_slab_ip.py ensure_mat): only in the DFT tables
    mB = ms['Bi2Te3']
    for n in sorted(k for k in dft if k.startswith('BST')):
        Eg = dft[n].get('Eg_exp', mB.Eg)
        dEv = dft[n]['Ev_vac'] - dft[SIREF]['Ev_vac']
        src = 'DFT(VCA)'
        if n in gw and 'Si' in gw:
            dEv += gw[n]['dEv'] - gw['Si']['dEv']; src = 'DFT(VCA)+GW'
        elif 'Bi2Te3' in gw and 'Sb2Te3' in gw and 'Si' in gw:   # linear in y between the end members
            y = float(n[3:]); dEv += (1 - y) * gw['Bi2Te3']['dEv'] + y * gw['Sb2Te3']['dEv'] - gw['Si']['dEv']
            src = 'DFT(VCA)+GW(interp)'
        Ev = Si.Ev + dEv
        rows.append(dict(name=n, Eg=Eg, Ev=Ev, Ec=Ev + Eg, source=src, hole_drop=Si.Ev - Ev, elec_drop=Ev + Eg - Si_Ec,
                         T_max_K_0p2um=lowT.T_max(Eg, mB.me, mB.mh, target_e_pix_day=1e-3, t_um=0.2), vdw=True,
                         deposition='co-evaporation / MBE ~200-250 C; y sets the Fermi level (p->n near y~0.9)'))
    for r in rows:
        r.update(bias_screen(r, Si.Ev))
    rows.sort(key=lambda r: -r['hole_drop'])
    phis = {T: lowT.phi_min(T) for T in (135, 100, 77, 40, 20, 10)}
    json.dump(dict(candidates=rows, phi_min=phis), open(os.path.join(HERE, 'backside_candidates.json'), 'w'), indent=1)
    L = ['# Backside-absorber candidates for a thinned Si CCD', '',
         'Generated by scripts/backside_candidates.py. hole drop = Ev(Si) - Ev(X) (> 0: holes flow into Si unaided; p-channel).',
         'electron drop = Ec(X) - Ec(Si) (> 0: electrons flow; n-channel). Gaps: low-temperature values. T_max: 0.2-um layer, 1e-3 e/pix/day, 15-um pixels.', '',
         '| material | Eg (eV) | hole drop (eV) | electron drop (eV) | T_max (K) | vdW | edges | deposition |', '|---|---|---|---|---|---|---|---|']
    for r in rows:
        if r['hole_drop'] > -0.15 or r['elec_drop'] > -0.15:
            L.append(f"| {r['name']} | {r['Eg']:.2f} | {r['hole_drop']:+.2f} | {r['elec_drop']:+.2f} | {r['T_max_K_0p2um']:.0f} | "
                     f"{'yes' if r['vdw'] else ''} | {r['source']} | {r['deposition']} |")
    pm = {T: lowT.phi_min(T) for T in SCREEN_T}
    L += ['', '## Reverse-bias screen (p-channel, hole collection)', '',
          f"inj = Ec(X) - Ev(Si): barrier against Si valence electrons leaking into the absorber (hole injection) under bias. "
          f"Pass: hole drop >= 0, inj >= phi_min(T) ({', '.join(f'{T} K: {v:.2f} eV' for T, v in pm.items())}), "
          "absorber not natively p-type. Bias does not move the offsets; it only removes the escape route for a "
          "broken-gap or p-type layer.", '',
          '| material | hole drop (eV) | inj (eV) | native type | 10 K | 40 K | edges |', '|---|---|---|---|---|---|---|']
    for r in rows:
        if r['hole_drop'] > -0.15:
            L.append(f"| {r['name']} | {r['hole_drop']:+.2f} | {r['inj']:+.2f} | {r['native']} | "
                     f"{'pass' if r['pass_10K'] else 'fail'} | {'pass' if r['pass_40K'] else 'fail'} | {r['source']} |")
    notes = [r for r in rows if 'hole_drop_ip_route' in r]
    if notes:
        L += [''] + [f"Note: {r['name']} uses the explicit interface ({r['source']}): hole drop {r['hole_drop']:+.2f} eV; the "
                     f"vacuum route ({r['source_ip_route']}) gives {r['hole_drop_ip_route']:+.2f} eV. The difference is the interface "
                     "dipole, which the vacuum route replaces by the two free-surface dipoles (bridge uncertainty ~0.1 eV)."
                     for r in notes]
    L += ['', '## Energy-filter mode: minimum barrier for 1e-3 e/pix/day (thermionic emission from a carrier reservoir)', '',
          '| T (K) | ' + ' | '.join(str(T) for T in phis) + ' |', '|---|' + '---|' * len(phis),
          '| phi_min (eV) | ' + ' | '.join(f'{v:.2f}' for v in phis.values()) + ' |']
    open(os.path.join(HERE, 'backside_candidates.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
