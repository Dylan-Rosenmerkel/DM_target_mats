"""Decide how far to trust a computed band gap, and whether the chain must escalate to GW (the dmchain 'assess' stage).

Why: for a new material there is no measured gap, so the response scissor must come from theory. Semilocal and meta-GGA functionals
are reliable for ordinary semiconductors and fail in recognisable ways for narrow-gap, heavy-element and band-inverted materials.
These rules encode where they fail, calibrated on the gap benchmark (data/benchmarks/bench_<MAT>_<xc>.json, SOC, character-signed
gaps) and on G0W0@PBE for Si (data/benchmarks/gw/g0w0_Si.json):

    material   expt   PBE     r2SCAN   TB09    TB09 error  what the rules say
    Si         1.17   (ok)    0.75     1.24    +0.07       spread 1.7x: trust TB09
    GaAs       1.52   0.41    0.93     1.57    +0.06       spread 1.7x: trust
    Ge         0.74   -0.05   0.38     0.74    +0.00       spread 2.0x: trust (PBE inverted, r2SCAN/TB09 normal)
    GaSb       0.81   -0.14   0.33     0.75    -0.06       spread 2.3x: trust
    InSb       0.24   -0.45   -0.02    0.26    +0.03       TB09 < 0.3 eV and r2SCAN inverted: GW (conservative; TB09 was right)
    InAs       0.42   -0.34   0.10     0.59    +0.17       spread 6.1x: GW (TB09 40 % high)
    PbTe       0.19   -0.38   -0.19    0.01    -0.18       TB09 ~ gapless: GW
    SnTe       0.18   -0.27   -0.22    -0.11   (inverted)  every functional inverted: GW
    Bi2Se3     0.30   -0.53   -0.37    -0.20   (inverted)  every functional inverted: GW
    Si G0W0@PBE: 1.23 eV (+5 %).

Trusted (no flag) TB09 errors: rms 0.05 eV -> the uncertainty floor below. GW uncertainty: Si +0.06 eV; SrSn2As2 GPAW vs Yambo
differ by ~0.07 eV in the inversion energy -> max(0.07 eV, 10 %).

assess_gap() is a pure function of the validation results so it can be unit-tested (src/tests/test_assess.py).
"""
from __future__ import annotations

import math

# thresholds (eV / ratios), from the table above
SMALL_GAP_EV = 0.30          # below this, the best functional gap is not trusted (InSb, PbTe; ZrTe5)
SPREAD_RATIO = 3.0           # max/min of the positive r2SCAN/TB09/HSE06 gaps above this -> not trusted (InAs 6.1; Si..GaSb <= 2.3)
GAPLESS_EV = 0.01
DFT_UNC_FLOOR_EV, DFT_UNC_REL = 0.05, 0.10
GW_UNC_FLOOR_EV, GW_UNC_REL = 0.07, 0.10
PREFERRED = ('tb09', 'hse06')    # mean of these is the trusted DFT gap (GaAs: TB09 +3 %, HSE06 -19 %, mean -8 %)


def _overlap(a, b):
    """Cosine overlap of two character dicts {'Te-p': w, ...} (1 = same orbital make-up)."""
    keys = set(a) | set(b)
    num = sum(a.get(k, 0.0) * b.get(k, 0.0) for k in keys)
    na = math.sqrt(sum(v * v for v in a.values())); nb = math.sqrt(sum(v * v for v in b.values()))
    return num / (na * nb) if na and nb else 0.0


def ordering_swapped(ca, cb):
    """True if the band-edge characters of two calculations (edge_character outputs) are swapped: A's valence edge looks like B's
    conduction edge and vice versa, more than like each other's same edge. That is a band inversion between the two methods."""
    same = _overlap(ca['vbm'], cb['vbm']) + _overlap(ca['cbm'], cb['cbm'])
    cross = _overlap(ca['vbm'], cb['cbm']) + _overlap(ca['cbm'], cb['vbm'])
    return cross > same + 0.1


def _gap(d):
    """Signed gap if the validation recorded one (character-based, negative = inverted), else the band-index gap."""
    s = d.get('signed_gap')
    return float(s) if s is not None else float(d['indirect'])


def assess_gap(gaps, expt_gap=None, explicit_target=None, gw_mode='auto', gw_result=None):
    """gaps: validation.json['gaps'] ({xc: {'indirect', optional 'signed_gap', optional 'edge_char'}}); expt_gap: measured gap or
    None; explicit_target: a number given as response.gap_target_eV (None if 'auto'/from_validation); gw_mode: 'auto' (escalate on
    flags), True (always), False (never); gw_result: the gw stage output (gw.json) if it ran.
    Returns {'decision', 'gap_target_eV', 'uncertainty_eV', 'method', 'flags', 'reasons', 'run_gw'}."""
    flags, reasons = [], []
    out = dict(flags=flags, reasons=reasons, run_gw=False)
    if explicit_target is not None:
        out.update(decision='given', gap_target_eV=float(explicit_target), uncertainty_eV=None, method='response.gap_target_eV')
        reasons.append('gap target set explicitly in the spec: no assessment needed')
        if gw_mode is True:
            out['run_gw'] = True; reasons.append('gw.enabled: true forces a GW run (comparison only)')
        return out
    if expt_gap:
        out.update(decision='measured', gap_target_eV=float(expt_gap), uncertainty_eV=None, method='validate.expt_gap_eV')
        reasons.append('measured gap given')
        if gw_mode is True:
            out['run_gw'] = True; reasons.append('gw.enabled: true forces a GW run (comparison only)')
        return out

    g = {xc: _gap(d) for xc, d in gaps.items()}
    pos = {xc: v for xc, v in g.items() if xc != 'pbe' and v > GAPLESS_EV}
    pref = [g[x] for x in PREFERRED if x in g and g[x] > GAPLESS_EV]
    best_xc = 'mean(' + ','.join(x for x in PREFERRED if x in g and g[x] > GAPLESS_EV) + ')' if pref else None
    best = sum(pref) / len(pref) if pref else None
    if best is None and 'r2scan' in pos:
        best, best_xc = pos['r2scan'], 'r2scan'

    # --- flags
    if best is None and any(v > GAPLESS_EV for v in g.values()):
        best, best_xc = max(g.values()), max(g, key=g.get)
        flags.append('no_trusted_functional')
        reasons.append(f'only {best_xc} gives a gap; PBE-like functionals underestimate gaps (Si 0.6 vs 1.17 eV): validate with '
                       'r2scan/tb09/hse06, or GW')
    if not any(v > GAPLESS_EV for v in g.values()):
        flags.append('gapless'); reasons.append('no functional opens a gap (metal, semimetal, or a gap all of them miss: Bi2Se3, SnTe)')
    elif any(v <= GAPLESS_EV for x, v in g.items() if x != 'pbe') and pos:
        flags.append('sign_disagree'); reasons.append('beyond-PBE functionals disagree on whether there is a gap (band-order sensitive: InSb)')
    if best is not None and best < SMALL_GAP_EV:
        flags.append('small_gap'); reasons.append(f'best DFT gap {1e3 * best:.0f} meV < {1e3 * SMALL_GAP_EV:.0f} meV (narrow-gap: PbTe, InSb class)')
    if len(pos) >= 2 and max(pos.values()) / min(pos.values()) > SPREAD_RATIO:
        flags.append('spread'); reasons.append(f'functionals spread x{max(pos.values()) / min(pos.values()):.1f} (> {SPREAD_RATIO:g}: InAs class)')
    chars = {xc: d['edge_char'] for xc, d in gaps.items() if d.get('edge_char')}
    xs = sorted(chars)
    swaps = [(a, b) for i, a in enumerate(xs) for b in xs[i + 1:] if ordering_swapped(chars[a], chars[b])]
    if swaps:
        flags.append('ordering'); reasons.append('band-edge characters swap between ' + ', '.join(f'{a}/{b}' for a, b in swaps)
                                                 + ' (band inversion depends on the method: topological or near it)')

    # --- decision
    if not flags:
        unc = max(DFT_UNC_FLOOR_EV, DFT_UNC_REL * best, 0.5 * (max(pref) - min(pref)) if len(pref) > 1 else 0.0)
        out.update(decision='dft', gap_target_eV=best, uncertainty_eV=unc, method=best_xc)
        reasons.append(f'functionals consistent: gap from {best_xc}')
        if gw_mode is True:
            out['run_gw'] = True; reasons.append('gw.enabled: true forces a GW run')
        if gw_result and gw_result.get('gap_eV') is not None and gw_mode is True:
            out.update(decision='gw', gap_target_eV=gw_result['gap_eV'],
                       uncertainty_eV=max(GW_UNC_FLOOR_EV, GW_UNC_REL * abs(gw_result['gap_eV'])), method='G0W0@PBE+SOC')
        return out
    if gw_mode is False:
        spread = [v for v in g.values() if v > GAPLESS_EV]
        unc = (max(spread) - min(spread)) if len(spread) > 1 else (best or 0.0)
        out.update(decision='dft_flagged', gap_target_eV=best, uncertainty_eV=max(unc, DFT_UNC_FLOOR_EV), method=best_xc)
        reasons.append('GW disabled (gw.enabled: false): DFT gap kept with the full functional spread as its uncertainty; treat the '
                       'low-mass end of the limits as indicative')
        return out
    out['run_gw'] = True
    if gw_result and gw_result.get('gap_eV') is not None:
        ggw = float(gw_result['gap_eV'])
        if ggw <= GAPLESS_EV:
            out.update(decision='gw_gapless', gap_target_eV=None, uncertainty_eV=None, method='G0W0@PBE+SOC')
            reasons.append('GW gives no gap: semimetal/metal or inverted beyond what one-shot GW resolves; needs a person')
        else:
            out.update(decision='gw', gap_target_eV=ggw, uncertainty_eV=max(GW_UNC_FLOOR_EV, GW_UNC_REL * ggw), method='G0W0@PBE+SOC')
            reasons.append('gap from G0W0@PBE + SOC')
            if gw_result.get('inverted_vs_pbe'):
                reasons.append('GW reverses the PBE band order: one-shot GW on inverted PBE states is at its limit; check with '
                               'self-consistent GW or experiment')
    else:
        out.update(decision='gw_pending', gap_target_eV=best, uncertainty_eV=None, method=best_xc)
        reasons.append('GW required; until it runs the DFT gap stands in')
    return out
