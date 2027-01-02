"""Collect the completeness-build results (doc sec. 8k/8l, items M1-M12) into one table: every eps(E) / Fano run, core-hole events,
p_n tails, PAW and QP rate factors, Gamma-K BSE check, doping yields, gap chains. Missing files are listed, not fatal.
Output: data/si_ionization/completeness_summary.{json,md}. Usage: python src/analysis/si_completeness_summary.py
"""
import glob, json, os
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
A = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio'); B = os.path.join(ROOT, 'data', 'benchmarks')
md, J, missing = [], {}, []


def load(p):
    try:
        return json.load(open(p))
    except Exception:
        missing.append(os.path.relpath(p, ROOT)); return None


def eps_table():
    md.append('## eps(E) runs (135 K, heavy first pair): differential eps over 150-1000 eV, F at >= 250 eV\n')
    md.append('| file | eps_inf | +- | eps(20) | eps(100) | eps(1000) | eps(5900) | F(1000) |\n|---|---|---|---|---|---|---|---|')
    J['eps'] = {}
    for f in sorted(glob.glob(os.path.join(A, 'eps_vs_E_135K*.json'))):
        d = load(f)
        if not d:
            continue
        r = {x['E']: x for x in d['rows']}
        g = lambda E, k='eps': f"{r[E][k]:.4f}" if E in r and k in r[E] else '-'
        F = f"{r[1000.0]['var'] / r[1000.0]['mean']:.3f}" if 1000.0 in r else '-'
        tag = os.path.basename(f)[len('eps_vs_E_135K'):-5] or '(central RPA)'
        J['eps'][tag] = dict(eps_inf=d.get('eps_inf'), err=d.get('eps_inf_err'))
        md.append(f"| {tag} | {d.get('eps_inf', float('nan')):.4f} | {d.get('eps_inf_err', float('nan')):.4f} | {g(20.0)} | {g(100.0)} | "
                  f"{g(1000.0)} | {g(5900.0)} | {F} |")
    md.append('')


def core_table():
    md.append('## Core-hole / x-ray events (si_core_events.py)\n')
    md.append('| file | event | E | eps | +- | F | +- |\n|---|---|---|---|---|---|---|')
    J['core'] = {}
    for f in sorted(glob.glob(os.path.join(A, 'core_events_*.json'))):
        d = load(f)
        if not d:
            continue
        J['core'][os.path.basename(f)] = d['results']
        for k, s in d['results'].items():
            md.append(f"| {os.path.basename(f)[12:-5]} | {k} | {s.get('E', '-')} | {s['eps']:.4f} | {s['eps_err']:.4f} | {s['fano']:.4f} | "
                      f"{s['fano_err']:.4f} |")
    md.append('')


def tail_table():
    md.append('## Low-energy p_n tails (si_pn_tail.py): P(n>=2) at E\n')
    J['tail'] = {}
    rows = []
    for f in sorted(glob.glob(os.path.join(A, 'pn_tail_*.json'))):
        d = load(f)
        if not d:
            continue
        J['tail'][os.path.basename(f)] = d['rows']
        rows.append((os.path.basename(f)[8:-5], d['rows']))
    if rows:
        Es = [x['E'] for x in rows[0][1]]
        md.append('| file | ' + ' | '.join(f'{e:g}' for e in Es) + ' |\n|' + '---|' * (len(Es) + 1))
        for tag, rr in rows:
            k = next((c for c in ('P2', 'p_ge2', 'P_ge2') if c in rr[0]), None)
            md.append(f'| {tag} | ' + ' | '.join((f'{x[k]:.2e}' if k else '?') for x in rr) + ' |')
    md.append('')


def factor_tables():
    md.append('## Rate factors on the exact ii rate (per 0.5 / 0.25 eV shell)\n')
    for n in (8, 10, 12):
        d = load(os.path.join(B, f'ii_paw_ratio_N{n}_ab.json'))
        if d:
            J[f'paw_N{n}'] = d['shells']
            for k in ('0', '1'):
                md.append(f"- PAW AE/pseudo N{n} kind {k}: " + ' '.join(f"{r['E']:.1f}:{r['ratio']:.3f}" for r in d['shells'][k]))
    p, q = load(os.path.join(B, 'ii_band_exact_N16_ab.json')), load(os.path.join(B, 'ii_band_exact_N16_ab_qp.json'))
    if p and q:
        J['qp'] = {}
        for k in ('0', '1'):
            a, b = p['shells'][k], q['shells'][k]
            pairs = [(e, m / a['mean'][a['E'].index(e)]) for e, m in zip(b['E'], b['mean']) if e in a['E']]
            J['qp'][k] = pairs
            md.append(f"- QP/PBE exact rate N16 kind {k}: " + ' '.join(f'{e:.2f}:{r:.2f}' for e, r in pairs[::2]))
    md.append('')


def bse_k():
    d, c = load(os.path.join(ROOT, 'data', 'si_ionization', 'bse_ratio_N10_K.json')), load(os.path.join(ROOT, 'data', 'si_ionization', 'bse_ratio_N10.json'))
    md.append('## Gamma-K BSE/RPA ratio vs the X/L production ratio (N10)\n')
    if not (d and c):
        md.append('(missing)\n'); return
    J['bse_K'] = []
    for r in d['rows']:
        w = np.array(r['w']); R = np.array(r['ratio']); q = r['q_invA']
        XL = [x for x in c['rows'] if x['file'].count('_') == 1]
        near = min(XL, key=lambda x: abs(x['q_invA'] - q))
        Rn = np.array(near['ratio']); wn = np.array(near['w'])
        pts = [(x, float(np.interp(x, w, R)), float(np.interp(x, wn, Rn))) for x in (2.0, 3.0, 4.0, 6.0)]
        J['bse_K'].append(dict(q=q, nearest=near['file'], q_near=near['q_invA'], pts=pts))
        md.append(f"- K |q| {q:.3f} (vs {near['file']} |q| {near['q_invA']:.3f}): " + ' '.join(f'w{x:g} {a:.2f}/{b:.2f}' for x, a, b in pts))
    md.append('')


def pn_and_doping():
    md.append('## Gap-chain p_n combine and doping\n')
    for f in sorted(glob.glob(os.path.join(A, 'pn_135K_abinitio*.json'))):
        d = load(f)
        if d:
            J[os.path.basename(f)] = {m: d['modes'][m]['eps150'] for m in d['modes']}
            md.append(f"- {os.path.basename(f)}: eps150 heavy " + ', '.join(f'{k} {v:.3f}' for k, v in d['modes']['heavy']['eps150'].items()))
    for f in sorted(glob.glob(os.path.join(ROOT, 'data', 'si_ionization', 'doping', 'doping_yield*.json'))):
        d = load(f)
        if d:
            ks = [k for k in d if k.endswith('|central') or k.endswith('|base')][:12]
            md.append(f"- {os.path.basename(f)}: " + '; '.join(f"{k}: eps150 {d[k]['yield_']['eps150']:.3f}" for k in ks if isinstance(d[k], dict)))
    md.append('')


if __name__ == '__main__':
    md.append('# Si ionization completeness build: overnight results\n')
    for fn in (eps_table, core_table, tail_table, factor_tables, bse_k, pn_and_doping):
        try:
            fn()
        except Exception as e:                                     # a malformed file must not hide the rest
            md.append(f'**{fn.__name__} failed: {e!r}**\n')
    if missing:
        md.append('## Missing / unreadable\n' + '\n'.join(f'- {m}' for m in missing))
    o = os.path.join(ROOT, 'data', 'si_ionization', 'completeness_summary')
    json.dump(J, open(o + '.json', 'w'), indent=1, default=float); open(o + '.md', 'w').write('\n'.join(md) + '\n')
    print('\n'.join(md)); print('wrote', o + '.{json,md}')
