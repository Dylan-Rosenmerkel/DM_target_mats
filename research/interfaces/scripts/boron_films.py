"""All films calculated on buried boron, on one footing: PBE line-up + spin-orbit + HSE shift, carried to GaSb and InSb with the literature valence-band ladder.

    python boron_films.py        (reads results/mixed001.json, dft_hse_edges_sr.json, film_offset.json)
"""
import json
import os

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
VBO = {'GaP': -1.27, 'InP': -0.94, 'GaAs': -0.80, 'InAs': -0.59, 'AlSb': -0.41, 'GaSb': -0.03, 'InSb': 0.0}          # eV, Vurgaftman et al. 2001, with spin-orbit
DSO = {'Si': 0.044, 'GaP': 0.08, 'InP': 0.108, 'GaAs': 0.341, 'InAs': 0.39, 'AlSb': 0.676, 'GaSb': 0.76, 'InSb': 0.81}      # spin-orbit splitting, eV


def full(X, pbe, hse):
    """Ev(X) - Ev(Si) with spin-orbit (Delta/3) and the HSE shift against silicon's."""
    return pbe + (DSO[X] - DSO['Si']) / 3 + hse[X]['dEv'] - hse['Si']['dEv']


def table():
    m, h = (json.load(open(os.path.join(R, f))) for f in ('mixed001.json', 'dft_hse_edges_sr.json'))
    return {X: (m[X + '_BP_III_sub']['dEv_relaxed_film'], full(X, m[X + '_BP_III_sub']['dEv_relaxed_film'], h)) for X in ('GaP', 'InP', 'GaAs', 'AlSb') if X in h and 'dEv_relaxed_film' in m.get(X + '_BP_III_sub', {})}


def steps():
    """Calculated film-to-film steps (spin-orbit and HSE included), both directions: {(A, B): Ev(B) - Ev(A)}."""
    h = json.load(open(os.path.join(R, 'dft_hse_edges_sr.json'))); s = {}
    for r in json.load(open(os.path.join(R, 'film_offset.json'))).values():
        a, b = r['A'], r['B']
        if a in h and b in h:
            s[a, b] = full(b, r['dEv_relaxed_film'], h) - full(a, 0.0, h); s[b, a] = -s[a, b]
    return s


def routes(s, a, b, seen=()):
    """Every way from film a to film b through the calculated steps, as (path, Ev(b) - Ev(a))."""
    if a == b:
        return [((b,), 0.0)]
    return [((a,) + q, d + e) for (x, y), d in s.items() if x == a and y not in seen for q, e in routes(s, y, b, seen + (a,))]


def quaternary(ev, x, y):
    """Ev of Ga(x)In(1-x)As(y)Sb(1-y), linear between its four corners (no bowing)."""
    return x * y * ev['GaAs'] + x * (1 - y) * ev['GaSb'] + (1 - x) * y * ev['InAs'] + (1 - x) * (1 - y) * ev['InSb']


if __name__ == '__main__':
    t = table(); h = json.load(open(os.path.join(R, 'dft_hse_edges_sr.json')))
    print('| film on buried boron | PBE | with spin-orbit and HSE | carried to GaSb | to InSb |\n|---|---|---|---|---|')
    for X, (p, e) in t.items():
        print('| %s | %+.3f | %+.3f | %+.3f | %+.3f |' % (X, p, e, e + VBO['GaSb'] - VBO[X], e + VBO['InSb'] - VBO[X]))
    k = list(t)
    for a, b in zip(k, k[1:]):
        print('%s -> %s: %+.3f eV on boron, %+.3f in the literature' % (a, b, t[b][1] - t[a][1], VBO[b] - VBO[a]))
    f = os.path.join(R, 'film_offset.json')
    for r in (json.load(open(f)) if os.path.exists(f) else {}).values():
        a, b = r['A'], r['B']; m = json.load(open(os.path.join(R, 'mixed001.json')))
        d = [m.get(X + '_BP_III_sub', {}).get('dEv_relaxed_film') for X in (a, b)]
        s = (DSO[b] - DSO[a]) / 3 + (h[b]['dEv'] - h[a]['dEv'] if a in h and b in h else float('nan'))
        print('%s | %s without silicon: PBE %+.3f%s; with spin-orbit and HSE %+.3f, literature %+.3f%s' % (a, b, r['dEv_relaxed_film'], '' if None in d else ' (on boron %+.3f)' % (d[1] - d[0]), r['dEv_relaxed_film'] + s, VBO[b] - VBO[a],
              '; so %s on buried boron %+.3f' % (b, t[a][1] + r['dEv_relaxed_film'] + s) if a in t and b not in t else ''))
    s = steps()
    for a in ('GaAs', 'AlSb'):
        for b in ('GaSb', 'InSb', 'InAs'):
            for q, d in routes(s, a, b):
                print('%s: %+.3f eV; %s on buried boron %+.3f' % (' -> '.join(q), d, b, t[a][1] + d))
    for q, d in routes(s, 'GaSb', 'InSb'):
        print('loop, %s: %+.3f eV' % (' -> '.join(q), d))
