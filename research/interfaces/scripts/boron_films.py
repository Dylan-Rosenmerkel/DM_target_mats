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


def shift(X, tr, on_si):
    """How far a squeezed or stretched film's atom potential has moved (site_deform.py): a_site * tr(eps). On silicon: mean slope between the relaxed and the squeezed lattice."""
    d = json.load(open(os.path.join(R, 'site_deform.json'))); v = [d[k]['a_site'] for k in ([X, X + '_on_si'] if on_si else [X]) if k in d]
    return sum(v) / len(v) * tr


def on_silicon(tag):
    """PBE line-up of the relaxed film on a contact, corrected for the volume shift."""
    r = json.load(open(os.path.join(R, 'mixed001.json')))[tag]; return r['dEv_relaxed_film'] - shift(r['X'], r['tr_eps'], True)


def step(r):
    """Corrected PBE step of one film pair (film_offset.json)."""
    si = abs(r['apar'] - 5.469) < 1e-3; return r['dEv_relaxed_film'] - shift(r['B'], r['tr_B'], si) + shift(r['A'], r['tr_A'], si)


def table():
    m, h = (json.load(open(os.path.join(R, f))) for f in ('mixed001.json', 'dft_hse_edges_sr.json'))
    return {X: (m[X + '_BP_III_sub']['dEv_relaxed_film'], full(X, on_silicon(X + '_BP_III_sub'), h)) for X in ('GaP', 'InP', 'GaAs', 'AlSb')}


def steps():
    """Calculated film-to-film steps (spin-orbit and HSE included), both directions: {(A, B): Ev(B) - Ev(A)}."""
    h = json.load(open(os.path.join(R, 'dft_hse_edges_sr.json'))); s = {}
    for r in json.load(open(os.path.join(R, 'film_offset.json'))).values():
        a, b = r['A'], r['B']
        if a in h and b in h:
            s[a, b] = full(b, step(r), h) - full(a, 0.0, h); s[b, a] = -s[a, b]
    return s


def routes(s, a, b, seen=()):
    """Every way from film a to film b through the calculated steps, as (path, Ev(b) - Ev(a))."""
    if a == b:
        return [((b,), 0.0)]
    return [((a,) + q, d + e) for (x, y), d in s.items() if x == a and y not in seen for q, e in routes(s, y, b, seen + (a,))]


def quaternary(ev, x, y):
    """Ev of Ga(x)In(1-x)As(y)Sb(1-y), linear between its four corners (no bowing)."""
    return x * y * ev['GaAs'] + x * (1 - y) * ev['GaSb'] + (1 - x) * y * ev['InAs'] + (1 - x) * (1 - y) * ev['InSb']


def arsenic(ev, x, target):
    """Arsenic share y that puts Ga(x)In(1-x)As(y)Sb(1-y) at Ev = target."""
    a, b = quaternary(ev, x, 0), quaternary(ev, x, 1); return (a - target) / (a - b)


if __name__ == '__main__':
    t = table(); s = steps(); h = json.load(open(os.path.join(R, 'dft_hse_edges_sr.json')))
    print('| film on buried boron | PBE, as calculated | volume shift, spin-orbit and HSE included |\n|---|---|---|')
    for X, (p, e) in t.items():
        print('| %s | %+.3f | %+.3f |' % (X, p, e))
    print('\n| step | PBE, as calculated | with spin-orbit and HSE | and volume shift | literature |\n|---|---|---|---|---|')
    for r in json.load(open(os.path.join(R, 'film_offset.json'))).values():
        a, b = r['A'], r['B']; p = r['dEv_relaxed_film']
        print('| %s -> %s | %+.3f | %+.3f | %+.3f | %+.2f |' % (a, b, p, full(b, p, h) - full(a, 0.0, h), s[a, b], VBO[b] - VBO[a]))
    ends = {}
    for b in ('GaSb', 'InSb', 'InAs'):
        print()
        for a in ('GaAs', 'AlSb'):
            for q, d in routes(s, a, b):
                if len(q) < 5:
                    print('%s on buried boron %+.3f eV  (%s: %+.3f)' % (b, t[a][1] + d, ' -> '.join(q), d)); ends.setdefault(b, {}).setdefault(a, []).append(t[a][1] + d)
    print()
    for q, d in routes(s, 'GaSb', 'InSb'):
        print('loop, %s: %+.3f eV' % (' -> '.join(q), d))
    print('\narsenic for Ev = -0.10 eV on buried boron, Ga(x)In(1-x)As(y)Sb(1-y), antimonides from the GaAs / from the AlSb stack:')
    for x in (0.3, 0.5, 0.7):
        print('  x = %.1f: y = %s' % (x, ' / '.join('%.2f' % arsenic(dict(GaAs=t['GaAs'][1], InAs=t['GaAs'][1] + s['GaAs', 'InAs'], **{b: sum(ends[b][a]) / len(ends[b][a]) for b in ('GaSb', 'InSb')}), x, -0.10) for a in ('GaAs', 'AlSb'))))
