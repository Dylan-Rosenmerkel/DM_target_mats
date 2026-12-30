"""Measured Si charge yield near threshold, for benchmarking the cascade model (docs/theory/yield_model_next.md, plan step 1).

Sources:
  * Lewis et al., arXiv:2410.13033v2 (EPJC 2025), Geiger-mode SiPMs, 163-233 K: pair-number probabilities p1, p2 (p3 < 1.5e-6, taken
    as 0) at 3.3-7.75 eV (their Fig. 3) and the mean quantum yield eta vs photon energy with earlier data (their Fig. 11: Canfield
    1998 at 300 K, Korde 1987 at 300 K, WFC3/Borders 2010 at 224 K, and the Ramanathan-Kurinsky model at 100 K = CCDarkSens p100K).
    The numbers are read from the marker positions in the vector PDF figures of the arXiv source (exact to the drawing precision,
    ~0.002-0.003 in the plotted quantity; axes calibrated on the tick labels). Error bars of Fig. 3 (statistical; the paper states
    systematics negligible against them, but an alternative P_sat = 0.85 analysis gives slightly higher eta, their Sec. Psat) are
    read from the vertical bar segments that touch each marker (p1_err / p2_err: half the bar length; a bar hidden inside the marker
    gets the marker half-height as an upper bound, flagged in p*_err_hidden). They report no temperature dependence over 163-233 K.
  * Rodrigues et al., arXiv:2004.11499 (Skipper-CCD, 55Fe 5.9 keV, 123 K): eps = 3.749 +- 0.001 eV, Fano 0.119 +- 0.002 (abstract).
  * Botti et al., arXiv:2202.03924 (Skipper-CCD, Compton steps at 99.3 and 150 eV, 130 K): eps = 3.71 +- 0.08 eV, Fano < 0.31 (90% CL).
Run: python src/analysis/si_yield_data.py  ->  data/benchmarks/si_yield_data.json (downloads the arXiv source into a temporary dir)
"""
import collections, io, json, os, tarfile, tempfile, urllib.request
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))


def _calibrate(page):
    W = page.extract_words()
    def num(t):
        try:
            return float(t)
        except ValueError:
            return None
    nums = [(w, num(w['text'])) for w in W if num(w['text']) is not None]
    rows = collections.defaultdict(list)
    for w, v in nums:
        rows[round(w['top'])].append((w, v))
    xrow = max(rows.values(), key=len)
    xs = np.array([(w['x0'] + w['x1']) / 2 for w, _ in xrow]); xv = np.array([v for _, v in xrow])
    cols = collections.defaultdict(list)
    for w, v in nums:
        if w['x1'] < xs.min() - 5 and w['top'] < xrow[0][0]['top'] - 5:
            cols[round(w['x1'] / 3)].append((w, v))
    ycol = max(cols.values(), key=len)
    ys = np.array([(w['top'] + w['bottom']) / 2 for w, _ in ycol]); yv = np.array([v for _, v in ycol])
    return np.polyfit(xs, xv, 1), np.polyfit(ys, yv, 1)


def _markers(pdf_bytes):
    """[(colour, x, y)] of the filled markers. Circles come out of pdfplumber with zero height (their centre is at 'top')."""
    import pdfplumber
    p = pdfplumber.open(io.BytesIO(pdf_bytes)).pages[0]
    (ax, bx), (ay, by) = _calibrate(p)
    out = []
    for s in list(p.curves) + list(p.rects):
        w_, h_ = s['x1'] - s['x0'], s['bottom'] - s['top']
        if not s.get('fill') or not (1.0 < w_ < 14 and (h_ == 0 or 1.0 < h_ < 14)):
            continue
        col = tuple(round(v, 3) for v in (s.get('non_stroking_color') or ()))
        cx, cy = (s['x0'] + s['x1']) / 2, (s['top'] + s['bottom']) / 2
        out.append((col, float(ax * cx + bx), float(ay * cy + by)))
    return out


def _bars(pdf_bytes):
    """[(colour, x, y_low, y_high)] of vertical line segments (error-bar halves), in data units."""
    import pdfplumber
    p = pdfplumber.open(io.BytesIO(pdf_bytes)).pages[0]
    (ax, bx), (ay, by) = _calibrate(p)
    out = []
    for l in list(p.lines) + [c for c in p.curves if len(c.get('pts', [])) == 2]:
        if abs(l['x1'] - l['x0']) < 0.5 and (l['bottom'] - l['top']) > 0.3:
            col = tuple(round(v, 3) for v in (l.get('stroking_color') or ()))
            y1, y2 = sorted((ay * l['top'] + by, ay * l['bottom'] + by))
            out.append((col, float(ax * (l['x0'] + l['x1']) / 2 + bx), y1, y2))
    return out


def _attach_errors(rows, bars, colour, r=0.0122, tol=0.004):
    """Half-length of the error bar of each p1/p2 marker: segments of the same colour at the same E whose inner end touches the
    marker edge (p +- r)."""
    for row in rows:
        for key in ('p1', 'p2'):
            p = row[key]
            same = [(b1, b2) for c, x, b1, b2 in bars if c == colour and abs(x - row['E_eV']) < 0.01]
            up = [b2 for b1, b2 in same if p - tol <= b1 <= p + r + tol and b2 > p + tol]       # starts inside/at the marker, goes up
            dn = [b1 for b1, b2 in same if p - r - tol <= b2 <= p + tol and b1 < p - tol]       # ends inside/at the marker, goes down
            if up or dn:
                hi = max(up) if up else p + r; lo = min(dn) if dn else p - r
                row[key + '_err'] = round(0.5 * (hi - lo), 4); row[key + '_err_hidden'] = False
            else:
                row[key + '_err'] = r; row[key + '_err_hidden'] = True


def build():
    data = urllib.request.urlopen('https://arxiv.org/e-print/2410.13033v2', timeout=120).read()
    figs = {}
    with tarfile.open(fileobj=io.BytesIO(data)) as tf:
        for m in tf.getmembers():
            if m.name.endswith(('fig3.pdf', 'fig11.pdf')):
                figs[os.path.basename(m.name)] = tf.extractfile(m).read()
    LEG = 3.20          # legend markers sit at x ~ 3.18-3.22 eV in both figures
    f3 = [(c, x, y) for c, x, y in _markers(figs['fig3.pdf']) if abs(x - 3.2229) > 1e-3 and not (abs(x - 3.18) < 0.05)]
    bars3 = _bars(figs['fig3.pdf'])
    series = collections.defaultdict(list)
    names3 = {(0.0, 0.0, 0.0): '163K', (1.0, 0.0, 0.0): '213K', (0.122, 0.471, 0.706): '233K'}
    for c, x, y in f3:
        if c in names3 and 3.2 < x < 8:
            series[names3[c]].append((round(x, 3), round(y, 4)))
    lewis_p = {}
    for T, pts in series.items():
        byE = collections.defaultdict(list)
        for x, y in pts:
            byE[round(x, 2)].append(y)
        rows = []
        for E in sorted(byE):
            v = sorted(byE[E], reverse=True)
            if len(v) == 1:
                continue
            hi, lo = v[0], v[-1]
            p1, p2 = (hi, lo) if E < 7.3 else (lo, hi)        # p1 > p2 up to 6.9 eV, p2 > p1 at 7.76 eV (their Fig. 3)
            rows.append(dict(E_eV=E, p1=max(p1, 0.0), p2=max(p2, 0.0), eta=max(p1, 0) + 2 * max(p2, 0)))
        _attach_errors(rows, bars3, {v: k for k, v in names3.items()}[T])
        lewis_p[T] = rows
    names11 = {(0.0, 0.0, 0.0): 'Lewis2025_VUV4_IV_163K', (0.122, 0.471, 0.706): 'Lewis2025_VUV4_waveform_163K',
               (1.0, 0.0, 0.0): 'Canfield1998_300K', (1.0, 0.56, 0.0): 'Korde1987_300K', (0.35, 0.83, 0.33): 'WFC3_Borders2010_224K',
               (0.596, 0.306, 0.639): 'RamanathanKurinsky2020_model_100K'}
    eta = collections.defaultdict(list)
    for c, x, y in _markers(figs['fig11.pdf']):
        if c in names11 and not abs(x - 3.18) < 0.03:
            eta[names11[c]].append([round(x, 3), round(y, 4)])
    out = dict(
        source_notes=__doc__,
        lewis2025_pn={k: v for k, v in sorted(lewis_p.items())},
        eta_vs_E={k: sorted(v) for k, v in sorted(eta.items())},
        skipper=[dict(ref='Rodrigues et al. arXiv:2004.11499', E_eV=5900.0, T_K=123, eps_eV=3.749, eps_err=0.001, fano=0.119, fano_err=0.002),
                 dict(ref='Botti et al. arXiv:2202.03924', E_eV=[99.3, 150.0], T_K=130, eps_eV=3.71, eps_err=0.08, fano_upper_90=0.31)])
    path = os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')
    if os.path.exists(path):                       # keep datasets added by other scripts (e.g. electron_injection_qy)
        old = json.load(open(path))
        for k, v in old.items():
            out.setdefault(k, v)
    json.dump(out, open(path, 'w'), indent=1)
    return out


if __name__ == '__main__':
    o = build()
    for T, rows in o['lewis2025_pn'].items():
        print(T, [(r['E_eV'], round(r['p2'], 4), r['p2_err'], 'hidden' if r['p2_err_hidden'] else '') for r in rows])
    for k, v in o['eta_vs_E'].items():
        print(k, len(v), v[:3], '...')
