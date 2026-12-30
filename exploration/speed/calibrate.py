"""Measure how long one self-consistency step takes, from finished GPAW and Quantum ESPRESSO logs, and fit a cost model.

    python speed/calibrate.py [folder ...] [--write]

Every plane-wave code does the same three things per k-point and step:

    a * bands * npw * log2(npw)     Fourier transforms of the bands (applying the Hamiltonian)
    b * bands^2 * npw               overlaps between bands (orthogonalise, rotate)
    c                               book-keeping that does not depend on the size

npw is the number of plane waves, half of it with real wave functions at Gamma. The three constants are fitted with non-negative least squares on the
relative error, so that a 1 s and a 1000 s step count equally. Runs with spin-orbit coupling (states of two components, twice as many bands) are kept
out of the fit; what they take longer than the same crystal without it is measured afterwards. With --write the constants go to
dft_studio/data/cost.json, which DFT Studio uses for its time estimates.
"""

import argparse
import datetime
import json
import math
import pathlib
import re

import numpy as np
from scipy.optimize import nnls

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = HERE.parent / 'dft_studio' / 'data' / 'cost.json'
HBAR2_2M = 3.80998212  # eV A^2
BOHR = 0.529177210903
RYDBERG = 13.605693
# Functionals that need no more than a semilocal potential; the others get their own cost factor.
SEMILOCAL = {'PBE', 'PBEsol', 'LDA', 'PBE_SOL', 'SLA PW PBE PBE', 'RPBE'}


def plane_waves(volume, ecut):
    """Plane waves per k-point for a cell of `volume` A^3 and a cutoff in eV."""
    return volume * (ecut / HBAR2_2M) ** 1.5 / (6 * math.pi**2)


def parallel(cores):
    """Speed-up of `cores` processes when they share k-points: 1 for one core, about 3.2 for four."""
    return cores / (1 + 0.08 * (cores - 1))


def first(pattern, text, kind=float, default=None):
    m = re.search(pattern, text)
    return kind(m.group(1)) if m else default


def read_gpaw(path):
    """One row per self-consistent run in a GPAW text log; nothing when the file is something else."""
    t = path.read_text(errors='replace')
    if 'mode=PW' not in t or 'SCF loop duration' not in t:
        return []
    out = []
    # A log can hold several runs (relaxations, strained cells); each prints its cell and its loop time again.
    for part in re.split(r'(?=\nUnit cell  #)', t)[1:]:
        rows = [re.findall(r'-?\d+\.\d+', r)[:3] for r in part.split('\n')[4:7]]
        nk = first(r'Number of IBZ points: (\d+)', part, int)
        nb = [int(n) for n in re.findall(r'\n\| +(\d+) \| +-?\d+\.\d+ \|', part)]
        loops = re.findall(r'SCF loop duration: ([\d.]+) s \(([\d.]+) s/step\)', part)
        if any(len(r) != 3 for r in rows) or not (nk and nb and loops):
            continue
        seconds, per = map(float, loops[0])
        out.append(
            {
                'engine': 'gpaw',
                'file': str(path),
                'xc': first(r"xc=XC\(name='([^']+)'", t, str) or first(r"xc='?([\w+-]+)", t, str) or 'LDA',
                'npw': plane_waves(
                    abs(np.linalg.det(np.array(rows, float))), first(r'PW\((?:ecut=)?([\d.]+)', t) or 340.0
                ),
                'bands': max(nb) + 1,
                'k': nk
                * (
                    2
                    if '(spin up)' in part or 'magnetic moment' in part.lower() and 'spinpol=True' in t
                    else 1
                ),
                'cores': first(r'\ncores: *(\d+)', t, int) or 1,
                'steps': max(1, round(seconds / per)),
                'per_step': per,
            }
        )
    return out


def read_qe(path):
    """One row per self-consistent run in a pw.x output."""
    t = path.read_text(errors='replace')
    v = first(r'unit-cell volume += +([\d.]+)', t)
    steps = first(r'convergence has been achieved in +(\d+) iterations', t, int)
    wall = first(
        r'\n +electrons +:.*?CPU +([\dhms. ]+?)s? WALL', t, lambda s: hms(s if s.endswith('s') else s + 's')
    )
    if not (v and steps and wall) or 'EXX' in t or wall < 1:
        return []
    soc = 'calculation with spin-orbit' in t or 'Noncollinear calculation' in t
    nk = first(r'number of k points= +(\d+)', t, int)
    return [
        {
            'engine': 'qe',
            'file': str(path),
            'xc': first(r'Exchange-correlation= *(.+)', t, str, '?').strip(),
            'npw': plane_waves(v * BOHR**3, first(r'kinetic-energy cutoff += +([\d.]+)', t) * RYDBERG)
            * (0.5 if 'gamma-point specific' in t else 1),
            'bands': first(r'number of Kohn-Sham states= +(\d+)', t, int) / (2 if soc else 1),
            'spinor': soc,
            'k': nk,
            'cores': first(r'running on +(\d+) processors', t, int) or 1,
            'steps': steps,
            'per_step': wall / steps,
        }
    ]


def hms(s):
    """'1h 2m' or '3m 4.5s' in seconds."""
    f = {'h': 3600, 'm': 60, 's': 1}
    return sum(float(x) * f[u] for x, u in re.findall(r'([\d.]+) *([hms])', s))


def terms(r):
    n, b = r['npw'], r['bands']
    return [b * n * math.log2(max(n, 2)) * 1e-9, b * b * n * 1e-9, 1.0]


def fit(rows, rounds=30, least=0.0):
    """Constants (a, b, c) and the measured/predicted ratio of each row. least: b is not allowed below this.

    Some logs were written while other programs used the same processor. Rows are therefore re-weighted towards
    the median (least absolute deviation of the ratio), so that a few slow outliers do not pull the constants up.
    """
    A = np.array([terms(r) for r in rows])
    y = np.array([r['per_step'] * parallel(r['cores']) / r['k'] for r in rows])
    w, base = np.ones(len(y)), np.array([0.0, least, 0.0])

    def solve(w):
        return base + nnls(A * (w / y)[:, None], w * np.maximum(1 - A @ base / y, 0))[0]

    for _ in range(rounds):
        w = 1 / np.sqrt(np.maximum(np.abs(np.log(y / np.maximum(A @ solve(w), 1e-12))), 0.05))
    x = solve(w)
    ratio = y / (A @ x)
    x = x * np.median(ratio)
    return x, y / (A @ x)


def longer(rows, x):
    """How much longer the steps of these runs took than the constants x predict."""
    return [r['per_step'] * parallel(r['cores']) / r['k'] / (np.array(terms(r)) @ x) for r in rows]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument(
        'folders', nargs='*', type=pathlib.Path, help='where to look for logs (default: this repository)'
    )
    ap.add_argument('--write', action='store_true', help='store the constants for DFT Studio')
    ap.add_argument('--list', action='store_true', help='print every run')
    a = ap.parse_args()
    rows = []
    for root in a.folders or [REPO]:
        for p in sorted(root.rglob('*')):
            if p.is_file() and p.suffix in ('.txt', '.out') and p.stat().st_size < 2e7:
                rows += read_gpaw(p) if p.suffix == '.txt' else read_qe(p)
    # copies of one log count once
    rows = list(
        {
            (r['engine'], round(r['npw'], 3), r['bands'], r['k'], r['steps'], r['per_step']): r for r in rows
        }.values()
    )
    out = {}
    for engine in ('gpaw', 'qe'):
        R = [r for r in rows if r['engine'] == engine and r['xc'] in SEMILOCAL and not r.get('spinor')]
        if len(R) < 5:
            print(f'{engine}: only {len(R)} usable logs')
            continue
        # the overlaps are the same multiplication of matrices in both programs; few runs of Quantum ESPRESSO are large enough to show them
        x, ratio = fit(R, least=out.get('gpaw', {}).get('b', 0.0) if engine == 'qe' else 0.0)
        steps = sorted(r['steps'] for r in R)
        lo, mid, hi = np.percentile(ratio, [10, 50, 90])
        out[engine] = {
            'a': round(float(x[0]), 2),
            'b': round(float(x[1]), 3),
            'c': round(float(x[2]), 5),
            'steps': steps[len(steps) // 2],
            'runs': len(R),
            'spread': [round(float(lo), 2), round(float(hi), 2)],
        }
        print(
            f'{engine}: {len(R)} runs, a = {x[0]:.1f}, b = {x[1]:.2f} ns, c = {x[2] * 1e3:.2f} ms; '
            f'measured/predicted 10-50-90 %: {lo:.2f} {mid:.2f} {hi:.2f}; steps {steps[0]}-{steps[-1]}'
        )
        if a.list:
            for r, q in sorted(zip(R, ratio), key=lambda z: z[0]['npw'] * z[0]['bands']):
                print(
                    f'  {q:5.2f}  {r["npw"]:8.0f} waves {r["bands"]:4.0f} bands {r["k"]:4d} k {r["cores"]} cores '
                    f'{r["per_step"]:8.2f} s/step x {r["steps"]:3d}  {pathlib.Path(r["file"]).name}'
                )

        L = [r for r in rows if r['engine'] == engine and r['xc'] in SEMILOCAL and r.get('spinor')]
        if len(L) > 4:
            f = longer(L, x)
            print(
                f'  with spin-orbit coupling: {len(L)} runs, {np.median(f):.1f} times the cost ({min(f):.1f} to {max(f):.1f})'
            )
            out[engine]['spinor'] = [round(float(np.median(f)), 1), len(L)]
        for xc in sorted({r['xc'] for r in rows if r['engine'] == engine} - SEMILOCAL):
            L = [r for r in rows if r['engine'] == engine and r['xc'] == xc and not r.get('spinor')]
            if not L:
                continue
            f = longer(L, x)
            print(f'  {xc:24s} {len(L):3d} runs, {np.median(f):5.1f} times the cost of PBE per step')
            out[engine].setdefault('functionals', {})[xc] = [round(float(np.median(f)), 2), len(L)]
    if a.write:
        out['date'] = datetime.date.today().isoformat()
        OUT.write_text(json.dumps(out, indent=1) + '\n')
        print('wrote', OUT)


if __name__ == '__main__':
    main()
