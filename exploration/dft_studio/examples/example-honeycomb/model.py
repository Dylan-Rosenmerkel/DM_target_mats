"""Graphene and its relatives: builds the Hamiltonian of own_model.py and saves it as model.npz. Written by DFT Studio.

Run it again:   python3 model.py   (needs numpy)"""
import itertools
import json
import os
import sys
import time
import traceback

import numpy as np

from hamiltonian import Hamiltonian

OPTIONS = {'hop': -2.7, 'mass': 0.0, 'spin_orbit': 0.06, 'rashba': 0.0, 'exchange': 0.0, 'haldane': 0.0}
VARY = [{'key': 'spin_orbit', 'name': 'Spin-orbit coupling (eV)', 'from': 0.0, 'to': 0.2, 'points': 41}, {'key': 'mass', 'name': 'Energy of A above B (eV)', 'from': -1.5, 'to': 1.5, 'points': 41}]                 # options to go through, one or two: [{'key', 'from', 'to', 'points'}]
START = time.time()


def make(options):
    if os.path.exists('base.npz'):
        h = Hamiltonian.load('base.npz')
        new = own_model.change(h, options)
        h = h if new is None else new
    else:
        h = own_model.build(options)
    if not isinstance(h, Hamiltonian):
        raise TypeError(f'the function must return the Hamiltonian; it returned {type(h).__name__}')
    return h


def progress(done, total, label):
    with open('progress.tmp', 'w') as f:
        json.dump({'done': done, 'total': total, 'label': label, 'time': time.time()}, f)
    os.replace('progress.tmp', 'progress.json')


def number(f):
    """A number, or None where the question has no answer: a gap that closes, bands that are filled in part."""
    try:
        x = f()
    except (ValueError, np.linalg.LinAlgError):
        return None
    return None if x is None or not np.isfinite(x) else float(x)


def invariant(h):
    """The number that sorts the insulators of this kind, and its name. Which one it is can change on the way: a magnet has a Chern number."""
    if len(h.axes) == 2 and h.reversal() is not True:
        return number(h.chern), 'chern'
    if len(h.axes) == 2 and h.turn is not None:
        return number(h.z2), 'z2'
    if len(h.axes) == 1:
        return number(h.centre), 'ends' if h.paired else 'centre'
    if len(h.axes) == 3 and h.turn is not None and h.reversal():
        return number(lambda: (h.z2(0) + h.z2(0.5)) % 2), 'strong'
    return None, None


def vary():
    """The gap, and the number that sorts insulators, for every value."""
    axes = [np.linspace(v['from'], v['to'], v['points']) for v in VARY]
    size, rows = int(np.prod([len(a) for a in axes])), []
    for i, values in enumerate(itertools.product(*axes)):
        progress(i, size, 'Going through the values')
        h = make({**OPTIONS, **{v['key']: type(OPTIONS[v['key']])(x) for v, x in zip(VARY, values)}})
        gap = number(h.gap)
        rows.append([gap, *(invariant(h) if gap is not None and gap > h.closed() else (None, None))])
    return {'axes': [a.tolist() for a in axes], **{k: [r[i] for r in rows] for i, k in enumerate(('gap', 'number', 'kind'))}}


def plain(x):
    """Numbers, lists and texts as JSON knows them."""
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [plain(v) for v in x]
    if isinstance(x, (np.generic,)):
        x = x.item()
    if isinstance(x, complex):
        raise TypeError('run() returned a complex number; return its real part or its size.')
    if isinstance(x, float) and not np.isfinite(x):
        return None
    if x is None or isinstance(x, (bool, int, float, str)):
        return x
    raise TypeError(f'run() returned {type(x).__name__}, which has no place on a page: use numbers, texts, lists and arrays')


def checked(out):
    """What run() returned, made plain and with its parts complete."""
    if not isinstance(out, dict) or not set(out) & {'numbers', 'curves', 'tables', 'notes'}:
        raise TypeError("the function must return a dictionary with some of 'numbers', 'curves', 'tables', 'notes'")
    out = plain(out)
    for row in out.get('numbers', []):
        if len(row) not in (2, 3):
            raise TypeError(f'each entry of numbers is [name, value, unit]; this one is {row}')
    for c in out.get('curves', []):
        lines = c['y'] if isinstance(c['y'], dict) else {'': c['y']}
        for name, y in lines.items():
            if len(y) != len(c['x']):
                raise ValueError(f'curve {c.get("title", "")} {name}: {len(c["x"])} values of x but {len(y)} of y')
    return out

if __name__ == '__main__':
    try:
        import own_model                     # the file of the person

        h = make(OPTIONS)
        h.save('model.npz', short='--look' not in sys.argv and h.n > 40)
        out = {}
        if '--look' not in sys.argv:
            if hasattr(own_model, 'results'):
                progress(0, 1, 'Your own results')
                out['own'] = checked(own_model.results(h, OPTIONS))
            if VARY:
                out['vary'] = vary()
        with open('model.json', 'w') as f:
            json.dump(out, f)
    except Exception as e:
        lines = [x.lineno for x in traceback.extract_tb(e.__traceback__) if os.path.basename(x.filename) == 'own_model.py']
        if isinstance(e, SyntaxError):
            lines = [e.lineno]
        with open('problem.json', 'w') as f:
            json.dump({'line': lines[-1] if lines else None, 'kind': type(e).__name__, 'text': str(e)}, f)
        raise
