"""One materials shelf made of several: curated crystals, project materials, structure prototypes, porous frameworks, molecular crystals and
whatever the user adds."""

import json
import os
import re
import time

from . import ROOT, config
from . import structures as S
from .files import write_json

_C = {}
# entries that turned out to be the same crystal as another one: links and runs made with the old name still work
ALIAS = {
    'cur-Mg2Si-fluorite': 'prj-Mg2Si',
    'cur-FeS2-pyrite': 'prj-FeS2pyrite',
    'cur-MoTe2-2H': 'prj-2HMoTe2',
    'por-itq-7': 'por-isv',
}


def _load(name):
    p = os.path.join(ROOT, 'data', name + '.json')
    k = os.path.getmtime(p)
    if name not in _C or _C[name][0] != k:
        with open(p, encoding='utf-8') as f:
            _C[name] = (k, json.load(f))
    return _C[name][1]


def users():
    out = []
    if os.path.isdir(config.USER):
        for f in sorted(os.listdir(config.USER)):
            if f.endswith('.json'):
                try:
                    with open(os.path.join(config.USER, f), encoding='utf-8') as h:
                        out.append(json.load(h))
                except ValueError:
                    pass
    return out


def everything():
    return users() + _load('library') + _load('porous') + _load('molecular')


def brief():
    """The list for browsing: no coordinates."""
    drop = ('atoms', 'cell', 'cellpar', 'sites', 'also')
    return [{k: v for k, v in r.items() if k not in drop} for r in everything()]


def get(i):
    i = ALIAS.get(i, i)
    for r in everything():
        if r['id'] == i or i in r.get('also', ()):
            return r
    raise KeyError(f'no material {i}')


def add(name, at, note='', source='user', extra=None):
    """Save a structure to the user's shelf."""
    info = S.analyse(at)
    i = (
        'usr-'
        + re.sub(r'[^A-Za-z0-9]+', '-', name).strip('-')[:40]
        + '-'
        + format(int(time.time() * 1000) % 36**5, 'x')
    )
    r = dict(
        id=i,
        name=name[:80],
        formula=info['formula'],
        source=source,
        note=note[:400],
        natoms=len(at),
        sg=info.get('spacegroup'),
        sg_symbol=info.get('sg_symbol'),
        added=time.time(),
        **S.to_dict(at),
    )
    r.update(extra or {})
    os.makedirs(config.USER, exist_ok=True)
    write_json(os.path.join(config.USER, i + '.json'), r, indent=None)
    return r


def remove(i):
    if not re.fullmatch(r'usr-[A-Za-z0-9-]+', i):
        raise ValueError('only your own materials can be removed')
    os.remove(os.path.join(config.USER, i + '.json'))


def elemental(el):
    """The elemental crystal of the shelf used as reference energy for an added or removed atom, or None."""
    for r in _load('library'):
        if r['id'].startswith('cur-') and re.fullmatch(el + r'\d*', r['formula']):
            return r
    return None
