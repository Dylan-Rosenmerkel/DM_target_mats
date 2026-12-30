"""What people add themselves: functionals, interactions of dark matter, Hamiltonians, and calculations.

Each one is a single file in the folder `own` next to the runs, so it can be copied to a colleague, kept under version control or deleted by
hand. Studio reads the folder every time it needs the list: nothing has to be restarted.

    own/functionals/own-NAME.json       see functional() in own_functionals.py
    own/models/own-NAME.json            see model() in interactions.py
    own/calculations/own_NAME.py        see own_calculations.py
    own/hamiltonians/own_NAME.py        see own_hamiltonians.py
"""

import json
import os
import re

from . import config
from .files import write_json

FOLDERS = {
    'functional': 'functionals',
    'model': 'models',
    'calculation': 'calculations',
    'hamiltonian': 'hamiltonians',
}
PROGRAMS = ('calculation', 'hamiltonian')  # kinds that are Python files, the others are numbers and text


def ending(kind):
    return '.py' if kind in PROGRAMS else '.json'


def folder(kind):
    return os.path.join(config.WORK, 'own', FOLDERS[kind])


def slug(name):
    """'My force!' -> 'own-my-force'."""
    s = re.sub(r'[^a-z0-9]+', '-', name.lower()).strip('-')[:40].strip('-')
    if not s:
        raise ValueError('The name needs at least one letter or number.')
    return 'own-' + s


def path(kind, i, ending='.json'):
    if not re.fullmatch(r'own[-_][a-z0-9_-]{1,60}', i):
        raise ValueError('This is not one of your own entries.')
    return os.path.join(folder(kind), i + ending)


def entries(kind):
    """(entries of a kind that is stored as numbers and text, by name; {file name: reason} for files that cannot be used). Every file is
    checked as if it had just been typed in: it can come from somebody else."""
    d, check = folder(kind), _kinds()[kind][0]
    good, bad = [], {}
    for name in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if name.startswith('own-') and name.endswith('.json'):
            try:
                with open(os.path.join(d, name), encoding='utf-8') as f:
                    r = json.load(f)
            except (ValueError, OSError) as e:
                bad[name] = f'It cannot be read: {e}'
                continue
            try:
                good.append(dict(check(r), id=name[:-5], own=True))
            except ValueError as e:
                bad[name] = str(e)
            except (AttributeError, KeyError, TypeError, IndexError):
                bad[name] = 'It is not a file that Studio wrote.'
    return sorted(good, key=lambda r: r['name'].lower()), bad


def records(kind):
    return entries(kind)[0]


def store(kind, record, replaces=None):
    """Write a checked record and return it with its id. replaces: id of the entry that was edited."""
    i = slug(record['name'])
    if i != replaces and os.path.exists(path(kind, i)):
        raise ValueError('You already have an entry with this name. Choose another one, or edit the old one.')
    os.makedirs(folder(kind), exist_ok=True)
    write_json(path(kind, i), {k: v for k, v in record.items() if k not in ('id', 'own')})
    if replaces and replaces != i:
        remove(kind, replaces)
    return dict(record, id=i, own=True)


def remove(kind, i, ending='.json'):
    p = path(kind, i, ending)
    if os.path.exists(p):
        os.remove(p)


def text(record):
    """The file of an entry, to give to somebody else."""
    return (
        json.dumps({k: v for k, v in record.items() if k not in ('id', 'own')}, indent=1, ensure_ascii=False)
        + '\n'
    )


# ---------------------------------------------------------------- what the page asks for
def _kinds():
    from . import interactions, own_calculations, own_functionals, own_hamiltonians

    return {
        'functional': (own_functionals.define, own_functionals.check),
        'model': (interactions.model, interactions.check_for_page),
        'calculation': (own_calculations.read, own_calculations.read),
        'hamiltonian': (own_hamiltonians.read, own_hamiltonians.read),
    }


def _kind(q):
    if q.get('kind') not in FOLDERS:
        raise ValueError('Unknown kind of entry.')
    return q['kind']


def menus():
    """The lists that change when an entry is added or removed."""
    from . import dm, methods, own_calculations, own_hamiltonians

    good, bad = own_calculations.goals()
    hamiltonians, unreadable = own_hamiltonians.entries()
    bad.update(unreadable)
    for kind in ('functional', 'model'):
        bad.update(entries(kind)[1])
    return {
        'functionals': methods.functionals(),
        'models': dm.models(),
        'goals': methods.GOALS + good,
        'hamiltonians': hamiltonians,
        'broken': bad,
    }


def preview(q):
    """What an entry would do, before it is saved. Raises ValueError with the reason when it cannot be used."""
    kind = _kind(q)
    return _kinds()[kind][1](q['entry'])


def save(q):
    """Store an entry; replaces: the one it was made from. Returns its id and the new menus."""
    kind, old = _kind(q), q.get('replaces')
    if kind in PROGRAMS:
        from . import own_calculations, own_hamiltonians

        module = own_calculations if kind == 'calculation' else own_hamiltonians
        i = module.store(q['entry'], old)['id']
    else:
        i = store(kind, _kinds()[kind][0](q['entry']), old)['id']
    return {'id': i, **menus()}


def delete(q):
    kind = _kind(q)
    remove(kind, q['id'], ending(kind))
    return menus()


def source(q):
    """The file of an entry as text, to edit, copy or give away, and where it is."""
    from . import own_calculations, own_hamiltonians

    kind = _kind(q)
    if kind == 'calculation' and q['id'].startswith(own_calculations.STUDIO):
        return {'text': own_calculations.text(q['id']), 'path': None}
    if kind == 'hamiltonian' and not q['id'].startswith('own_'):  # one that comes with Studio
        return {'text': own_hamiltonians.text(q['id']), 'path': None}
    p = path(kind, q['id'], ending(kind))
    if not os.path.exists(p):
        raise ValueError('This entry does not exist any more.')
    with open(p, encoding='utf-8') as f:
        return {'text': f.read(), 'path': p}


def template(q):
    """The file that a new calculation or Hamiltonian starts from."""
    from . import own_calculations, own_hamiltonians

    if q.get('kind') == 'hamiltonian':
        return {'text': own_hamiltonians.TEMPLATE[int(q.get('base') == '1')]}
    start = 'heat_of_electrons' if q.get('earlier') == '1' else 'gap_under_strain'
    return {'text': own_calculations.text(own_calculations.STUDIO + start)}
