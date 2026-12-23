"""The results of the Rate Lab that are kept: the last ones, newest first, in rates.json of the work folder.

An entry is {id, created, title, result, setup}: two lines for the list, and the settings of the page, from which it can work out everything again."""

import json
import os
import re
import secrets
import threading
import time

from . import config
from .files import read_json, write_json

MOST = 200
LOCK = threading.Lock()


def _path():
    return os.path.join(config.WORK, 'rates.json')


def _sound(e):
    return (
        isinstance(e, dict)
        and re.fullmatch(r'[0-9a-f]{12}', str(e.get('id')))
        and isinstance(e.get('created'), (int, float))
        and all(isinstance(e.get(k), str) and len(e[k]) <= 300 for k in ('title', 'result'))
        and isinstance(e.get('setup'), dict)
        and isinstance(e['setup'].get('sources'), list)
        and all(isinstance(s, dict) for s in e['setup']['sources'])
    )


def entries():
    L = read_json(_path(), [])
    return [e for e in L if _sound(e)] if isinstance(L, list) else []


def keep(title, result, setup):
    """Add a result. The same settings are not listed twice: the older entry goes."""
    e = {'id': secrets.token_hex(6), 'created': time.time(), 'title': title, 'result': result, 'setup': setup}
    if not _sound(e) or len(json.dumps(setup)) > 1e6:
        raise ValueError('This result cannot be kept.')
    with LOCK:
        write_json(_path(), [e, *(x for x in entries() if x['setup'] != setup)][:MOST], indent=None)
    return e


def forget(i):
    with LOCK:
        write_json(_path(), [e for e in entries() if e['id'] != i], indent=None)


def add(new):
    """Entries from a backup; returns how many were not here yet."""
    with LOCK:
        here = entries()
        known = {e['id'] for e in here}
        new = [e for e in new if _sound(e) and e['id'] not in known]
        write_json(_path(), sorted(here + new, key=lambda e: -e['created'])[:MOST], indent=None)
    return len(new)
