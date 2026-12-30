"""Files that come through the browser: they wait in a folder of their own until they are opened."""

import os
import re
import secrets
import shutil
import time

from . import config


def folder(session=''):
    if session and not re.fullmatch(r'[0-9a-f]{16}', session):
        raise ValueError('bad upload id')
    return os.path.join(config.WORK, 'uploads', session)


def sweep():
    """Throw away uploads that were never opened."""
    base = folder()
    for s in os.listdir(base) if os.path.isdir(base) else []:
        if time.time() - os.path.getmtime(os.path.join(base, s)) > 86400:
            shutil.rmtree(os.path.join(base, s), ignore_errors=True)


def store(q, stream, size):
    """Store one file of an import. Files dropped together share a session and keep their folders."""
    parts = [re.sub(r'[^\w.+=-]', '_', p) for p in re.split(r'[\\/]', q['name']) if p not in ('', '.', '..')]
    if not parts:
        raise ValueError('a file needs a name')
    session = q.get('session') or secrets.token_hex(8)
    d = folder(session)
    path = os.path.join(d, *parts)
    n = 1
    while os.path.exists(path):  # two files of the same name from different places
        n += 1
        path = os.path.join(d, str(n), *parts)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'wb') as h:
        while size > 0:
            chunk = stream.read(min(size, 1 << 20))
            if not chunk:
                raise ValueError('the upload broke off')
            h.write(chunk)
            size -= len(chunk)
    return {'session': session}
