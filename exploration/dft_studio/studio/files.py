"""Small helpers for reading and writing JSON files."""

import contextlib
import json
import os
import threading
import zlib

from . import config


def read_json(path, default=None):
    """The content of a JSON file, or `default` when it is missing or unreadable (for example half written)."""
    try:
        with open(path, encoding='utf-8') as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def write_json(path, value, **kw):
    """Write a JSON file in one step: other programs see the old or the new content, never a part of it."""
    tmp = f'{path}.{os.getpid()}-{threading.get_ident()}.tmp'
    kw.setdefault('indent', 1)
    try:
        with open(tmp, 'w', encoding='utf-8') as f:
            json.dump(value, f, **kw)
        os.replace(tmp, path)
    except BaseException:  # a full disk, a value that JSON does not know
        with contextlib.suppress(OSError):
            os.remove(tmp)
        raise


def fingerprint(path):
    """A number that changes with the content of a file. Unlike its date it survives copying and version control."""
    with open(path, 'rb') as f:
        return zlib.crc32(f.read())


def stored(folder, name, version, make):
    """What make() returns, a dict, worked out once for each `version` of its source and then kept in the folder of the run.

    The examples are a part of the program, which must not change itself (macOS no longer starts an app that did): what is not yet there is kept
    in the work folder instead. data/refresh_examples.py brings the examples up to date."""
    places = [os.path.join(folder, name)]
    if os.path.dirname(os.path.abspath(folder)) == config.EXAMPLES:
        places.append(os.path.join(config.WORK, 'examples', os.path.basename(folder), name))
    for path in places:
        old = read_json(path)
        if isinstance(old, dict) and old.get('version') == version:
            return old
    out = dict(make(), version=version)
    with contextlib.suppress(OSError):  # without a place to keep it, it is worked out again next time
        os.makedirs(os.path.dirname(path), exist_ok=True)
        write_json(path, out, indent=None, separators=(',', ':'))
    return out


def one_line(text):
    """A name that a person typed, for a script or an input file: one line, and nothing that ends or changes a quoted text."""
    return ' '.join(str(text).split()).translate({ord('\\'): '/', ord('"'): '”', ord("'"): '’'})


def sentence(name):
    """A title inside a sentence: 'Band structure' -> 'band structure', but 'TDDFT ...' and names of people stay."""
    keep = not name[1:2].islower() or name.startswith('Migdal')
    return name if keep else name[:1].lower() + name[1:]


def read_text(path):
    """The content of a text file, or an empty string when it does not exist."""
    try:
        with open(path, encoding='utf-8', errors='replace') as f:
            return f.read()
    except OSError:
        return ''


def data(name):
    """Content of dft_studio/data/<name>.json."""
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(here, 'data', name + '.json'), encoding='utf-8') as f:
        return json.load(f)
