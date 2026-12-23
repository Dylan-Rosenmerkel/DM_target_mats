"""Small helpers for reading and writing JSON files."""

import json
import os
import threading
import zlib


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
    with open(tmp, 'w', encoding='utf-8') as f:
        json.dump(value, f, **kw)
    os.replace(tmp, path)


def fingerprint(path):
    """A number that changes with the content of a file. Unlike its date it survives copying and version control."""
    with open(path, 'rb') as f:
        return zlib.crc32(f.read())


def one_line(text):
    """A name that a person typed, for a script or an input file: one line, and nothing that ends or changes a quoted text."""
    return ' '.join(str(text).split()).translate({ord('\\'): '/', ord('"'): '”', ord("'"): '’'})


def read_text(path):
    """The content of a text file, or an empty string when it does not exist."""
    try:
        with open(path, errors='replace') as f:
            return f.read()
    except OSError:
        return ''


def data(name):
    """Content of dft_studio/data/<name>.json."""
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(here, 'data', name + '.json'), encoding='utf-8') as f:
        return json.load(f)
