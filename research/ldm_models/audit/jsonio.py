"""Locked read-modify-write of a results json, so parallel queue jobs can fill one file (2026-12-15)."""
import fcntl, json, os


def update(path, fn):
    """fn(dict) modifies the loaded dict in place; the file is rewritten under an exclusive lock on path + '.lock'."""
    with open(path + '.lock', 'w') as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        d = json.load(open(path)) if os.path.exists(path) else {}
        fn(d)
        tmp = path + '.tmp'
        json.dump(d, open(tmp, 'w'), indent=1)
        os.replace(tmp, path)
