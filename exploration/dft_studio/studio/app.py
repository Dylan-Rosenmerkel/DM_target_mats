"""What is different when Studio runs as an app instead of from a terminal (the app itself is put together in the folder app/).

- It says in a file where it answers, so that a second start of the app opens the same Studio.
- It stops by itself once no page has asked for anything for a while and no calculation is running or waiting.
- The DFT programs may still be on their way when the window opens: setup() tells the page how far they are."""

import contextlib
import os
import subprocess
import threading
import time

from . import config, runner
from .files import read_json, write_json

FOLDER = ''  # of the app on this computer; empty when Studio was started from a terminal
_seen = time.monotonic()


def seen():
    """A page asked for something."""
    global _seen
    _seen = time.monotonic()


def _alive(pid):
    try:
        os.kill(int(pid), 0)
    except (ProcessLookupError, TypeError, ValueError):
        return False
    except PermissionError:
        pass
    return True


def setup():
    """How far the installation of the programs is, as app/programs.py writes it: {state, part (0..1), text}. None outside the app."""
    if not FOLDER:
        return None
    s = read_json(os.path.join(FOLDER, 'setup.json'), {})
    if s.get('state') == 'running' and not _alive(s.get('pid')):
        s.update(state='failed', text='The installation was interrupted.')
    return {k: s[k] for k in ('state', 'part', 'text') if k in s}


def explain(status):
    """The table of programs, with the true reason for one that is missing in the app."""
    if not FOLDER:
        return status
    why = {
        'running': 'On its way: the app is still setting it up.',
        'failed': 'The installation of the programs did not work. "Try again" is at the foot of the navigation.',
    }.get((setup() or {}).get('state'), 'Not part of the app on this kind of computer.')
    return {k: v if v.get('ok') or v.get('export') else dict(v, why=why) for k, v in status.items()}


def install_again():
    """Starts the installation of the programs once more after it failed. The command stands in setup.json."""
    s = read_json(os.path.join(FOLDER, 'setup.json'), {}) if FOLDER else {}
    if (setup() or {}).get('state') == 'failed' and s.get('command'):
        with open(os.path.join(FOLDER, 'setup.log'), 'ab') as log:
            p = subprocess.Popen(
                s['command'], stdin=subprocess.DEVNULL, stdout=log, stderr=log, start_new_session=True
            )
        write_json(
            os.path.join(FOLDER, 'setup.json'), dict(s, state='running', pid=p.pid, text='Trying again.')
        )
    return setup()


def visible(path):
    """A path as the user can open it: on Windows the app lives in a Linux system, whose files the Explorer shows under an address of their own."""
    system = os.environ.get('WSL_DISTRO_NAME')
    return f'\\\\wsl.localhost\\{system}' + path.replace('/', '\\') if FOLDER and system else path


def busy():
    """Whether something still needs Studio although nobody is looking."""
    if (setup() or {}).get('state') == 'running':
        return True
    if not os.path.isdir(config.JOBS):
        return False
    states = (
        runner.state(d.path)
        for d in os.scandir(config.JOBS)
        if os.path.exists(os.path.join(d.path, 'job.json'))
    )
    return any(s.get('status') in ('running', 'queued') and not s.get('remote') for s in states)


def follow(server, url, version, patience):
    """Writes down where Studio answers, and stops it when it is no longer needed: patience seconds after the last request."""
    path = os.path.join(FOLDER, 'server.json')
    write_json(path, {'url': url, 'pid': os.getpid(), 'version': version})
    seen()

    def watch():
        coming = False
        while True:
            try:
                state = (setup() or {}).get('state')
                if coming and state != 'running':
                    config.engines(refresh=True)  # the programs have arrived: look for them again
                coming = state == 'running'
                if time.monotonic() - _seen > patience and not busy():
                    break
            except OSError:  # a run was deleted while its folder was read; look again next time
                pass
            time.sleep(min(2.0 if coming else 10.0, patience / 5))
        if (read_json(path, {}) or {}).get('pid') == os.getpid():
            with contextlib.suppress(OSError):
                os.remove(path)
        server.shutdown()

    threading.Thread(target=watch, daemon=True).start()
