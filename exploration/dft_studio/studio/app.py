"""What is different when Studio runs as an app instead of from a terminal (the app itself is put together in the folder app/).

- It says in a file where it answers, so that a second start of the app opens the same Studio.
- It stops by itself once no page has asked for anything for a while and no calculation is running or waiting.
- ABINIT is not inside: the page says so, instead of how to install it from a terminal."""

import contextlib
import os
import shutil
import subprocess
import sys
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


def explain(status):
    """The table of programs, with the reason for one that is missing in the app."""
    if not FOLDER:
        return status
    why = 'Not inside the app. If this computer has it, name its place under "Set program paths by hand".'
    return {k: v if v.get('ok') or v.get('export') else dict(v, why=why) for k, v in status.items()}


def visible(path):
    """A path as the user can open it: on Windows the app lives in a Linux system, whose files the Explorer shows under an address of their own."""
    system = os.environ.get('WSL_DISTRO_NAME')
    return f'\\\\wsl.localhost\\{system}' + path.replace('/', '\\') if FOLDER and system else path


def opener():
    """The program that shows a folder in a window, or None where there is none, as on a cluster."""
    if FOLDER and os.environ.get('WSL_DISTRO_NAME'):
        windows = '/mnt/c/Windows/explorer.exe'
        return windows if os.path.exists(windows) else None
    if sys.platform == 'darwin':
        return shutil.which('open')
    screen = os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY')
    return shutil.which('xdg-open') if screen else None


def show(path):
    """Opens a folder in the file manager of the computer that Studio runs on."""
    program = opener()
    if program is None:
        raise ValueError(
            f'This computer has no file manager that Studio could open. The folder is {visible(path)}'
        )
    subprocess.Popen(
        [program, visible(path)],
        stdin=subprocess.DEVNULL,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    )


def busy():
    """Whether something still needs Studio although nobody is looking."""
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
        while True:
            try:
                if time.monotonic() - _seen > patience and not busy():
                    break
            except OSError:  # a run was deleted while its folder was read; look again next time
                pass
            time.sleep(min(10.0, patience / 5))
        if (read_json(path, {}) or {}).get('pid') == os.getpid():
            with contextlib.suppress(OSError):
                os.remove(path)
        server.shutdown()

    threading.Thread(target=watch, daemon=True).start()
