"""The window of the app. start.sh calls it once Python is there.

It makes sure that Studio is running and shows the page: in a window of its own where pywebview is installed (Mac), otherwise in the browser.
Closing the window does not stop calculations. Studio itself ends a few minutes later, once nothing is running or waiting (studio/app.py)."""

import argparse
import contextlib
import glob
import json
import os
import shutil
import signal
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
import webbrowser

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PORT = 8765
WINDOW, BROWSER = (
    300,
    7200,
)  # seconds without a request after which Studio may stop. Browsers put hidden pages to sleep.


def read(path):
    try:
        with open(path, encoding='utf-8') as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def answers(url):
    try:
        with urllib.request.urlopen(url + 'api/awake', timeout=5) as r:
            return r.status == 200
    except (urllib.error.URLError, OSError, ValueError):
        return False


def alive(pid):
    """Whether a process runs. One that this program has started stays in the list of the system after its end, until somebody asks for its result."""
    with contextlib.suppress(OSError, TypeError, ValueError):  # not started by this program
        os.waitpid(int(pid), os.WNOHANG)
    try:
        os.kill(int(pid), 0)
    except (OSError, TypeError, ValueError):
        return False
    return True


def detached(cmd, log):
    """Starts a program that goes on when this one ends."""
    with open(log, 'ab') as out:
        return subprocess.Popen(
            cmd, cwd=ROOT, stdin=subprocess.DEVNULL, stdout=out, stderr=out, start_new_session=True
        )


def server(folder, version, patience):
    """Address of the running Studio; starts one if there is none, or if it is of another version (calculations do not notice that)."""
    path = os.path.join(folder, 'server.json')
    s = read(path)
    if s.get('url') and answers(s['url']):
        if s.get('version') == version:
            return s['url']
        os.kill(int(s['pid']), signal.SIGTERM)
        for n in range(150):
            if not alive(s['pid']):
                break
            if n == 100:  # calculations are programs of their own and go on
                os.kill(int(s['pid']), signal.SIGKILL)
            time.sleep(0.1)
    if os.path.exists(path):
        os.remove(path)
    cmd = [sys.executable, '-m', 'studio', '--no-browser', '--port', str(PORT), '--app', folder]
    p = detached(
        cmd + ['--version-of-app', version, '--patience', str(patience)], os.path.join(folder, 'server.log')
    )
    for _ in range(600):
        s = read(path)
        if s.get('url') and answers(s['url']):
            return s['url']
        if p.poll() is not None:
            break
        time.sleep(0.2)
    raise SystemExit(f'Studio did not start. The details are in {os.path.join(folder, "server.log")}')


def tidy(folder, programs):
    """Removes the programs and copies of earlier versions."""
    keep = {programs, os.path.dirname(os.path.dirname(ROOT))}
    for kind in ('programs-*', 'studio-*'):
        for old in set(glob.glob(os.path.join(folder, kind))) - keep:
            if not in_use(old):
                shutil.rmtree(old, ignore_errors=True)


def in_use(folder):
    """Whether a program of this folder is still running: a calculation that was started before an update."""
    try:
        out = subprocess.run(
            ['ps', '-axww', '-o', 'command='], capture_output=True, text=True, timeout=10
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return True
    return folder in out


def show(url):
    """The page in a window of its own. Returns False where that is not possible."""
    try:
        import webview
        from webview.menu import Menu, MenuAction
    except ImportError:
        return False
    if sys.platform == 'darwin':
        name_the_app()
    webview.settings['ALLOW_DOWNLOADS'] = True
    webview.settings['OPEN_EXTERNAL_LINKS_IN_BROWSER'] = True
    webview.create_window('DFT Studio', url, width=1380, height=900, min_size=(420, 560), text_select=True)
    menu = [Menu('View', [MenuAction('Open in the browser', lambda: webbrowser.open(url))])]

    def awake():
        while True:  # a hidden window asks for nothing
            answers(url)
            time.sleep(60)

    threading.Thread(target=awake, daemon=True).start()
    # not private: the page remembers the theme and what was open last
    try:
        webview.start(menu=menu, private_mode=False)
    except webview.errors.WebViewException as e:
        print(e, file=sys.stderr)
        return False
    return True


def name_the_app():
    """The menu bar of a Mac shows the name of the program, which would be Python."""
    try:
        from Foundation import NSBundle
    except ImportError:
        return
    info = NSBundle.mainBundle().infoDictionary()
    if info is not None:
        info['CFBundleName'] = 'DFT Studio'


def main():
    a = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for name in ('folder', 'programs', 'version'):
        a.add_argument('--' + name, required=True)
    a.add_argument(
        '--server', action='store_true', help='no window: print the address and stay until Studio stops'
    )
    a = a.parse_args()
    os.makedirs(os.environ['DFT_STUDIO_DIR'], exist_ok=True)
    try:
        import webview  # noqa: F401

        own = not a.server
    except ImportError:
        own = False
    url = server(a.folder, a.version, WINDOW if own else BROWSER)
    tidy(a.folder, a.programs)
    print(url, flush=True)
    if a.server:
        pid = read(os.path.join(a.folder, 'server.json')).get('pid')
        while alive(pid):
            time.sleep(2)
    elif not (own and show(url)):
        webbrowser.open(url)


if __name__ == '__main__':
    main()
