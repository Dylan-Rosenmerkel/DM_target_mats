"""The local web server behind the interface. Standard library only.

    python -m studio            starts it on http://127.0.0.1:8765 and opens the browser

It listens on this computer only. Every request must name localhost (stops other web sites from reaching it through DNS tricks) and every
request that changes something must carry the token that the page received at start."""

import argparse
import contextlib
import io
import json
import mimetypes
import os
import secrets
import sys
import threading
import time
import traceback
import urllib.parse
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np

from . import (
    HERE,
    app,
    archive,
    cluster,
    config,
    run_list,
    runner,
    server_answers,
    server_downloads,
    server_tools,
    server_uploads,
)

STATIC = os.path.join(HERE, 'static')
TOKEN = secrets.token_urlsafe(24)
MAXBODY = 20_000_000  # bytes accepted in one request
MAXUPLOAD = 50 << 30  # bytes accepted for one file; it goes to the disk
LOCAL = ('localhost', '127.0.0.1', '::1')


def clean(o):
    """The same for JSON: plain numbers and lists, and nothing for what is not finite."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


# ---------------------------------------------------------------- HTTP
class Chunks(io.RawIOBase):
    """A stream whose length is not known before its end, as the body of an answer."""

    def __init__(self, out):
        self.out = out

    def writable(self):
        return True

    def write(self, b):
        if len(b):
            self.out.write(b'%x\r\n%b\r\n' % (len(b), b))
        return len(b)


class Handler(BaseHTTPRequestHandler):
    server_version, protocol_version = 'DFTStudio', 'HTTP/1.1'

    def log_message(self, *a):
        pass

    def _send(self, code, body, kind='application/json', extra=None):
        """body: bytes, or an open file, which is sent piece by piece: it may be larger than the memory."""
        size = len(body) if isinstance(body, bytes) else os.fstat(body.fileno()).st_size
        self.send_response(code)
        self.send_header('Content-Type', kind)
        self.send_header('Content-Length', str(size))
        self.send_header('X-Content-Type-Options', 'nosniff')
        self.send_header('Cache-Control', 'no-store')
        self.send_header('Referrer-Policy', 'no-referrer')
        self.send_header(
            'Content-Security-Policy',
            "default-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; frame-ancestors 'none'",
        )
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command == 'HEAD':
            return
        if isinstance(body, bytes):
            self.wfile.write(body)
            return
        while size > 0:  # the file of a run that is going on may have grown since
            piece = body.read(min(size, 1 << 20))
            if not piece:  # or have been started anew: the browser reports a download that broke off
                self.close_connection = True
                return
            self.wfile.write(piece)
            size -= len(piece)

    def _json(self, o, code=200):
        self._send(code, json.dumps(clean(o), ensure_ascii=False, separators=(',', ':')).encode())

    def _local(self):
        app.seen()
        h = (self.headers.get('Host') or '').rsplit(':', 1)[0].strip('[]')
        if h in LOCAL:
            return True
        self._json({'error': 'only reachable as localhost'}, 403)
        return False

    def _run(self, f):
        try:
            f()
        except ValueError as e:
            self._json({'error': str(e) or type(e).__name__}, 400)
        except KeyError as e:
            self._json({'error': f'missing or unknown: {e}'}, 400)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            self._json({'error': f'{type(e).__name__}: {e}'}, 500)

    def do_GET(self):
        if self._local():
            self._run(self._get)

    do_HEAD = do_GET

    def do_POST(self):
        if not self._local():
            return None
        n = int(self.headers.get('Content-Length') or 0)
        u = urllib.parse.urlparse(self.path)
        if u.path == '/api/upload':
            return self._upload(u, n)
        if n > MAXBODY:
            self.close_connection = True
            return self._json({'error': 'too large'}, 413)
        body = self.rfile.read(n)
        if not secrets.compare_digest(self.headers.get('X-Studio') or '', TOKEN):
            return self._json({'error': 'This page is from an earlier start of Studio. Reload it.'}, 403)

        return self._run(lambda: self._post(body))

    def _upload(self, u, n):
        """One file as the raw body of the request, so that large outputs go to disk without being held in memory."""
        self.close_connection = True  # after a refusal the rest of the body is not worth reading
        if not secrets.compare_digest(self.headers.get('X-Studio') or '', TOKEN):
            return self._json({'error': 'This page is from an earlier start of Studio. Reload it.'}, 403)
        if n > MAXUPLOAD:
            return self._json(
                {'error': 'Files larger than 50 GB: give the folder on this computer instead.'}, 413
            )
        q = {k: v[0] for k, v in urllib.parse.parse_qs(u.query).items()}
        return self._run(lambda: self._json(server_uploads.store(q, self.rfile, n)))

    def _post(self, body):
        p = urllib.parse.urlparse(self.path).path
        q = json.loads(body or b'{}')
        if p.startswith('/api/tools/'):
            return self._json(server_tools.tool(p[11:], q))
        f = server_answers.POST.get(p[5:]) if p.startswith('/api/') else None
        return self._json(f(q)) if f else self._json({'error': 'not found'}, 404)

    def _get(self):
        u = urllib.parse.urlparse(self.path)
        q = {k: v[0] for k, v in urllib.parse.parse_qs(u.query).items()}
        if not u.path.startswith('/api/'):
            return self._static(u.path)
        name = u.path[5:]
        if name == 'boot':
            return self._json({'token': TOKEN, **server_answers.boot()})
        if name in server_answers.GET:
            return self._json(server_answers.GET[name](q))
        if name == 'backup':
            return self._backup()
        if name in server_downloads.DOWNLOAD:
            body, kind, filename = server_downloads.DOWNLOAD[name](q)
            header = {'Content-Disposition': f'attachment; filename="{filename}"'} if filename else None
            with contextlib.nullcontext() if isinstance(body, bytes) else body:
                return self._send(200, body, kind, header)
        return self._json({'error': 'not found'}, 404)

    def _backup(self):
        """A backup can be larger than the memory: it is sent while it is made."""
        self.send_response(200)
        self.send_header('Content-Type', 'application/zip')
        self.send_header('Transfer-Encoding', 'chunked')
        self.send_header('Cache-Control', 'no-store')
        name = time.strftime('DFT-Studio-backup-%Y-%m-%d.zip')
        self.send_header('Content-Disposition', f'attachment; filename="{name}"')
        self.end_headers()
        if self.command == 'HEAD':
            return
        try:
            with io.BufferedWriter(Chunks(self.wfile), 1 << 18) as out:
                archive.write(out)
            self.wfile.write(b'0\r\n\r\n')
        except Exception:  # noqa: BLE001
            self.close_connection = True  # without its last piece the browser reports the download as failed
            traceback.print_exc()

    def _static(self, path):
        f = os.path.normpath(os.path.join(STATIC, path.lstrip('/') or 'index.html'))
        if not f.startswith(STATIC + os.sep) or not os.path.isfile(f):
            return self._json({'error': 'not found'}, 404)
        # on some Windows computers the list of the system calls a script plain text, and a browser refuses such a module
        kind = (
            'text/javascript'
            if f.endswith('.js')
            else mimetypes.guess_type(f)[0] or 'application/octet-stream'
        )
        if kind.startswith('text/') or 'javascript' in kind:
            kind += '; charset=utf-8'
        with open(f, 'rb') as h:
            return self._send(200, h.read(), kind)


class Server(ThreadingHTTPServer):
    daemon_threads = True

    def handle_error(self, request, client_address):
        """A browser that closes a page drops its connections; that is no reason for a traceback in the terminal."""
        if not isinstance(sys.exc_info()[1], ConnectionError):
            super().handle_error(request, client_address)


def ticker(stop):
    while not stop.wait(2.0):
        try:
            runner.tick()
        except Exception:  # noqa: BLE001
            traceback.print_exc()


def follower(stop):
    """Runs on clusters, apart from ticker(): a login can take a while."""
    while not stop.wait(3.0):
        try:
            cluster.follow()
        except Exception:  # noqa: BLE001
            traceback.print_exc()


def warm():
    """Reads the tables and the runs once, so that the first page opens at once."""
    server_answers.boot()
    run_list.listing(examples=True)
    run_list.listing()


def main(argv=None):
    a = argparse.ArgumentParser(prog='python -m studio', description='DFT Studio')
    a.add_argument('--port', type=int, default=8765)
    a.add_argument('--no-browser', action='store_true')
    a.add_argument('--app', metavar='FOLDER', help='started by the app, whose files are in this folder')
    a.add_argument('--version-of-app', default='', help=argparse.SUPPRESS)
    a.add_argument(
        '--patience',
        type=float,
        default=7200,
        help='with --app: stop this many seconds after the last page was closed',
    )
    a = a.parse_args(argv)
    app.FOLDER = os.path.abspath(a.app) if a.app else ''
    os.makedirs(config.JOBS, exist_ok=True)
    server_uploads.sweep()
    server_answers.empty_trash()
    s = None
    for p in range(a.port, a.port + 20):
        try:
            s = Server(('127.0.0.1', p), Handler)
            break
        except OSError:
            continue
    if s is None:
        sys.exit(f'no free port between {a.port} and {a.port + 19}')
    url = f'http://127.0.0.1:{s.server_address[1]}/'
    stop = threading.Event()
    threading.Thread(target=ticker, args=(stop,), daemon=True).start()
    threading.Thread(target=follower, args=(stop,), daemon=True).start()
    threading.Thread(target=warm, daemon=True).start()
    if app.FOLDER:
        app.follow(s, url, a.version_of_app, a.patience)
    e = config.engines()
    print(
        f'DFT Studio is running at {url}\nRuns are kept in {config.WORK}\nEngines: '
        + ', '.join(f'{k} {"ready" if v.get("ok") else "not found"}' for k, v in e.items() if k[0] != '_')
        + '\nPress Ctrl+C to stop the interface. Calculations keep running.',
        flush=True,
    )
    if not a.no_browser:
        threading.Timer(0.6, webbrowser.open, (url,)).start()
    try:
        s.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        stop.set()
        s.server_close()
