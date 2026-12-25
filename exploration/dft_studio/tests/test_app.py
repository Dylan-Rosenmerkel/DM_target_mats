"""The app: its start script with a made-up installer, the installation of the programs, and a Studio that ends when nobody needs it."""

import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import threading
import time
from types import SimpleNamespace

import pytest

from studio import app, config
from studio.files import read_json

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
APP = os.path.join(ROOT, 'app')
sys.path.insert(0, APP)
import build  # noqa: E402
import programs  # noqa: E402

pytestmark = pytest.mark.skipif(os.name != 'posix', reason='the start script is for a Mac and Linux')
PLATFORMS = ('linux-64', 'osx-64', 'osx-arm64')

# stands in for micromamba: "installs" by writing the file that a package leaves behind, and a python that tells how it was called
FAKE = """#!/bin/sh
echo "$@" >>"$CALLS"
while [ $# -gt 0 ]; do
    case "$1" in
    -p) target=$2; shift ;;
    -f) list=$2; shift ;;
    esac
    shift
done
[ -z "${FAIL:-}" ] || { echo "no route to host"; exit 1; }
mkdir -p "$target/bin" "$target/conda-meta"
for p in $(grep ^http "$list"); do
    name=$(basename "${p%%#*}" .conda)
    touch "$target/conda-meta/$name.json"
done
touch "$target/bin/pw.x" "$target/bin/ph.x" "$target/bin/wannier90.x" "$target/bin/mpirun"
printf '#!/bin/sh\\necho "window: $*"\\necho "PATH=$PATH"\\necho "runs in $DFT_STUDIO_DIR"\\n' >"$target/bin/python"
chmod +x "$target/bin/python"
"""


@pytest.fixture
def bundle(tmp_path):
    """What build.py makes for this kind of computer, with the made-up installer and two packages."""
    here = tmp_path / 'dft-studio'
    platform = next(p for p in PLATFORMS if p.startswith('osx' if sys.platform == 'darwin' else 'linux'))
    for p in PLATFORMS:
        locks = here / 'locks' / p
        (locks / 'pseudodojo').mkdir(parents=True)
        (locks / 'pseudodojo' / 'Si_dojo_SR.upf').write_text('silicon')
        (locks / 'id').write_text('0123456789\n')
        for part, names in (('start', ['python-3']), ('programs', ['gpaw-26', 'qe-7'])):
            urls = [f'https://example.org/noarch/{n}.conda' for n in names]
            (locks / f'{part}.lock').write_text('@EXPLICIT\n' + ''.join(f'{u}#sha256:00\n' for u in urls))
            (locks / f'{part}.sizes').write_text('100\n' * len(names))
        tool = here / 'bin' / f'micromamba-{p}'
        tool.parent.mkdir(exist_ok=True)
        tool.write_text(FAKE)
    (here / 'source' / 'exploration' / 'dft_studio').mkdir(parents=True)
    (here / 'version').write_text('v1\n')
    shutil.copy(os.path.join(APP, 'start.sh'), here)
    return here, platform


def start(bundle, home, **env):
    home.mkdir(exist_ok=True)
    env = {'HOME': str(home), 'PATH': '/usr/bin:/bin', 'CALLS': str(home / 'calls'), **env}
    r = subprocess.run(['sh', str(bundle / 'start.sh')], env=env, capture_output=True, text=True, timeout=60)
    calls = (home / 'calls').read_text().splitlines() if (home / 'calls').exists() else []
    return r, calls


def folder_of(home):
    return home / ('Library/DFTStudio' if sys.platform == 'darwin' else '.local/share/dft-studio')


def test_first_start_and_second_start(bundle, tmp_path):
    here, _ = bundle
    home = tmp_path / 'home'
    r, calls = start(here, home)
    assert r.returncode == 0, r.stdout + r.stderr
    folder = folder_of(home)
    assert 'first time' in r.stdout
    assert f'window: {folder}/studio-v1/exploration/dft_studio/app/window.py --folder {folder}' in r.stdout
    assert f'PATH={folder}/programs-0123456789/bin:/usr/bin:/bin' in r.stdout
    assert f'runs in {home}/DFT-Studio' in r.stdout
    assert len(calls) == 1 and calls[0].startswith('create') and '--offline' not in calls[0]
    assert not (folder / 'starting').exists()
    r, calls = start(here, home)
    assert 'first time' not in r.stdout and 'window:' in r.stdout
    assert len(calls) == 1  # nothing is installed twice
    (here / 'version').write_text('v2\n')
    r, calls = start(here, home)
    assert 'studio-v2' in r.stdout and len(calls) == 1  # a new Studio keeps the programs


def test_the_full_edition_never_asks_the_network(bundle, tmp_path):
    here, _ = bundle
    (here / 'packages').mkdir()
    (here / 'packages' / 'python-3.conda').write_text('')
    r, calls = start(here, tmp_path / 'home')
    assert r.returncode == 0 and '--offline' in calls[0]
    folder = folder_of(tmp_path / 'home')
    assert (folder / 'packages' / 'python-3.conda').exists()
    assert (folder / 'installer-0123456789' / 'pseudodojo' / 'Si_dojo_SR.upf').exists()


def test_what_the_user_is_told_when_it_does_not_work(bundle, tmp_path):
    here, platform = bundle
    r, _ = start(here, tmp_path / 'home', FAIL='1')
    assert r.returncode == 1 and 'Without the network only the full edition' in r.stdout
    log = folder_of(tmp_path / 'home') / 'start.log'
    assert str(log) in r.stdout and 'no route to host' in log.read_text()
    r, _ = start(here, tmp_path / 'home')  # the next try begins from scratch
    assert r.returncode == 0 and 'window:' in r.stdout
    r, _ = start(here, tmp_path / 'a home')
    assert r.returncode == 1 and 'contains a space' in r.stdout
    shutil.rmtree(here / 'source')
    r, _ = start(here, tmp_path / 'other')
    assert r.returncode == 1 and 'Setting up did not work' in r.stdout
    shutil.rmtree(here / 'locks' / platform)
    r, _ = start(here, tmp_path / 'third')
    assert r.returncode == 1 and 'another kind of computer' in r.stdout


@pytest.fixture
def installation(bundle, tmp_path, monkeypatch):
    here, platform = bundle
    home = tmp_path / 'home'
    assert start(here, home)[0].returncode == 0
    folder = folder_of(home)
    monkeypatch.setenv('CALLS', str(home / 'calls'))
    monkeypatch.setattr(config, 'WORK', str(tmp_path / 'runs'))
    monkeypatch.setattr(programs, 'WAIT', 0.01)
    # start.sh has put a made-up python there; the rest is what it hands over
    return programs.Installation(
        str(folder), str(folder / 'installer-0123456789'), str(folder / 'programs-0123456789')
    )


def test_programs_arrive_and_the_downloads_go(installation):
    i = installation
    assert i.part() == 0  # Python was there before and is not on these lists
    assert i.run() == 0
    s = read_json(os.path.join(i.folder, 'setup.json'))
    assert (s['state'], s['part']) == ('done', 1.0)
    assert os.path.exists(os.path.join(i.programs, 'complete')) and not os.path.exists(i.packages)
    assert os.listdir(os.path.join(config.WORK, 'pseudodojo')) == ['Si_dojo_SR.upf']


def test_programs_that_do_not_arrive(installation, monkeypatch):
    monkeypatch.setenv('FAIL', '1')
    i = installation
    calls = pathlib.Path(os.environ['CALLS'])
    calls.write_text('')
    assert i.run() == 1
    assert len(calls.read_text().splitlines()) == programs.TRIES
    monkeypatch.setattr(app, 'FOLDER', i.folder)
    s = app.setup()
    assert s['state'] == 'failed' and 'connection to the internet' in s['text']
    assert not os.path.exists(os.path.join(i.programs, 'complete'))


def test_the_share_that_is_done_counts_the_downloads(installation):
    i = installation
    d = os.path.join(i.packages, 'https', 'example.org', 'noarch')
    os.makedirs(d)
    with open(os.path.join(d, 'gpaw-26.conda'), 'wb') as f:
        f.write(b'0' * 100)
    with open(os.path.join(d, 'qe-7.conda.part'), 'wb') as f:
        f.write(b'0' * 50)
    assert i.part() == pytest.approx(0.85 * 0.75)


def test_an_interrupted_installation_is_noticed(tmp_path, monkeypatch):
    assert app.setup() is None  # not an app
    assert app.explain({'qe': {'ok': False, 'why': 'install it'}})['qe']['why'] == 'install it'
    monkeypatch.setattr(app, 'FOLDER', str(tmp_path))
    p = subprocess.Popen([sys.executable, '-c', 'pass'])
    p.wait()
    state = {'state': 'running', 'pid': os.getpid(), 'part': 0.4, 'text': 'ABINIT'}
    (tmp_path / 'setup.json').write_text(json.dumps(state))
    assert app.setup() == {'state': 'running', 'part': 0.4, 'text': 'ABINIT'}
    assert 'On its way' in app.explain({'qe': {'ok': False, 'why': 'install it'}})['qe']['why']
    (tmp_path / 'setup.json').write_text(json.dumps({**state, 'pid': p.pid}))
    assert app.setup()['state'] == 'failed'


def serve(folder, runs, patience):
    env = dict(os.environ, DFT_STUDIO_DIR=str(runs), PYTHONPATH=ROOT)
    cmd = [sys.executable, '-m', 'studio', '--no-browser', '--port', '18765', '--app', str(folder)]
    p = subprocess.Popen([*cmd, '--patience', str(patience)], env=env, cwd=ROOT, stdout=subprocess.DEVNULL)
    for _ in range(300):
        if (folder / 'server.json').exists():
            break
        time.sleep(0.1)
    return p


def test_studio_ends_when_nobody_needs_it(tmp_path):
    p = serve(tmp_path, tmp_path / 'runs', 0.5)
    try:
        assert p.wait(60) == 0
        assert not (tmp_path / 'server.json').exists()
        run = tmp_path / 'runs' / 'jobs' / '1224-000000-Si-scf'
        run.mkdir(parents=True)
        (run / 'job.json').write_text('{}')
        # a run on this computer, whose program is this test
        (run / 'state.json').write_text(
            json.dumps({'status': 'running', 'pid': None, 'started': time.time() + 1e6})
        )
        p = serve(tmp_path, tmp_path / 'runs', 0.5)
        time.sleep(4)
        assert p.poll() is None  # a calculation goes on: Studio stays
        (run / 'state.json').write_text(json.dumps({'status': 'done'}))
        assert p.wait(60) == 0
    finally:
        p.kill()


def test_the_programs_are_looked_for_when_they_have_arrived(tmp_path, monkeypatch):
    """Also when no page is open at that moment: otherwise Studio would go on saying that there are none."""
    asked = []
    monkeypatch.setattr(app, 'FOLDER', str(tmp_path))
    monkeypatch.setattr(config, 'JOBS', str(tmp_path / 'jobs'))
    monkeypatch.setattr(config, 'engines', lambda refresh=False: asked.append(refresh))
    state = {'state': 'running', 'pid': os.getpid(), 'part': 0.4, 'text': ''}
    (tmp_path / 'setup.json').write_text(json.dumps(state))
    ended = threading.Event()
    app.follow(SimpleNamespace(shutdown=ended.set), 'http://127.0.0.1:1/', '', 0.3)
    assert not ended.wait(1) and asked == []
    (tmp_path / 'setup.json').write_text(json.dumps({**state, 'state': 'done'}))
    assert ended.wait(5) and asked == [True]


def test_lock_files():
    for platform in PLATFORMS:
        rows = build.lines(platform)
        for kind, size, digest, url in rows:
            assert kind in ('start', 'programs', 'abinit') and size > 0
            assert re.fullmatch('[0-9a-f]{64}', digest)
            assert re.fullmatch(
                rf'https://conda\.anaconda\.org/conda-forge/({platform}|noarch)/\S+\.conda', url
            )
        first = ' '.join(url for kind, _, _, url in rows if kind == 'start')
        later = ' '.join(url for kind, _, _, url in rows if kind == 'programs')
        assert all(f'/{n}-' in first for n in ('python', 'numpy', 'scipy', 'ase', 'spglib', 'pip'))
        assert all(
            f'/{n}-' in later for n in ('gpaw', 'qe', 'wannier90', 'openmpi', 'phonopy', 'dftd3-python')
        )
        assert ('abinit-' in ' '.join(r[3] for r in rows)) == (platform != 'osx-arm64')


def test_the_copy_in_the_app_is_complete(tmp_path):
    """Studio starts from the files that go into the app, away from the repository."""
    build.source(str(tmp_path / 'source'))
    code = (
        'import json, os; from studio import server; b = server.boot(); s = server.speed(); '
        'print(json.dumps([len(b["materials"]), len(b["examples"]), len(b["packages"]), len(s)]), flush=True); '
        'os._exit(0)'  # as Studio ends: a thread in the background may still be inside a compiled library
    )
    env = dict(os.environ, DFT_STUDIO_DIR=str(tmp_path / 'runs'))
    env.pop('PYTHONPATH', None)
    out = [
        subprocess.run(
            [sys.executable, '-c', code], cwd=d, env=env, capture_output=True, text=True, timeout=240
        )
        for d in (tmp_path / 'source' / 'exploration' / 'dft_studio', ROOT)
    ]
    assert out[0].returncode == 0, out[0].stderr[-2000:]
    assert out[0].stdout == out[1].stdout
