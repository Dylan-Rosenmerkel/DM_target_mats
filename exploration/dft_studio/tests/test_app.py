"""The app: what goes into it, its start script with made-up programs, and a Studio that ends when nobody needs it."""

import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import time

import pytest

from studio import app

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
APP = os.path.join(ROOT, 'app')
sys.path.insert(0, APP)
import build  # noqa: E402
import lean  # noqa: E402
import window  # noqa: E402

pytestmark = pytest.mark.skipif(os.name != 'posix', reason='the start script is for a Mac and Linux')
PLATFORMS = ('linux-64', 'osx-64', 'osx-arm64')

# stands in for the programs: a python that tells how it was called
FAKE = """#!/bin/sh
case "$1" in
*repack.py) echo "packed $2" >>"$HOME/calls" ;;
*)
    echo "window: $*"
    echo "PATH=$PATH"
    echo "runs in $DFT_STUDIO_DIR, MPI of $OPAL_PREFIX, pseudopotentials of $DFT_STUDIO_PSEUDODOJO"
    ;;
esac
"""


def packed(path, files):
    """An archive like those of lean.py."""
    tree = {
        name: lean.File('test', 0o755 if '/bin/' in '/' + name else 0o644, '', text.encode())
        for name, text in files.items()
    }
    lean.archive((str(path), tree, 1_800_000_000, False))


@pytest.fixture
def bundle(tmp_path):
    """What build.py makes for this kind of computer, with made-up programs."""
    here = tmp_path / 'the app'
    (here / 'programs').mkdir(parents=True)
    system, machine = os.uname().sysname, os.uname().machine
    platform = 'linux-64' if system == 'Linux' else 'osx-arm64' if machine == 'arm64' else 'osx-64'
    (here / 'platform').write_text(platform + '\n')
    (here / 'version').write_text('v1\n')
    (here / 'programs' / 'id').write_text('0123456789\n')
    packed(here / 'programs' / 'python.tar.xz', {'bin/python': FAKE})
    packed(here / 'programs' / 'atoms.tar.xz', {'share/pseudodojo/Si_dojo_SR.upf': 'silicon'})
    packed(here / 'studio.tar.xz', {'exploration/dft_studio/app/window.py': ''})
    shutil.copy(os.path.join(APP, 'start.sh'), here)
    return here


def start(here, home, *args):
    home.mkdir(exist_ok=True)
    env = {'HOME': str(home), 'PATH': '/usr/bin:/bin'}
    return subprocess.run(
        ['sh', str(here / 'start.sh'), *args], env=env, capture_output=True, text=True, timeout=60
    )


def folder_of(home):
    return home / ('Library/DFTStudio' if sys.platform == 'darwin' else '.local/share/dft-studio')


@pytest.mark.parametrize('name', ['home', 'a home'])
def test_first_start_and_second_start(bundle, tmp_path, name):
    home = tmp_path / name
    r = start(bundle, home, '--server')
    assert r.returncode == 0, r.stdout + r.stderr
    folder = folder_of(home)
    programs = f'{folder}/programs-0123456789'
    assert 'first time' in r.stdout
    assert f'window: {folder}/studio-v1/exploration/dft_studio/app/window.py --folder {folder}' in r.stdout
    assert f'--programs {programs} --version v1 --server' in r.stdout
    assert f'PATH={programs}/bin:/usr/bin:/bin' in r.stdout
    assert f'runs in {home}/DFT-Studio, MPI of {programs}, pseudopotentials of {programs}/share' in r.stdout
    assert (folder / 'programs-0123456789/share/pseudodojo/Si_dojo_SR.upf').read_text() == 'silicon'
    assert sorted(p.name for p in folder.iterdir()) == ['programs-0123456789', 'start.log', 'studio-v1']
    r = start(bundle, home)
    assert 'first time' not in r.stdout and 'window:' in r.stdout
    (bundle / 'version').write_text('v2\n')
    r = start(bundle, home)
    assert 'studio-v2' in r.stdout and 'first time' not in r.stdout  # a new Studio keeps the programs
    assert len((home / 'calls').read_text().splitlines()) == 1


def test_the_app_brings_its_own_unpacker(bundle, tmp_path):
    """A bare Linux inside Windows has no xz, and the disk of Windows does not say which files are programs."""
    own = bundle / 'xz' / 'bin' / 'xz'
    own.parent.mkdir(parents=True)
    own.write_text('#!/bin/sh\necho used >>"$HOME/unpacked"\nexec xz "$@"\n')
    own.chmod(0o644)
    home = tmp_path / 'home'
    r = start(bundle, home)
    assert r.returncode == 0 and 'window:' in r.stdout, r.stdout + r.stderr
    assert (home / 'unpacked').read_text().split() == ['used'] * 3
    assert not (folder_of(home) / 'xz').exists()


def test_what_the_user_is_told_when_it_does_not_work(bundle, tmp_path):
    good = (bundle / 'programs' / 'python.tar.xz').read_bytes()
    (bundle / 'programs' / 'python.tar.xz').write_bytes(good[:-40])  # a download that was cut off
    home = tmp_path / 'home'
    r = start(bundle, home)
    log = folder_of(home) / 'start.log'
    assert r.returncode == 1 and 'could not be unpacked' in r.stdout and str(log) in r.stdout
    assert log.read_text() and not (folder_of(home) / 'programs-0123456789').exists()
    (bundle / 'programs' / 'python.tar.xz').write_bytes(good)
    r = start(bundle, home)  # the next try begins from scratch
    assert r.returncode == 0 and 'window:' in r.stdout
    (bundle / 'studio.tar.xz').unlink()
    r = start(bundle, tmp_path / 'other')
    assert r.returncode == 1 and 'Setting up did not work' in r.stdout
    (bundle / 'platform').write_text('sun4u\n')
    r = start(bundle, tmp_path / 'third')
    assert r.returncode == 1 and 'another kind of computer' in r.stdout


def test_the_file_for_linux(bundle, tmp_path, monkeypatch):
    """One file: a script, and behind it the app. It installs itself, and removes itself without touching the runs."""

    def resources(folder, *_):
        shutil.copytree(bundle, folder)

    monkeypatch.setattr(build, 'resources', resources)
    build.linux(str(tmp_path), '', False)
    home = tmp_path / 'a home'
    (home / 'DFT-Studio').mkdir(parents=True)
    env = {'HOME': str(home), 'PATH': '/usr/bin:/bin'}

    def run(*args):
        cmd = ['sh', 'DFT-Studio-Linux.sh', *args]
        return subprocess.run(cmd, cwd=tmp_path, env=env, capture_output=True, text=True, timeout=60)

    r = run()
    assert r.returncode == 0 and 'window:' in r.stdout, r.stdout + r.stderr
    folder, entry = home / '.local/share/dft-studio', home / '.local/share/applications/dft-studio.desktop'
    assert f'Exec=sh "{folder}/app/start.sh"' in entry.read_text() and (folder / 'app/icon.png').exists()

    def packed_programs():
        return list((folder / 'app/programs').glob('*.tar.xz'))

    assert not packed_programs()  # they would take their space twice
    r = start(folder / 'app', home)  # from the menu
    assert r.returncode == 0 and 'window:' in r.stdout
    r = run()  # the same file again, or a newer Studio with the same programs
    assert r.returncode == 0 and 'first time' not in r.stdout and not packed_programs()
    shutil.rmtree(folder / 'programs-0123456789')
    r = start(folder / 'app', home)
    assert r.returncode == 1 and 'Install it again: your runs are kept' in r.stdout
    assert run().returncode == 0
    r = run('--remove')
    assert r.returncode == 0 and not folder.exists() and not entry.exists() and (home / 'DFT-Studio').exists()


def test_what_goes_into_the_app(tmp_path):
    keep = (
        'bin/pw.x lib/libxc.so.15 lib/libaws-c-s3.so.0unstable lib/libxc.15.dylib lib/openmpi/mca_btl_sm.so lib/python3.12/json/decoder.py '
        'lib/python3.12/lib-dynload/_json.cpython-312-darwin.so share/openmpi/help-mpirun.txt ssl/cacert.pem'
    )
    for path in keep.split():
        assert lean.place(path) == path
    assert lean.place('site-packages/ase/io/__init__.py') == 'lib/python3.12/site-packages/ase/io/__init__.py'
    drop = (
        'bin/epw.x include/mpi.h lib/libqe_pw.a lib/pkgconfig/x.pc lib/tcl8.6/init.tcl lib/python3.12/test/a.py share/doc/x '
        'lib/python3.12/site-packages/numpy/linalg/tests/data.txt site-packages/ase/__pycache__/x.cpython-312.pyc '
        'lib/openmpi/mca_accelerator_cuda.so etc/conda/activate.d/x.sh'
    )
    for path in drop.split():
        assert lean.place(path) is None, path
    names = [lean.name_of(row[3]) for row in build.lines('linux-64')]
    out = {n for n in names if lean.LEFT_OUT.fullmatch(n)}
    assert 'matplotlib-base' in out and not out & {
        'gpaw',
        'qe',
        'phonopy',
        'phono3py',
        'python',
        'numpy',
        'openmpi',
        'pip',
        'xz-tools',
    }


def test_libraries_stay_when_something_needs_them(monkeypatch):
    """Through links, also from one library to the next; what is needed and not there is named."""
    wanted = {
        b'\x7fELF pw': ['libmpi.so.40', 'libc.so.6'],
        b'\x7fELF mpi': ['libhwloc.so.15'],
        b'\x7fELF hwloc': ['libm.so.6'],
    }
    monkeypatch.setattr(lean, 'needs', lambda data: wanted[data])

    def f(data=b'', link=''):
        return lean.File('test', 0o755, link, data)

    tree = {
        'bin/pw.x': f(b'\x7fELF pw'),
        'lib/libmpi.so.40': f(link='libmpi.so.40.1'),
        'lib/libmpi.so.40.1': f(b'\x7fELF mpi'),
        'lib/libhwloc.so.15': f(b'\x7fELF hwloc'),
        'lib/libX11.so.6': f(b'\x7fELF x'),
    }
    assert lean.unused_libraries(tree) == ({'lib/libX11.so.6'}, {})
    del tree['lib/libhwloc.so.15']
    assert lean.unused_libraries(tree)[1] == {'libhwloc.so.15': 'lib/libmpi.so.40.1'}
    tree['bin/python'] = f(link='python3.12')
    assert lean.broken_links(tree) == {'bin/python'}


def test_a_program_that_points_to_one_that_was_left_out_stops_the_build(monkeypatch):
    """bin/mpirun of ABINIT's MPI is a link. Without what it points to, the starter of the other MPI would run separate copies."""
    files = {'bin/mpirun': lean.File('mpich', 0o755, 'mpiexec.new', b'')}
    monkeypatch.setattr(lean, 'collect', lambda name, package: files)
    with pytest.raises(SystemExit, match=r'mpiexec\.new, by bin/mpirun'):
        lean.lean({'mpich': 'mpich.conda'})


def test_tables_of_the_atoms_arrive_as_they_left(tmp_path):
    setups = 'lib/python3.12/site-packages/gpaw_data/setups/'
    tree = {
        setups + 'Si.PBE.gz': lean.File('gpaw-data', 0o644, '', gzip.compress(b'silicon')),
        setups + 'phi.txt': lean.File('', 0o644, '', b''),
    }
    plain = lean.plain_setups(tree)
    assert plain[setups + 'Si.PBE'].data == b'silicon' and len(plain) == 2
    for path, f in plain.items():
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / path).write_bytes(f.data)
    subprocess.run([sys.executable, os.path.join(APP, 'repack.py'), str(tmp_path)], check=True)
    assert sorted(os.listdir(tmp_path / setups)) == ['Si.PBE.gz', 'phi.txt']
    assert gzip.decompress((tmp_path / setups / 'Si.PBE.gz').read_bytes()) == b'silicon'


def test_a_program_that_is_not_in_the_app(monkeypatch):
    status = {
        'abinit': {'ok': False, 'why': 'install it'},
        'qe': {'ok': True},
        'vasp': {'ok': False, 'export': True, 'why': 'licence'},
    }
    assert app.explain(status) == status  # not an app
    monkeypatch.setattr(app, 'FOLDER', '/somewhere')
    said = app.explain(status)
    assert (
        'Not inside the app' in said['abinit']['why']
        and said['qe'] == {'ok': True}
        and said['vasp']['why'] == 'licence'
    )


def serve(folder, runs, patience):
    env = dict(os.environ, DFT_STUDIO_DIR=str(runs), PYTHONPATH=ROOT)
    cmd = [sys.executable, '-m', 'studio', '--no-browser', '--port', '18765', '--app', str(folder)]
    p = subprocess.Popen([*cmd, '--patience', str(patience)], env=env, cwd=ROOT, stdout=subprocess.DEVNULL)
    for _ in range(300):
        if (folder / 'server.json').exists():
            break
        time.sleep(0.1)
    return p


def test_the_start_program_notices_the_end_of_studio():
    """On Windows it holds the Linux system: that would run on for ever."""
    p = subprocess.Popen([sys.executable, '-c', 'input()'], stdin=subprocess.PIPE)
    assert window.alive(p.pid)
    p.stdin.close()
    for _ in range(100):
        if not window.alive(p.pid):
            break
        time.sleep(0.05)
    assert not window.alive(p.pid) and window.alive(os.getpid())
    assert not window.alive(None)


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


def test_lock_files():
    for platform in PLATFORMS:
        rows = build.lines(platform)
        for kind, size, digest, url in rows:
            assert kind in ('programs', 'abinit') and size > 0
            assert re.fullmatch('[0-9a-f]{64}', digest)
            assert re.fullmatch(
                rf'https://conda\.anaconda\.org/conda-forge/({platform}|noarch)/\S+\.conda', url
            )
        names = {lean.name_of(url) for kind, _, _, url in rows if kind == 'programs'}
        assert names >= {
            'python',
            'numpy',
            'scipy',
            'ase',
            'spglib',
            'pip',
            'gpaw',
            'qe',
            'wannier90',
            'openmpi',
        }
        assert (
            names >= {'phonopy', 'phono3py', 'dftd3-python', 'xz-tools', 'ca-certificates'}
            and 'icu' not in names
        )
        assert ('abinit' in {lean.name_of(r[3]) for r in rows}) == (platform != 'osx-arm64')


def test_the_copy_in_the_app_is_complete(tmp_path):
    """Studio starts from the files that go into the app, away from the repository."""
    for path, f in build.source()[0].items():
        (tmp_path / 'source' / path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / 'source' / path).write_bytes(f.data)
        os.utime(tmp_path / 'source' / path, (0, 0))  # archives may carry no dates
    code = (
        'import json, os; from studio import server_answers; b = server_answers.boot(); s = server_answers.speed(); '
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
