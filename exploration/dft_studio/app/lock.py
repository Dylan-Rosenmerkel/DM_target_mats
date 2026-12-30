"""Chooses the exact packages that the app is made of and writes them down, one file for each kind of computer (locks/).

    python app/lock.py                 all of them
    python app/lock.py osx-arm64       one
    python app/lock.py tools           what draws the window on a Mac, and the bare Linux for Windows

Every line is one package: the part of the app it belongs to, its size, its checksum and its address. ABINIT cannot live with the others
(it needs an older HDF5 and another MPI) and is a part of its own. lean.py then takes out of the packages what Studio uses.
Needs micromamba on the PATH, or $MAMBA_EXE."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
PROGRAMS = ['python=3.12', 'numpy', 'scipy', 'ase', 'spglib', 'pip', 'ca-certificates', 'xz']
PROGRAMS += [
    'gpaw=26.11.*=*openmpi*',
    'qe=7.6',
    'wannier90',
    'openmpi',
    'phonopy',
    'phono3py',
    'dftd3-python',
]
ABINIT = ['abinit=10']
HAS_ABINIT = ('linux-64', 'osx-64')  # conda-forge has none for Apple's own chips
SYSTEM = {
    'linux-64': {'CONDA_OVERRIDE_GLIBC': '2.28'},
    'osx-64': {'CONDA_OVERRIDE_OSX': '13.0'},
    'osx-arm64': {'CONDA_OVERRIDE_OSX': '13.0'},
}
UBUNTU = '24.04.5'  # supported until 2029
UBUNTU_BASE = 'https://cdimage.ubuntu.com/ubuntu-base/releases/24.04/release/'
# conda-forge has no pywebview for the Mac, PyPI has
WINDOW = {
    'pywebview': '6.2.1',
    'proxy_tools': '0.1.0',
    'bottle': '0.13.5',
    'pyobjc-core': '13.1',
    'pyobjc-framework-Cocoa': '13.1',
    'pyobjc-framework-Quartz': '13.1',
    'pyobjc-framework-Security': '13.1',
    'pyobjc-framework-WebKit': '13.1',
    'pyobjc-framework-UniformTypeIdentifiers': '13.1',
}


def micromamba():
    exe = os.environ.get('MAMBA_EXE') or shutil.which('micromamba')
    if not exe:
        sys.exit('micromamba was not found: put it on the PATH, or set MAMBA_EXE.')
    return exe


def solve(platform, specs):
    """The packages that conda-forge would install, as micromamba lists them."""
    with tempfile.TemporaryDirectory() as d:
        cmd = [micromamba(), 'create', '--dry-run', '--json', '-y', '--no-rc', '--override-channels']
        cmd += ['-c', 'conda-forge', '--platform', platform, '-p', os.path.join(d, 'none')]
        # nothing of this computer may count as already there
        env = dict(os.environ, CONDA_PKGS_DIRS=os.path.join(d, 'packages'), **SYSTEM[platform])
        r = subprocess.run(cmd + specs, capture_output=True, text=True, env=env)
    found = json.loads(r.stdout) if r.stdout.strip().startswith('{') else {}
    if not found.get('success'):
        sys.exit(f'{platform}: no solution.\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}')
    return found['actions']['FETCH']


def search(platform, name):
    """Every package of that name, the newest version and build last."""
    cmd = [micromamba(), 'search', name, '--platform', platform, '--json']
    cmd += ['-c', 'conda-forge', '--override-channels', '--no-rc']
    found = json.loads(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout)
    return sorted(found['result']['pkgs'], key=lambda p: p['timestamp'])


def without_icu(platform, packages):
    """libxml2 comes with or without ICU, 40 MB of tables of characters for a library that only reads the list of the processors here.
    Returns what to ask for to get it without, or None if that is so already."""
    if not any(p['name'] == 'icu' for p in packages):
        return None
    version = next(p['version'] for p in packages if p['name'] == 'libxml2-16')
    p = next(
        p
        for p in reversed(search(platform, 'libxml2-16'))
        if p['version'] == version and not any(d.startswith('icu ') for d in p['depends'])
    )
    return f'libxml2-16={version}={p["build"]}'


def write(platform):
    parts = {'programs': solve(platform, PROGRAMS)}
    lighter = without_icu(platform, parts['programs'])
    if lighter:
        parts['programs'] = solve(platform, [*PROGRAMS, lighter])
    if platform in HAS_ABINIT:
        parts['abinit'] = solve(platform, ABINIT)
    with open(os.path.join(HERE, 'locks', platform + '.txt'), 'w', encoding='utf-8') as f:
        for part, L in parts.items():
            f.writelines(f'{part} {p["size"]} {p["sha256"]} {p["url"]}\n' for p in L)
    print(
        platform,
        *(f'{k}: {len(L)} packages, {sum(p["size"] for p in L) / 1e6:.0f} MB' for k, L in parts.items()),
        sep='\n  ',
    )


def write_tools():
    rows = []
    for name, version in WINDOW.items():
        with urllib.request.urlopen(f'https://pypi.org/pypi/{name}/{version}/json', timeout=60) as r:
            files = json.load(r)['urls']

        def suits(f):
            n = f['filename']
            return n.endswith('none-any.whl') or ('cp312-cp312-macosx' in n and 'universal2' in n)

        f = next((f for f in files if suits(f)), None) or next(
            f for f in files if f['packagetype'] == 'sdist'
        )
        rows.append(f'window-mac {f["size"]} {f["digests"]["sha256"]} {f["url"]}')
    file = f'ubuntu-base-{UBUNTU}-base-amd64.tar.gz'
    with urllib.request.urlopen(UBUNTU_BASE + 'SHA256SUMS', timeout=60) as r:
        digest = next(x.split()[0] for x in r.read().decode().splitlines() if x.endswith(file))
    ask = urllib.request.Request(UBUNTU_BASE + file, method='HEAD')
    with urllib.request.urlopen(ask, timeout=60) as r:
        rows.append(f'linux-system {r.headers["Content-Length"]} {digest} {UBUNTU_BASE + file}')
    with open(os.path.join(HERE, 'locks', 'tools.txt'), 'w', encoding='utf-8') as f:
        f.write('\n'.join(rows) + '\n')
    print('tools:', len(rows), 'files')


if __name__ == '__main__':
    for name in sys.argv[1:] or [*SYSTEM, 'tools']:
        write_tools() if name == 'tools' else write(name)
