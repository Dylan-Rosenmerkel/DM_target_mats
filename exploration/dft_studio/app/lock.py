"""Chooses the exact programs that go into the app and writes them down, one file for each kind of computer (locks/).

    python app/lock.py                 all of them
    python app/lock.py osx-arm64       one
    python app/lock.py tools           the installer itself, what draws the window on a Mac, and the bare Linux for Windows

Every line is one package: when it is installed, its size, its checksum and its address. The first start of the app installs the packages
marked "start", which is what the page needs, and opens the window; the "programs" follow while one looks around. Both come from one
solution, so the second part never replaces anything of the first. ABINIT cannot live with the others (it needs an older HDF5 and another MPI) and gets a
folder of its own. Needs micromamba on the PATH, or $MAMBA_EXE."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
START = ['python=3.12', 'numpy', 'scipy', 'ase', 'spglib', 'pip', 'ca-certificates']
PROGRAMS = ['gpaw=26.11.*=*openmpi*', 'qe=7.6', 'wannier90', 'openmpi', 'phonopy', 'phono3py', 'dftd3-python']
ABINIT = ['abinit=10']
HAS_ABINIT = ('linux-64', 'osx-64')  # conda-forge has none for Apple's own chips
SYSTEM = {
    'linux-64': {'CONDA_OVERRIDE_GLIBC': '2.28'},
    'osx-64': {'CONDA_OVERRIDE_OSX': '13.0'},
    'osx-arm64': {'CONDA_OVERRIDE_OSX': '13.0'},
}
INSTALLER = '2.9.0'  # micromamba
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
CERTIFICATES = {'certifi': '2026.11.20'}  # Mozilla's list, for a system without one of its own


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


def needed(packages, names):
    """The named packages with everything they depend on."""
    by = {p['name']: p for p in packages}
    out, todo = set(), [n.split('=')[0] for n in names]
    while todo:
        n = todo.pop()
        if n in by and n not in out:
            out.add(n)
            todo += [d.split()[0] for d in by[n]['depends']]
    return out


def write(platform):
    parts = {'start': [], 'programs': [], 'abinit': []}
    packages = solve(platform, START + PROGRAMS)
    first = needed(packages, START)
    for p in packages:
        parts['start' if p['name'] in first else 'programs'].append(p)
    if platform in HAS_ABINIT:
        parts['abinit'] = solve(platform, ABINIT)
    with open(os.path.join(HERE, 'locks', platform + '.txt'), 'w', encoding='utf-8') as f:
        for part, L in parts.items():
            f.writelines(f'{part} {p["size"]} {p["sha256"]} {p["url"]}\n' for p in L)
    print(
        platform,
        *(f'{k}: {len(L)} packages, {sum(p["size"] for p in L) / 1e6:.0f} MB' for k, L in parts.items() if L),
        sep='\n  ',
    )


def write_tools():
    rows = []
    for platform in SYSTEM:
        cmd = [micromamba(), 'search', f'micromamba={INSTALLER}', '--platform', platform, '--json']
        cmd += ['-c', 'conda-forge', '--override-channels', '--no-rc']
        found = json.loads(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout)
        p = max(
            (p for p in found['result']['pkgs'] if p['url'].endswith('.tar.bz2')),
            key=lambda p: p['build_number'],
        )
        rows.append(f'micromamba-{platform} {p["size"]} {p["sha256"]} {p["url"]}')
    for name, version in {**WINDOW, **CERTIFICATES}.items():
        with urllib.request.urlopen(f'https://pypi.org/pypi/{name}/{version}/json', timeout=60) as r:
            files = json.load(r)['urls']

        def suits(f):
            n = f['filename']
            return n.endswith('none-any.whl') or ('cp312-cp312-macosx' in n and 'universal2' in n)

        f = next((f for f in files if suits(f)), None) or next(
            f for f in files if f['packagetype'] == 'sdist'
        )
        kind = 'certificates' if name in CERTIFICATES else 'window-mac'
        rows.append(f'{kind} {f["size"]} {f["digests"]["sha256"]} {f["url"]}')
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
