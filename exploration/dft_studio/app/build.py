"""Puts the app together: DFT Studio with its own Python and the DFT programs, for computers that have none of it.

    python app/build.py mac                       both kinds of Mac; the programs are downloaded at the first start (about 40 MB)
    python app/build.py mac --full --chip arm     everything inside, nothing to download later (about 500 MB; --chip intel for older Macs)
    python app/build.py linux [--full]
    python app/build.py windows [--full]          the Linux programs, in a small Linux system of their own (WSL). Needs mingw-w64.

The result is a zip file in dist/ (or --out). What goes in is written down in locks/ with checksums, and every download is checked against
them. Works on any computer with Python 3.10 or later; the icons need Pillow."""

import argparse
import hashlib
import io
import os
import plistlib
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
STUDIO = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(STUDIO, '..', '..'))
CHIPS = {'arm': ['osx-arm64'], 'intel': ['osx-64'], 'both': ['osx-arm64', 'osx-64']}
# what Studio reads while it runs, out of everything in the repository
SOURCE = [
    'exploration/dft_studio/studio',
    'exploration/dft_studio/data',
    'exploration/dft_studio/examples',
    'exploration/dft_studio/docs',
    'exploration/dft_studio/README.md',
    'exploration/dft_studio/app/programs.py',
    'exploration/dft_studio/app/window.py',
    'exploration/speed/results',
    'src/dmtargets',
    'data/benchmarks/hse',
    'data/benchmarks/soc_correction.json',
    'data/dmchain/*_lq.mrp.h5',
    'dft/*/pseudo/*',
]


# ---------------------------------------------------------------- downloads
def fetch(url, size, sha256, cache):
    """Path of a downloaded file whose checksum is right."""
    path = os.path.join(cache, sha256[:12] + '-' + url.rsplit('/', 1)[-1])
    if not os.path.exists(path):
        print('  ', url.rsplit('/', 1)[-1], f'{size / 1e6:.1f} MB', flush=True)
        with urllib.request.urlopen(url, timeout=120) as r, open(path + '.part', 'wb') as f:
            shutil.copyfileobj(r, f)
        os.replace(path + '.part', path)
    with open(path, 'rb') as f:
        found = hashlib.file_digest(f, 'sha256').hexdigest() if sys.version_info >= (3, 11) else None
        found = found or hashlib.sha256(f.read()).hexdigest()
    if found != sha256:
        os.remove(path)
        raise SystemExit(f'{url} is damaged or has been replaced: its checksum is {found}, not {sha256}.')
    return path


def lines(name):
    """[(kind, bytes, checksum, address)] of a file in locks/."""
    with open(os.path.join(HERE, 'locks', name + '.txt'), encoding='utf-8') as f:
        return [(kind, int(size), digest, url) for kind, size, digest, url in map(str.split, f)]


def text(path, content):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(content)


# ---------------------------------------------------------------- parts
def source(target):
    """The files of Studio that git knows, so that nothing private can slip in. Returns their common checksum: the version of the app."""
    names = subprocess.run(
        ['git', '-C', REPO, 'ls-files', '-z', '--', *SOURCE], capture_output=True, check=True
    ).stdout
    digest = hashlib.sha256()
    for name in sorted(filter(None, names.decode().split('\0'))):
        path = os.path.join(target, name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(os.path.join(REPO, name), 'rb') as f:
            blob = f.read()
        with open(path, 'wb') as f:
            f.write(blob)
        digest.update(name.encode() + b'\0' + hashlib.sha256(blob).digest())
    return digest.hexdigest()[:12]


def installer(target, platform, cache, full):
    """The lists of packages in the form that micromamba reads, micromamba itself, and with full the packages."""
    rows = lines(platform)
    parts = {}
    for kind, size, digest, url in rows:
        parts.setdefault(kind, []).append((size, digest, url))
    for kind, L in parts.items():
        base = os.path.join(target, 'locks', platform, kind)
        text(base + '.lock', '@EXPLICIT\n' + ''.join(f'{url}#sha256:{digest}\n' for _, digest, url in L))
        text(base + '.sizes', '\n'.join(str(size) for size, _, _ in L) + '\n')
    id_ = hashlib.sha256(repr(rows).encode()).hexdigest()[:10]
    text(os.path.join(target, 'locks', platform, 'id'), id_ + '\n')
    tool = next(row for row in lines('tools') if row[0] == 'micromamba-' + platform)
    with tarfile.open(fetch(tool[3], tool[1], tool[2], cache)) as t:
        blob = t.extractfile('bin/micromamba').read()
    path = os.path.join(target, 'bin', 'micromamba-' + platform)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'wb') as f:
        f.write(blob)
    os.chmod(path, 0o755)
    _, size, digest, url = next(row for row in lines('tools') if row[0] == 'certificates')
    with (
        zipfile.ZipFile(fetch(url, size, digest, cache)) as z,
        open(os.path.join(target, 'bin', 'cacert.pem'), 'wb') as f,
    ):
        f.write(z.read('certifi/cacert.pem'))
    if full:
        os.makedirs(os.path.join(target, 'packages'), exist_ok=True)
        for _, size, digest, url in rows:
            shutil.copy(
                fetch(url, size, digest, cache), os.path.join(target, 'packages', url.rsplit('/', 1)[-1])
            )


def pseudopotentials(target):
    sys.path.insert(0, STUDIO)
    from studio import pseudofiles

    with urllib.request.urlopen(pseudofiles.URL, timeout=120) as r:
        n = pseudofiles.unpack(r.read(), target)
    print('  ', n, 'pseudopotentials')


def resources(target, platforms, cache, full):
    """Everything that start.sh expects beside itself. Returns the version."""
    version = source(os.path.join(target, 'source'))
    text(os.path.join(target, 'version'), version + '\n')
    for p in platforms:
        installer(target, p, cache, full)
    if full:
        for p in platforms:
            pseudopotentials(os.path.join(target, 'locks', p, 'pseudodojo'))
    shutil.copy(os.path.join(HERE, 'start.sh'), os.path.join(target, 'start.sh'))
    os.chmod(os.path.join(target, 'start.sh'), 0o755)
    return version


def date():
    out = subprocess.run(
        ['git', '-C', REPO, 'log', '-1', '--format=%cs'], capture_output=True, text=True, check=True
    )
    return out.stdout.strip().replace('-', '.')


def pack(folder, path):
    """A zip file that keeps which files are programs. zipfile alone would keep it too, but not from every computer."""
    top = os.path.dirname(folder)
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for d, folders, names in os.walk(folder):
            folders.sort()
            for name in sorted(names):
                p = os.path.join(d, name)
                info = zipfile.ZipInfo.from_file(p, os.path.relpath(p, top))
                info.create_system = 3  # Unix: the permissions that follow are read
                info.external_attr = (0o100755 if os.access(p, os.X_OK) else 0o100644) << 16
                # packages and pictures are compressed already
                packed = name.endswith(('.conda', '.whl', '.gz', '.h5', '.png'))
                info.compress_type = zipfile.ZIP_STORED if packed else zipfile.ZIP_DEFLATED
                with open(p, 'rb') as f:
                    z.writestr(info, f.read())
    print(f'{path}: {os.path.getsize(path) / 1e6:.0f} MB')


# ---------------------------------------------------------------- editions
def mac(out, cache, full, chip):
    platforms = CHIPS[chip]
    app = os.path.join(out, 'DFT Studio.app')
    shutil.rmtree(app, ignore_errors=True)
    inside = os.path.join(app, 'Contents')
    target = os.path.join(inside, 'Resources')
    resources(target, platforms, cache, full)
    for kind, size, digest, url in lines('tools'):
        if kind == 'window-mac':
            os.makedirs(os.path.join(target, 'wheels'), exist_ok=True)
            shutil.copy(
                fetch(url, size, digest, cache), os.path.join(target, 'wheels', url.rsplit('/', 1)[-1])
            )
    icon(os.path.join(target, 'icon.icns'))
    start = os.path.join(inside, 'MacOS', 'DFT Studio')
    text(start, '#!/bin/sh\nexec "$(dirname "$0")/../Resources/start.sh"\n')
    os.chmod(start, 0o755)
    architectures = [{'osx-arm64': 'arm64', 'osx-64': 'x86_64'}[p] for p in platforms]
    with open(os.path.join(inside, 'Info.plist'), 'wb') as f:
        plistlib.dump(
            {
                'CFBundleName': 'DFT Studio',
                'CFBundleDisplayName': 'DFT Studio',
                'CFBundleIdentifier': 'org.dftstudio.app',
                'CFBundleExecutable': 'DFT Studio',
                'CFBundleIconFile': 'icon',
                'CFBundlePackageType': 'APPL',
                'CFBundleShortVersionString': date(),
                'CFBundleVersion': date(),
                'LSMinimumSystemVersion': '13.0',
                # the start is a script: without this an Apple chip would run it, and all that follows, translated
                'LSArchitecturePriority': architectures,
                'LSRequiresNativeExecution': True,
                'LSApplicationCategoryType': 'public.app-category.education',
                'NSHighResolutionCapable': True,
            },
            f,
        )
    pack(app, os.path.join(out, f'DFT-Studio-Mac-{"full-" + chip if full else "small"}.zip'))


def linux(out, cache, full):
    folder = os.path.join(out, 'dft-studio')
    shutil.rmtree(folder, ignore_errors=True)
    resources(folder, ['linux-64'], cache, full)
    pack(folder, os.path.join(out, f'DFT-Studio-Linux-{"full" if full else "small"}.zip'))


def windows(out, cache, full):
    folder = os.path.join(out, 'DFT Studio')
    shutil.rmtree(folder, ignore_errors=True)
    files = os.path.join(folder, 'files')
    resources(os.path.join(files, 'linux'), ['linux-64'], cache, full)
    row = next(row for row in lines('tools') if row[0] == 'linux-system')
    linux_system(fetch(row[3], row[1], row[2], cache), os.path.join(files, 'system.tar.gz'))
    with open(os.path.join(HERE, 'windows', 'start.ps1'), encoding='utf-8') as f:
        # Windows PowerShell takes a file without this mark for the old character set of the country
        text(os.path.join(files, 'start.ps1'), '\ufeff' + f.read())
    launcher(os.path.join(folder, 'DFT Studio.exe'))
    pack(folder, os.path.join(out, f'DFT-Studio-Windows-{"full" if full else "small"}.zip'))


def linux_system(base, path):
    """A bare Ubuntu with one user, studio, and settings that keep it apart from the programs of Windows."""
    user = 'studio'
    add = {
        'etc/wsl.conf': f'[user]\ndefault={user}\n\n[interop]\nappendWindowsPath=false\n',
        f'home/{user}/.hushlogin': '',
    }
    more = {
        'etc/passwd': f'{user}:x:1000:1000::/home/{user}:/bin/bash\n',
        'etc/group': f'{user}:x:1000:\n',
        'etc/shadow': f'{user}:!:20000:0:99999:7:::\n',
        'etc/gshadow': f'{user}:!::\n',
    }
    with tarfile.open(base) as old, tarfile.open(path, 'w:gz') as new:
        for m in old:
            name = m.name.removeprefix('./')
            if name in more:
                blob = old.extractfile(m).read() + more.pop(name).encode()
                m.size = len(blob)
                new.addfile(m, io.BytesIO(blob))
            else:
                if m.issym() and m.linkname.startswith(
                    '/'
                ):  # links that stay inside wherever this is unpacked
                    m.linkname = os.path.relpath(m.linkname, '/' + os.path.dirname(name))
                new.addfile(m, old.extractfile(m) if m.isreg() else None)
        if more:
            raise SystemExit(f'The Linux system has no {", ".join(more)}.')
        home = tarfile.TarInfo(f'home/{user}')
        home.type, home.mode = tarfile.DIRTYPE, 0o755
        home.uid = home.gid = 1000
        new.addfile(home)
        for name, content in add.items():
            m = tarfile.TarInfo(name)
            m.size, m.mode = len(content), 0o644
            if name.startswith('home/'):
                m.uid = m.gid = 1000
            new.addfile(m, io.BytesIO(content.encode()))


def launcher(path):
    """DFT Studio.exe from windows/launcher.c."""
    prefix = 'x86_64-w64-mingw32-'
    if not shutil.which(prefix + 'gcc'):
        sys.exit(
            'The Windows edition needs the compiler mingw-w64 (Ubuntu: apt install gcc-mingw-w64-x86-64, Mac: brew install mingw-w64).'
        )
    with tempfile.TemporaryDirectory() as d:
        icon(os.path.join(d, 'icon.ico'))
        resource = os.path.join(d, 'icon.o')
        run = [prefix + 'windres', '-I', d, os.path.join(HERE, 'windows', 'launcher.rc'), resource]
        subprocess.run(run, check=True)
        flags = ['-municode', '-mwindows', '-O2', '-s', '-Wall', '-Wextra']
        source = os.path.join(HERE, 'windows', 'launcher.c')
        subprocess.run([prefix + 'gcc', *flags, source, resource, '-o', path], check=True)


def icon(path):
    """icon.png in the sizes that the system asks for."""
    from PIL import Image

    picture = Image.open(os.path.join(HERE, 'icon.png')).convert('RGBA')
    b = io.BytesIO()
    if path.endswith('.icns'):
        picture.save(b, 'ICNS')
    else:
        picture.save(b, 'ICO', sizes=[(n, n) for n in (16, 24, 32, 48, 64, 128, 256)])
    with open(path, 'wb') as f:
        f.write(b.getvalue())


def main():
    a = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    a.add_argument('system', choices=['mac', 'linux', 'windows'])
    a.add_argument('--full', action='store_true', help='with all packages inside')
    a.add_argument('--chip', choices=list(CHIPS), default='both', help='which Macs')
    a.add_argument('--out', default=os.path.join(REPO, 'dist', 'app'))
    a.add_argument('--cache', default=os.path.join(os.path.expanduser('~'), '.cache', 'dft-studio-app'))
    a = a.parse_args()
    if a.full and a.system == 'mac' and a.chip == 'both':
        sys.exit('The full edition is made for one kind of Mac at a time: add --chip arm or --chip intel.')
    for d in (a.out, a.cache):
        os.makedirs(d, exist_ok=True)
    out = os.path.abspath(a.out)
    if a.system == 'mac':
        mac(out, a.cache, a.full, a.chip)
    else:
        {'linux': linux, 'windows': windows}[a.system](out, a.cache, a.full)


if __name__ == '__main__':
    main()
