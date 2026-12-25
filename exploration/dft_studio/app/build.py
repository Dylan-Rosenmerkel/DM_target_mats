"""Puts the app together: DFT Studio with its own Python and the DFT programs, for computers that have none of it. One file for each kind of
computer, about 150 MB; nothing is downloaded later.

    python app/build.py mac --chip arm         Macs with Apple's own chips
    python app/build.py mac --chip intel       older Macs
    python app/build.py windows                an installer; needs mingw-w64 and nsis
    python app/build.py linux
    python app/build.py linux --abinit         with ABINIT too, about 50 MB more (not for Apple's own chips)

The result is in dist/app (or --out). Every package is named with its version and checksum in locks/, and every download is checked against
that; lean.py takes what Studio uses out of them. Works on any computer with Python 3.11 or later and the packages
pillow, zstandard and lief."""

import argparse
import concurrent.futures
import hashlib
import io
import os
import plistlib
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request
import zipfile

import lean

HERE = os.path.dirname(os.path.abspath(__file__))
STUDIO = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(STUDIO, '..', '..'))
CHIPS = {'arm': 'osx-arm64', 'intel': 'osx-64'}
# what Studio reads while it runs, out of everything in the repository
SOURCE = [
    'exploration/dft_studio/studio',
    'exploration/dft_studio/data',
    'exploration/dft_studio/examples',
    'exploration/dft_studio/docs',
    'exploration/dft_studio/README.md',
    'exploration/dft_studio/app/repack.py',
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
        found = hashlib.file_digest(f, 'sha256').hexdigest()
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
def source():
    """{path: File} of Studio, only files that git knows, so that nothing private can slip in; and their common checksum: the version of the app."""
    names = subprocess.run(
        ['git', '-C', REPO, 'ls-files', '-z', '--', *SOURCE], capture_output=True, check=True
    ).stdout
    digest, tree = hashlib.sha256(), {}
    for name in sorted(filter(None, names.decode().split('\0'))):
        with open(os.path.join(REPO, name), 'rb') as f:
            blob = f.read()
        tree[name] = lean.File('studio', 0o644, '', blob)
        digest.update(name.encode() + b'\0' + hashlib.sha256(blob).digest())
    return tree, digest.hexdigest()[:12]


def pseudopotentials():
    """{path: File} of the set that studio/pseudofiles.py fetches where Studio is not an app."""
    sys.path.insert(0, STUDIO)
    with tempfile.TemporaryDirectory() as d:
        os.environ['DFT_STUDIO_DIR'] = (
            d  # otherwise Studio asks the code of the project for its folder, which needs scipy
        )
        from studio import pseudofiles

        with urllib.request.urlopen(pseudofiles.URL, timeout=120) as r:
            pseudofiles.unpack(r.read(), d)
        tree = {}
        for name in sorted(os.listdir(d)):
            with open(os.path.join(d, name), 'rb') as f:
                tree['share/pseudodojo/' + name] = lean.File('pseudodojo', 0o644, '', f.read())
    return tree


def window(cache):
    """{path: File} of pywebview and what it needs, which shows the page in a window of its own on a Mac."""
    tree = {}
    for kind, size, digest, url in lines('tools'):
        if kind != 'window-mac':
            continue
        path = fetch(url, size, digest, cache)
        if path.endswith('.whl'):
            with zipfile.ZipFile(path) as z:
                files = {n: z.read(n) for n in z.namelist() if not n.endswith('/')}
        else:  # a source package of plain Python: its folder without the outermost one
            with tarfile.open(path) as t:
                files = {m.name.split('/', 1)[1]: t.extractfile(m).read() for m in t if m.isreg()}
            files = {n: blob for n, blob in files.items() if '/' in n and n.endswith('.py')}
        for name, blob in files.items():
            place = lean.place('site-packages/' + name)
            if place:
                tree[place] = lean.File('window', 0o755 if lean.is_program(blob) else 0o644, '', blob)
    return tree


def packages(platform, part, cache):
    """{name: file} of the packages of one part that lean.py wants to see."""
    rows = [
        row for row in lines(platform) if row[0] == part and not lean.LEFT_OUT.fullmatch(lean.name_of(row[3]))
    ]
    with concurrent.futures.ThreadPoolExecutor(6) as pool:
        paths = pool.map(lambda row: fetch(row[3], row[1], row[2], cache), rows)
        return {lean.name_of(row[3]): path for row, path in zip(rows, paths, strict=True)}


def programs(target, platform, cache, abinit):
    """The archives of the DFT programs, and in the file "id" what they were made of: start.sh unpacks them only when that has changed."""
    tree = lean.lean(packages(platform, 'programs', cache))
    if platform == 'linux-64':  # start.sh takes it to unpack the archives, because a bare Linux has none
        library = next(p for p in tree if p.startswith('lib/liblzma.') and not tree[p].link)
        for path, name in (('bin/xz', 'bin/xz'), (library, 'lib/liblzma.so.5')):
            write(os.path.join(target, 'xz', name), tree[path].data)
    else:
        tree.update(window(cache))
    tree.update(pseudopotentials())
    if abinit:
        other = lean.lean(packages(platform, 'abinit', cache))
        tree.update({'abinit/' + path: f for path, f in other.items() if path != 'bin/xz'})
    digest = hashlib.sha256()
    for path in sorted(tree):
        digest.update(
            f'{path}\0{tree[path].mode}\0{tree[path].link}\0'.encode()
            + hashlib.sha256(tree[path].data).digest()
        )
    lean.write(tree, os.path.join(target, 'programs'), committed(), x86=platform != 'osx-arm64')
    text(os.path.join(target, 'programs', 'id'), digest.hexdigest()[:10] + '\n')


def write(path, blob):
    """A program."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'wb') as f:
        f.write(blob)
    os.chmod(path, 0o755)


def resources(target, platform, cache, abinit):
    """Everything that start.sh expects beside itself."""
    tree, version = source()
    os.makedirs(target)
    lean.archive((os.path.join(target, 'studio.tar.xz'), tree, committed(), False))
    text(os.path.join(target, 'version'), version + '\n')
    text(os.path.join(target, 'platform'), platform + '\n')
    programs(target, platform, cache, abinit)
    shutil.copy(os.path.join(HERE, 'start.sh'), os.path.join(target, 'start.sh'))
    os.chmod(os.path.join(target, 'start.sh'), 0o755)


def committed():
    """When the present state of Studio was committed, in seconds. All files get this date: Studio notices an update by it."""
    out = subprocess.run(
        ['git', '-C', REPO, 'log', '-1', '--format=%ct'], capture_output=True, text=True, check=True
    )
    return int(out.stdout)


def number():
    """The version that people see."""
    return time.strftime('%Y.%m.%d', time.gmtime(committed()))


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
                packed = name.endswith('.xz')  # compressed already
                info.compress_type = zipfile.ZIP_STORED if packed else zipfile.ZIP_DEFLATED
                with open(p, 'rb') as f:
                    z.writestr(info, f.read())
    print(f'{path}: {os.path.getsize(path) / 1e6:.0f} MB')


# ---------------------------------------------------------------- editions
def mac(out, cache, abinit, chip):
    app = os.path.join(out, 'DFT Studio.app')
    shutil.rmtree(app, ignore_errors=True)
    inside = os.path.join(app, 'Contents')
    target = os.path.join(inside, 'Resources')
    resources(target, CHIPS[chip], cache, abinit)
    icon(os.path.join(target, 'icon.icns'))
    start = os.path.join(inside, 'MacOS', 'DFT Studio')
    write(start, b'#!/bin/sh\nexec "$(dirname "$0")/../Resources/start.sh"\n')
    with open(os.path.join(inside, 'Info.plist'), 'wb') as f:
        plistlib.dump(
            {
                'CFBundleName': 'DFT Studio',
                'CFBundleDisplayName': 'DFT Studio',
                'CFBundleIdentifier': 'org.dftstudio.app',
                'CFBundleExecutable': 'DFT Studio',
                'CFBundleIconFile': 'icon',
                'CFBundlePackageType': 'APPL',
                'CFBundleShortVersionString': number(),
                'CFBundleVersion': number(),
                'LSMinimumSystemVersion': '13.0',
                # the start is a script: without this an Apple chip would run it, and all that follows, translated
                'LSArchitecturePriority': [{'arm': 'arm64', 'intel': 'x86_64'}[chip]],
                'LSRequiresNativeExecution': True,
                'LSApplicationCategoryType': 'public.app-category.education',
                'NSHighResolutionCapable': True,
            },
            f,
        )
    pack(app, os.path.join(out, f'DFT-Studio-Mac-{"Apple-chip" if chip == "arm" else "Intel"}.zip'))


def linux(out, cache, abinit):
    """One file: the script linux.sh, and behind it an archive with everything that start.sh expects."""
    path = os.path.join(out, 'DFT-Studio-Linux.sh')
    with tempfile.TemporaryDirectory(dir=out) as d, open(os.path.join(HERE, 'linux.sh'), 'rb') as f:
        folder = os.path.join(d, 'app')
        resources(folder, 'linux-64', cache, abinit)
        shutil.copy(os.path.join(HERE, 'icon.png'), folder)
        head = f.read()
        size = len(head)
        head = head.replace(b'BEGINS_AT=0000000', b'BEGINS_AT=%07d' % (size + 1))
        assert len(head) == size, 'the length of the script must not change'
        with open(path, 'wb') as out_:
            out_.write(head)
            with tarfile.open(fileobj=out_, mode='w|', format=tarfile.GNU_FORMAT) as t:
                t.add(folder, '.', filter=nobody)
    os.chmod(path, 0o755)
    print(f'{path}: {os.path.getsize(path) / 1e6:.0f} MB')


def nobody(m):
    """A file in an archive without the name of whoever built it."""
    m.uid = m.gid = 0
    m.uname = m.gname = ''
    return m


def windows(out, cache, abinit):
    """An installer. It puts the files into the folder of the user, so nobody has to be an administrator."""
    if not shutil.which('makensis'):
        sys.exit(
            'The Windows edition needs the program makensis (Ubuntu: apt install nsis, Mac: brew install makensis).'
        )
    path = os.path.join(out, 'DFT-Studio-Windows.exe')
    with tempfile.TemporaryDirectory(dir=out) as d:
        folder = os.path.join(d, 'DFT Studio')
        files = os.path.join(folder, 'files')
        resources(os.path.join(files, 'linux'), 'linux-64', cache, abinit)
        row = next(row for row in lines('tools') if row[0] == 'linux-system')
        linux_system(fetch(row[3], row[1], row[2], cache), os.path.join(files, 'system.tar'))
        with open(os.path.join(HERE, 'windows', 'start.ps1'), encoding='utf-8') as f:
            # Windows PowerShell takes a file without this mark for the old character set of the country
            text(os.path.join(files, 'start.ps1'), '\ufeff' + f.read())
        launcher(os.path.join(folder, 'DFT Studio.exe'))
        icon(os.path.join(d, 'icon.ico'))
        panel(os.path.join(d, 'panel.bmp'))
        names = {'FOLDER': folder, 'RESULT': path, 'VERSION': number()}
        names.update(ICON=os.path.join(d, 'icon.ico'), PANEL=os.path.join(d, 'panel.bmp'))
        names['KB'] = (
            sum(os.path.getsize(os.path.join(a, n)) for a, _, b in os.walk(folder) for n in b) // 1024
        )
        flags = [f'-D{k}={v}' for k, v in names.items()]
        subprocess.run(['makensis', '-V2', *flags, os.path.join(HERE, 'windows', 'setup.nsi')], check=True)
    print(f'{path}: {os.path.getsize(path) / 1e6:.0f} MB')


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
    with tarfile.open(base) as old, tarfile.open(path, 'w') as new:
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


def panel(path):
    """The picture on the left of the installer for Windows: the icon on a quiet ground, twice as large as asked for, for sharp screens."""
    from PIL import Image

    ground = Image.new('RGB', (328, 628), '#f4f5f7')
    picture = Image.open(os.path.join(HERE, 'icon.png')).convert('RGBA').resize((144, 144), Image.LANCZOS)
    ground.paste(picture, (92, 92), picture)
    ground.save(path, 'BMP')


def main():
    a = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    a.add_argument('system', choices=['mac', 'linux', 'windows'])
    a.add_argument('--chip', choices=list(CHIPS), help='which Macs')
    a.add_argument('--abinit', action='store_true', help='with ABINIT')
    a.add_argument('--out', default=os.path.join(REPO, 'dist', 'app'))
    a.add_argument('--cache', default=os.path.join(os.path.expanduser('~'), '.cache', 'dft-studio-app'))
    a = a.parse_args()
    if a.system == 'mac' and not a.chip:
        sys.exit('The app is made for one kind of Mac at a time: add --chip arm (Apple) or --chip intel.')
    if a.abinit and a.chip == 'arm':
        sys.exit("conda-forge has no ABINIT for Apple's own chips.")
    for d in (a.out, a.cache):
        os.makedirs(d, exist_ok=True)
    out = os.path.abspath(a.out)
    if a.system == 'mac':
        mac(out, a.cache, a.abinit, a.chip)
    else:
        {'linux': linux, 'windows': windows}[a.system](out, a.cache, a.abinit)


if __name__ == '__main__':
    main()
