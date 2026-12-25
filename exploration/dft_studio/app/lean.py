"""Takes out of the packages of conda-forge what Studio uses. A third of them remains, in a folder that works wherever it is put.

The packages serve every purpose: a hundred programs of Quantum ESPRESSO of which Studio calls a dozen, libraries to link against, networks of
supercomputers, test files, manuals. What stays is

- the programs of PROGRAMS and all modules of Python but the packages of LEFT_OUT, without tests and sources (UNUSED);
- of the libraries those that one of these needs, as they say themselves. One that is needed and not there stops the build.

No file is changed, so the signatures that Apple's own chips ask for stay valid; only for Linux the tables for debuggers are cut off. The few
paths inside the files that point to the folder of the installation are replaced by variables, which start.sh sets.

Needs the Python packages zstandard and lief, and for Linux the program strip."""

import concurrent.futures
import io
import json
import os
import posixpath
import re
import shutil
import subprocess
import tarfile
import tempfile
import zipfile
from typing import NamedTuple

PYTHON = 'lib/python3.12/'
PROGRAMS = {
    'python', 'python3', 'python3.12', 'mpirun', 'mpiexec', 'prterun', 'prted', 'prte', 'xz',
    # what Studio calls
    'pw.x', 'ph.x', 'q2r.x', 'matdyn.x', 'd3hess.x', 'pp.x', 'dos.x', 'bands.x', 'projwfc.x', 'turbo_eels.x', 'turbo_spectrum.x',
    'pw2wannier90.x', 'wannier90.x',
    # ABINIT is built for another MPI, which has a starter of its own
    'abinit', 'mpiexec.hydra', 'hydra_pmi_proxy',
    # what calculations of one's own may want
    'neb.x', 'hp.x', 'dynmat.x', 'epsilon.x', 'average.x', 'postw90.x',
}  # fmt: skip
# Python packages that only draw, build or test. Others name them as needed, but Studio and its scripts run without them.
LEFT_OUT = re.compile(
    r'(matplotlib.*|fonttools|contourpy|kiwisolver|cycler|pillow|pyparsing|unicodedata2|munkres|brotli.*|font.*|qhull|setuptools|tornado'
    r'|libpython|liblzma-devel|xz-gpl-tools|tk|tzdata)'
)
UNUSED = re.compile(
    r"""
    (?!bin/|lib/|share/(openmpi|prte|pmix)/|ssl/cacert\.pem) |     # manuals, headers, examples, settings of a shell
    .*\.(a|la|o|h|hpp|c|cpp|f90|mod|pyc|pyi|pyx|pxd|orig|bak)$ |
    lib/(?!python3\.12/|openmpi/|pmix/|prte/)[^/]+/ |              # plugins of parts that are not used, files for compilers
    .*/mca_\w*(cuda|gpusm|rocm)\w*\.so$ |                          # graphics cards
    lib/python3\.12/(test|idlelib|tkinter|turtledemo|ensurepip|lib2to3|pydoc_data|config-[^/]*)/ |
    lib/python3\.12/lib-dynload/(_test|_tkinter|_curses|_xx|xxl|readline).* |
    lib/python3\.12/site-packages/(doc|c|docs|examples|benchmarks|gpaw/doc)/ |
    lib/python3\.12/site-packages/(.*/)?tests?/
    """,
    re.X,
)
LIBRARY = re.compile(
    r'lib/[^/]+\.(so(\.\w+)*|dylib)'
)  # in lib/ itself; what lies deeper is a plugin or a module of Python
SYSTEM = re.compile(  # every Linux and every Mac has these
    r'(lib(c|m|dl|rt|util|pthread|resolv)\.so\.\d+|ld-linux-x86-64\.so\.2|/usr/lib/.*|/System/Library/.*)'
)


class File(NamedTuple):
    package: str
    mode: int
    link: str  # where a link points; empty for a real file
    data: bytes


def name_of(address):
    """qe of https://.../qe-7.6-mpi_openmpi_hdb26816_104.conda"""
    return address.rsplit('/', 1)[-1].rsplit('-', 2)[0]


def place(path):
    """Where a file of a package goes, or None if it is not used."""
    if path.startswith('site-packages/'):  # in packages that suit every version of Python
        path = PYTHON + path
    if UNUSED.match(path) or (path.startswith('bin/') and path[4:] not in PROGRAMS):
        return None
    return path


def members(package, part):
    """(tarfile.TarInfo, bytes) of every file in one of the two halves of a .conda file, 'pkg' or 'info'."""
    import zstandard

    with zipfile.ZipFile(package) as z:
        inside = next(n for n in z.namelist() if n.startswith(part + '-') and n.endswith('.tar.zst'))
        with (
            z.open(inside) as f,
            tarfile.open(fileobj=zstandard.ZstdDecompressor().stream_reader(f), mode='r|') as t,
        ):
            for m in t:
                yield m, t.extractfile(m).read() if m.isreg() else b''


def collect(name, package):
    """{path: File} of what is used of one package, and its licence, which has to go with it."""
    out = {}
    for m, data in members(package, 'pkg'):
        path = place(m.name)
        if path and (m.isreg() or m.issym()):
            out[path] = File(name, 0o755 if m.mode & 0o100 else 0o644, m.linkname if m.issym() else '', data)
        elif path and m.islnk():  # a second name of a file that came before
            out[path] = out[place(m.linkname)]
        elif path and not m.isdir():
            raise SystemExit(f'{name}: {m.name} is neither a file nor a link.')
    if out:
        for m, data in members(package, 'info'):
            if m.isreg() and m.name.startswith('info/licenses/'):
                out[f'licenses/{name}/{m.name[14:]}'] = File(name, 0o644, '', data)
    return out


def is_program(data):
    return data[:4] in (b'\x7fELF', b'\xcf\xfa\xed\xfe')  # Linux; Mac


def needs(data):
    """The libraries that a program or library names. Those of a Mac may come with a path."""
    import lief

    x = lief.parse(data)
    if isinstance(x, lief.ELF.Binary):
        return list(x.libraries)
    x = x.at(0) if isinstance(x, lief.MachO.FatBinary) else x
    own = lief.MachO.LoadCommand.TYPE.ID_DYLIB
    return [c.name for c in x.libraries if c.command != own]


def unused_libraries(tree):
    """The libraries that nothing needs, and {library that is needed but not there: who needs it}."""
    libraries = {posixpath.basename(p): p for p in tree if LIBRARY.fullmatch(p)}
    todo = [p for p, f in tree.items() if p not in libraries.values() and not f.link and is_program(f.data)]
    used, missing = set(), {}
    while todo:
        path = todo.pop()
        if path in used:
            continue
        used.add(path)
        f = tree[path]
        if f.link:
            target = posixpath.normpath(posixpath.join(posixpath.dirname(path), f.link))
            if target in tree:
                todo.append(target)
            else:
                missing[target] = path
            continue
        for wanted in needs(f.data):
            if posixpath.basename(wanted) in libraries:
                todo.append(libraries[posixpath.basename(wanted)])
            elif not SYSTEM.fullmatch(wanted):
                missing[wanted] = path
    return set(libraries.values()) - used, missing


def broken_links(tree):
    """Links that point to something that was left out."""
    return {
        p
        for p, f in tree.items()
        if f.link and posixpath.normpath(posixpath.join(posixpath.dirname(p), f.link)) not in tree
    }


def strip(f):
    """Without the tables for debuggers, which are a sixth of all programs for Linux."""
    if f.link or f.data[:4] != b'\x7fELF':
        return f
    with tempfile.NamedTemporaryFile() as t:
        t.write(f.data)
        t.flush()
        subprocess.run(['strip', '--strip-unneeded', t.name], check=True)
        with open(t.name, 'rb') as g:
            return f._replace(data=g.read())


def plain_setups(tree):
    """GPAW's tables of the atoms, unpacked: together they pack better than one by one. repack.py packs them again on the user's computer."""
    import gzip

    return {
        (p[:-3] if '/gpaw_data/setups/' in p and p.endswith('.gz') else p): (
            f._replace(data=gzip.decompress(f.data)) if '/gpaw_data/setups/' in p and p.endswith('.gz') else f
        )
        for p, f in tree.items()
    }


def lean(packages):
    """{path: File} of what is used of all packages, given as {name: file}."""
    tree = {}
    for name, package in packages.items():
        if not LEFT_OUT.fullmatch(name):
            tree.update(collect(name, package))
    unused, missing = unused_libraries(tree)
    for path in unused:
        del tree[path]
    for path in broken_links(tree):
        if path.startswith('bin/'):
            missing[tree[path].link] = path
        del tree[path]
    if missing:
        raise SystemExit(
            'Left out although it is needed:\n' + '\n'.join(f'  {a}, by {b}' for a, b in missing.items())
        )
    if any(f.data[:4] == b'\x7fELF' for f in tree.values()):
        if not shutil.which('strip'):
            raise SystemExit('The program strip was not found (Ubuntu: apt install binutils).')
        with concurrent.futures.ThreadPoolExecutor() as pool:
            tree = dict(zip(tree, pool.map(strip, tree.values()), strict=True))
    return plain_setups(tree)


def kind(path):
    """The archive that a file goes to: files that resemble each other pack well together, and all archives are unpacked at the same time."""
    if path.startswith('share/pseudodojo/'):
        return 'pseudodojo'
    if '/gpaw_data/' in path:
        return 'gpaw-' + {'LDA': 'a', 'PBE': 'a', 'RPBE': 'b', 'revPBE': 'b'}.get(
            path.rsplit('.', 1)[-1], 'c'
        )
    return 'programs' if path.startswith('bin/') or LIBRARY.fullmatch(path) else 'python'


def archive(job):
    """Writes one archive. job: (file to write, {path: File}, date of all files, whether it holds programs for processors of the x86 kind)"""
    import lzma

    target, tree, date, x86 = job
    # what is alike stands together: by ending, then by name without its folder
    order = sorted(tree, key=lambda p: (posixpath.splitext(p)[1], posixpath.basename(p), p))
    filters = [{'id': lzma.FILTER_X86}] if x86 else []
    filters += [{'id': lzma.FILTER_LZMA2, 'preset': 6 | lzma.PRESET_EXTREME, 'dict_size': 1 << 26}]
    with (
        lzma.open(target, 'wb', filters=filters) as out,
        tarfile.open(fileobj=out, mode='w|', format=tarfile.GNU_FORMAT) as t,
    ):
        for path in order:
            f = tree[path]
            m = tarfile.TarInfo(path)
            m.mode, m.mtime = f.mode, date
            if f.link:
                m.type, m.linkname = tarfile.SYMTYPE, f.link
            m.size = len(f.data)
            t.addfile(m, io.BytesIO(f.data))
    return target


def write(tree, folder, date, x86):
    """The archives of a tree in a folder."""
    os.makedirs(folder, exist_ok=True)
    parts = {}
    for path, f in tree.items():
        parts.setdefault(kind(path), {})[path] = f
    jobs = [
        (os.path.join(folder, f'{k}.tar.xz'), part, date, x86 and k == 'programs')
        for k, part in parts.items()
    ]
    with concurrent.futures.ProcessPoolExecutor(4) as pool:
        for path in pool.map(archive, jobs):
            print(f'   {os.path.basename(path)} {os.path.getsize(path) / 1e6:.0f} MB', flush=True)


def summary(tree):
    """Packages by size, for whoever wants to know where the space goes."""
    sizes = {}
    for f in tree.values():
        sizes[f.package] = sizes.get(f.package, 0) + len(f.data)
    return json.dumps(dict(sorted(sizes.items(), key=lambda x: -x[1])), indent=1)
