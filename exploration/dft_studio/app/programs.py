"""Installs the DFT programs of the app while its window is already open, and says in setup.json how far it is (studio/app.py reads that).

    python programs.py FOLDER INSTALLER PROGRAMS     as start.sh names them

It can be stopped at any point and started again: what has arrived stays, and packages are checked against their checksums."""

import glob
import os
import shutil
import subprocess
import sys
import threading
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from studio import pseudofiles  # noqa: E402
from studio.files import write_json  # noqa: E402

TRIES = 6  # a download is cut off now and then, above all without a cable
WAIT = 20.0  # seconds before the next try


def lock(path):
    """[(address, bytes)] of a lock file for the installer, whose sizes stand in a file beside it."""
    with open(path, encoding='utf-8') as f:
        names = [line.split('#')[0].strip() for line in f if line.startswith('http')]
    with open(path[: -len('lock')] + 'sizes', encoding='utf-8') as f:
        sizes = [int(x) for x in f.read().split()]
    return list(zip(names, sizes, strict=True))


class Installation:
    def __init__(self, folder, installer, programs):
        self.folder, self.installer, self.programs = folder, installer, programs
        self.offline = os.path.exists(os.path.join(installer, 'offline'))
        self.packages = os.path.join(folder, 'packages')
        self.parts = [('programs', programs)]
        if os.path.exists(os.path.join(installer, 'abinit.lock')):
            self.parts.append(('abinit', os.path.join(programs, 'abinit')))
        self.locks = {name: lock(os.path.join(installer, name + '.lock')) for name, _ in self.parts}
        self.text = ''

    def tell(self, state='running', text=None, part=None):
        self.text = self.text if text is None else text
        write_json(
            os.path.join(self.folder, 'setup.json'),
            {
                'state': state,
                'pid': os.getpid(),
                'command': [sys.executable, *map(os.path.abspath, sys.argv)],
                'text': self.text,
                'part': round(self.part() if part is None else part, 3),
            },
        )

    def part(self):
        """What has been done of the whole, 0 to 1: nine tenths for the downloads, if there are any, and the rest for unpacking."""
        want = {os.path.basename(u): size for L in self.locks.values() for u, size in L}
        here = {}
        for p in glob.iglob(os.path.join(self.packages, '**', '*.conda*'), recursive=True):
            name = os.path.basename(p).removesuffix('.part')
            if name in want and os.path.isfile(p):
                here[name] = min(os.path.getsize(p), want[name])
        placed = sum(
            os.path.exists(
                os.path.join(target, 'conda-meta', os.path.basename(u)[: -len('.conda')] + '.json')
            )
            for name, target in self.parts
            for u, _ in self.locks[name]
        )
        placed /= sum(map(len, self.locks.values()))
        if self.offline:
            return 0.95 * placed
        return 0.85 * sum(here.values()) / sum(want.values()) + 0.1 * placed

    def install(self, name, target):
        env = dict(
            os.environ,
            MAMBA_ROOT_PREFIX=os.path.join(self.folder, 'mamba'),
            CONDA_PKGS_DIRS=self.packages,
        )
        there = os.path.isdir(os.path.join(target, 'conda-meta'))
        cmd = [os.path.join(self.installer, 'micromamba'), 'install' if there else 'create']
        cmd += ['-y', '--no-rc', '-p', target, '-f', os.path.join(self.installer, name + '.lock')]
        cmd += ['--offline'] if self.offline else []
        with open(os.path.join(self.folder, 'setup.log'), 'ab') as log:
            return (
                subprocess.run(cmd, env=env, stdout=log, stderr=log, stdin=subprocess.DEVNULL).returncode == 0
            )

    def all(self):
        names = {'programs': 'Quantum ESPRESSO, GPAW and Wannier90', 'abinit': 'ABINIT'}
        for name, target in self.parts:
            for n in range(TRIES):
                self.tell(text=names[name])
                if self.install(name, target):
                    break
                if n + 1 == TRIES or self.offline:
                    raise RuntimeError(
                        'The programs could not be installed. '
                        + ('' if self.offline else 'Is there a connection to the internet? ')
                        + f'The details are in {os.path.join(self.folder, "setup.log")}'
                    )
                self.tell(text='The download stopped. Trying again.')
                time.sleep(WAIT)
        self.tell(text='Pseudopotentials for Quantum ESPRESSO')
        self.pseudopotentials()
        for program in ('pw.x', 'ph.x', 'wannier90.x', 'mpirun'):
            if not os.path.exists(os.path.join(self.programs, 'bin', program)):
                raise RuntimeError(f'{program} is missing after the installation.')

    def pseudopotentials(self):
        if pseudofiles.complete():
            return
        own = os.path.join(self.installer, 'pseudodojo')
        if os.path.isdir(own):
            shutil.copytree(own, pseudofiles.folder(), dirs_exist_ok=True)
        elif not self.offline:
            for n in range(TRIES):
                try:
                    pseudofiles.fetch()
                    return
                except ValueError:
                    if n + 1 == TRIES:
                        return  # not worth failing for: Settings offers the same download again
                    time.sleep(WAIT)

    def run(self):
        done = threading.Event()

        def report():
            while not done.wait(1.0):
                self.tell()

        t = threading.Thread(target=report, daemon=True)
        self.tell()
        t.start()
        try:
            self.all()
        except (RuntimeError, OSError) as e:
            done.set()
            t.join()
            self.tell('failed', str(e))
            return 1
        done.set()
        t.join()
        open(os.path.join(self.programs, 'complete'), 'w', encoding='utf-8').close()
        for folder in (self.packages, os.path.join(self.folder, 'mamba')):  # half of the space
            shutil.rmtree(folder, ignore_errors=True)
        self.tell('done', '', 1.0)
        return 0


if __name__ == '__main__':
    sys.exit(Installation(*(os.path.abspath(a) for a in sys.argv[1:4])).run())
