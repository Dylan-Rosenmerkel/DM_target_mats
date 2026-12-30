"""Writes studio/calculations/pictures.json: a small picture of a real result for the calculations that come with Studio.

PYTHONPATH=. python data/make_calculations.py [RUN ...]

Those that work on a finished run are computed here, from the examples. RUN: folders of finished runs of the others, which need DFT."""

import json
import os
import subprocess
import sys
import tempfile

from studio import config, pictures, runner, workflow
from studio import own_calculations as C

BASE = {  # the finished run and the options
    'other_isotopes': ('example-Si-motion', {}),
    'heat_of_electrons': ('example-Cu-dos', {}),
    'range_of_electrons': ('example-Si-optics', {}),
    'orbital_in_zone': ('example-MoS2-berry', {'orbitals': 'Mo d', 'points': 61}),
}


def result(name, base, options):
    with tempfile.TemporaryDirectory() as d:
        config.WORK, config.JOBS = d, os.path.join(d, 'jobs')
        q = {'goal': C.STUDIO + name, 'params': {'options': options}, 'extra': {'base': base}}
        there = runner.folder(runner.create(*workflow.prepare(q), start=False))
        subprocess.run([sys.executable, 'run.py'], cwd=there, check=True)
        return C.collect(there, None)['own']


if __name__ == '__main__':
    p = os.path.join(C.GALLERY, 'pictures.json')
    out = json.load(open(p)) if os.path.exists(p) else {}  # noqa: SIM115
    for name, (base, options) in BASE.items():
        out[name] = pictures.own(result(name, base, options))
    for d in sys.argv[1:]:
        job, own = (json.load(open(os.path.join(d, f))) for f in ('job.json', 'results.json'))  # noqa: SIM115
        out[job['goal'][len(C.STUDIO) :]] = pictures.own(own['own'])
    with open(p, 'w') as f:
        json.dump(dict(sorted(out.items())), f, separators=(',', ':'))
        f.write('\n')
    print(len(out), 'pictures')
