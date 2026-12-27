"""What Studio answers, before and after a change of its code that must not change any answer.

    PYTHONPATH=. python tests/outputs.py save FILE              on the old code
    PYTHONPATH=. python tests/outputs.py compare FILE           on the new code: names every answer that differs, and shows the first ones

Asked are: the suggested settings and the warnings (many crystals, every question, every program), the input files and the time they take, and
everything the page of a finished run gets, for the examples and the runs in $DFT_STUDIO_DIR. Four processes need about two minutes.
"""

import difflib
import gzip
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

from studio import advisor, config, library, workflow
from studio import methods as M
from studio import structures as S

# metals, semiconductors, layers, magnets, heavy and light elements, molecules, open frameworks, chains, rare earths
CRYSTALS = (
    'cur-Si-diamond cur-GaAs-zincblende cur-GaN-wurtzite cur-MgO-rocksalt cur-LiF-rocksalt cur-PbTe-rocksalt cur-PbS-rocksalt '
    'cur-Al-fcc cur-Cu-fcc cur-Pb-fcc cur-Fe-bcc cur-Mg-hcp cur-MgB2-alb2 cur-NbSe2-2H cur-MoS2-2H cur-WSe2-2H cur-C-graphite cur-BN-hbn '
    'cur-P-blackp cur-Te-trigonalSe cur-Bi2Te3-tetradymite cur-MnBi2Te4-mnbi2te4 cur-NiO-rocksalt cur-MnF2-rutile cur-TiO2-rutile '
    'cur-SrTiO3-perovskite cur-CsPbBr3-perovskite cur-TaAs-taas cur-Al2O3-corundum cur-CuFeS2-chalcopyrite prj-SrSn2As2 cur-Cr2AlC-max211 '
    'mol-g2-c6h6 mol-g2-h2o mol-naphthalene mol-g2-o2 por-irmof-1'
).split()
# these start from a structure that is made on another page
BUILT = ('defect', 'interface', 'slab', 'ribbon', 'dots', 'adsorb', 'barrier', 'stm')
CHANGES = [
    {},
    {'soc': True},
    {'spin': True},
    {'soc': True, 'spin': True},
    {'kpts': [3, 3, 3]},
    {'kpts': [0, 4, 70]},
    {'ecut': 50},
    {'ecut': 200, 'smearing': 0},
    {'relax_cell': True},
    {'careful': True, 'smearing': 0.3},
    {'functional': 'LDA', 'options': {'supercell': [1, 1, 1], 'qgrid': [1, 1, 1], 'kernels': ['BSE', 'LR']}},
    {'functional': 'HSE06', 'options': {'nq': [1, 1, 1], 'levels': 'orbitals'}},
    {'functional': 'PBE+U', 'U': {}},
    {'functional': 'PBE+U', 'U': {'Ni': 5, 'C': 2}},
    {'functional': 'SCAN', 'soc': True},
    {'functional': 'TB09'},
    {'functional': 'vdW-DF-cx', 'soc': True},
    {'functional': 'libxc', 'xc': ['GGA_X_B88', 'GGA_C_LYP']},
    {'functional': 'libxc', 'xc': ['GGA_X_B88', 'NONSENSE']},
    {'functional': 'M06-L', 'spin': True},
    {'functional': 'GLLB-SC'},
]


def text(answer):
    return json.dumps(
        answer, default=lambda x: x.tolist() if hasattr(x, 'tolist') else repr(x), sort_keys=True
    )


def told(f, *a, **k):
    """An error is an answer too."""
    try:
        return f(*a, **k)
    except Exception as e:  # noqa: BLE001
        return f'{type(e).__name__}: {e}'


def some(name, share):
    """The same choice every time, about one in `share`."""
    return int(hashlib.sha1(name.encode()).hexdigest(), 16) % share == 0


def of_crystal(name):
    """Settings, warnings, input files and times for one crystal."""
    d = library.get(name)
    if d is None:
        raise SystemExit(f'{name} is not in the library')
    at = S.from_dict(d)
    if not name.startswith('mol-'):
        at = S.primitive(at)
    out = {}
    for goal in (g['id'] for g in M.GOALS):
        for quality in advisor.QUALITY:
            about = {'gap': d.get('gap_exp'), 'unpaired': d.get('unpaired'), 'computed': quality == 'tight'}
            a = told(advisor.advise, at, goal, quality, **about)
            out[f'{name} {goal} {quality}: advice'] = a
            if quality != 'standard' or isinstance(a, str):
                continue
            for engine in (e['id'] for e in M.ENGINES):
                for i, change in enumerate(CHANGES):
                    key = f'{name} {goal} {engine} change {i}'
                    if i and not some(key, 25):
                        continue
                    p = {**a['params'], 'engine': engine, 'ecut': a['cutoffs'].get(engine, 500), **change}
                    out[key + ': warnings'] = said = told(advisor.validate, at, p, goal)
                    job = {'goal': goal, 'structure': S.to_dict(at), 'params': p, 'cores': 4, 'name': 'x'}
                    refused = isinstance(said, str) or any(x['level'] == 'error' for x in said)
                    if refused or goal in BUILT or not some(key, 2):
                        continue
                    out[key + ': time'] = told(workflow.estimate, job, 4)
                    out[key + ': files'] = told(files, job)
    return {k: text(v) for k, v in out.items()}


def files(job):
    build = workflow.prepare({**job, 'expert': True})[1]
    return {k: build.get(k) for k in ('files', 'steps', 'problems')}


def of_run(name):
    r = told(workflow.results, name)
    if isinstance(r, dict):
        r.pop('progress', None)  # says how long ago something was
    return {f'run {name}': text(r)}


def everything():
    out = {}
    with ProcessPoolExecutor(int(os.environ.get('CORES', 4))) as pool:
        for part in [*pool.map(of_crystal, CRYSTALS), *pool.map(of_run, names())]:
            out.update(part)
    return out


def names():
    """The examples, and the finished runs of this computer."""
    out = []
    for folder in (config.EXAMPLES, config.JOBS):
        if os.path.isdir(folder):
            out += [
                x
                for x in sorted(os.listdir(folder))
                if os.path.exists(os.path.join(folder, x, 'results.json'))
            ]
    return out


def main(what, file):
    now = everything()
    if what == 'save':
        with gzip.open(file, 'wt', encoding='utf-8', compresslevel=3) as f:
            json.dump(now, f)
        print(len(now), 'answers saved')
        return 0
    with gzip.open(file, 'rt', encoding='utf-8') as f:
        before = json.load(f)
    other = [k for k in sorted({*before, *now}) if before.get(k) != now.get(k)]
    print(f'{len(now)} answers, {len(other)} differ')
    for k in other[:40]:
        print(' ', k)
    for k in other[:3]:
        a, b = (json.dumps(json.loads(x.get(k, '""')), indent=1).splitlines() for x in (before, now))
        print('\n'.join(['', k, *list(difflib.unified_diff(a, b, 'before', 'now', lineterm='', n=1))[:40]]))
    return 1 if other else 0


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:3]))
