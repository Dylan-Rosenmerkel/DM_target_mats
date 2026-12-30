"""Reads running outputs: SCF iterations, how far the job is, how long it may still take, and what an error message means."""

import json
import math
import os
import re
import time

import numpy as np

from . import methods as M
from .engines.qe_response import ph_progress
from .files import read_text

RY, HA = 13.605693123, 27.211386246
CACHE = {}


def scf(path, engine):
    """[{iters: [[n, seconds or None, energy_eV, log10 residual], ...], done, target}] one entry per SCF cycle in the file."""
    try:
        k = (os.path.getmtime(path), os.path.getsize(path))
    except OSError:
        return []
    if CACHE.get(path, (None,))[0] == k:
        return CACHE[path][1]
    with open(path, encoding='utf-8', errors='replace') as f:
        t = f.read()
    out = {'qe': _qe, 'gpaw': _gpaw, 'abinit': _abinit, 'builtin': _builtin}[engine](t)
    CACHE[path] = (k, out)
    if len(CACHE) > 400:
        CACHE.pop(next(iter(CACHE)))
    return out


def _qe(t):
    out, cur = [], None
    tg = re.search(r'convergence threshold\s+=\s+([\d.E+-]+)', t)
    tg = math.log10(float(tg[1])) if tg else None
    sec = None
    for m in re.finditer(
        r'iteration #\s*(\d+)|total cpu time spent up to now is\s+([\d.]+) secs|estimated scf accuracy\s+<\s+([\d.E+-]+) Ry|^(!?)\s*total energy\s+=\s+(-?[\d.]+) Ry|convergence has been achieved in|convergence NOT achieved',
        t,
        re.M,
    ):
        if m[1]:
            if int(m[1]) == 1:
                cur = {'iters': [], 'done': False, 'target': tg}
                out.append(cur)
            it = [int(m[1]), sec, None, None]
            cur['iters'].append(it)
        elif m[2]:
            sec = float(m[2])
            if cur and cur['iters']:
                cur['iters'][-1][1] = sec
        elif cur and cur['iters']:
            if m[3]:
                v = float(m[3])
                cur['iters'][-1][3] = math.log10(v) if v > 0 else None
            elif m[5]:
                cur['iters'][-1][2] = float(m[5]) * RY
                cur['done'] = cur['done'] or m[4] == '!'
            elif 'achieved in' in m[0]:
                cur['done'] = True
    return out


def _clock(h):
    a = [int(x) for x in h.split(':')]
    return a[0] * 3600 + a[1] * 60 + a[2]


def _gpaw(t):
    out, cur, t0, prev, day = [], None, None, None, 0
    for m in re.finditer(
        r'^\|?iter:\s*(\d+)\|?\s+(\d+:\d+:\d+)\s*\|?\s*(-?[\d.]+)?c?\s*\|?\s*(-?[\d.]+|-inf|n/a)?c?\s*\|?\s*(-?[\d.]+|-inf|n/a)?c?|^Converged after|^\s*SCF.*converged',
        t,
        re.M,
    ):
        if not m[1]:
            if cur:
                cur['done'] = True
            continue
        c = _clock(m[2])
        if prev is not None and c < prev - 3600:
            day += 86400
        prev = c
        t0 = c if t0 is None else t0
        if int(m[1]) == 1 or cur is None:
            if cur:
                cur['done'] = True
            cur = {'iters': [], 'done': False, 'target': None}
            out.append(cur)

        def f(v):
            return float(v) if v and v not in ('n/a', '-inf') else None

        d, e = f(m[5]), f(m[4])
        cur['iters'].append(
            [int(m[1]), c + day - t0, f(m[3]), d if d is not None else e / 2 if e is not None else None]
        )
    return out


def _abinit(t):
    out, cur = [], None
    for m in re.finditer(
        r'^ ETOT\s*(\d+)\s+(-?[\d.]+)\s*(-?[\d.]+E[+-]\d+)\s+([\d.]+E[+-]\d+)\s+([\d.]+E[+-]\d+)|At SCF step\s+\d+, .* converged',
        t,
        re.M,
    ):
        if not m[1]:
            if cur:
                cur['done'] = True
            continue
        if int(m[1]) == 1:
            cur = {'iters': [], 'done': False, 'target': None}
            out.append(cur)
        v = float(m[5])
        cur['iters'].append([int(m[1]), None, float(m[2]) * HA, math.log10(v) if v > 0 else None])
    return out


def _builtin(t):
    out = []
    for m in re.finditer(
        r'^\[\s*([\d.]+) s\] (?:cycle \d+, goal (\S+) eV|step\s+(\d+)\s+energy (\S+) eV\s+change (\S+) eV|converged)',
        t,
        re.M,
    ):
        if m[2]:
            out.append({'iters': [], 'done': False, 'target': math.log10(float(m[2]))})
        elif out and m[3]:
            v = float(m[5])
            out[-1]['iters'].append([int(m[3]), float(m[1]), float(m[4]), math.log10(v) if v > 0 else None])
        elif out:
            out[-1]['done'] = True
    return [c for c in out if c['iters']]


def remaining(c):
    """Iterations left in an SCF cycle, from a straight-line fit of log10(residual) over its last points. None when it is not converging yet."""
    p = [(i[0], i[3]) for i in c['iters'] if i[3] is not None]
    if c['done'] or c['target'] is None or len(p) < 4:
        return None
    x, y = np.array(p[-8:]).T
    s, b = np.polyfit(x, y, 1)
    return max(0.0, (c['target'] - b) / s - x[-1]) if s < -0.03 else None


def progress(d, job, st):
    """-> {fraction, eta_s, label, scf: [...last cycles], warnings, log}"""
    eng = job['engine']
    now = time.time()
    el = (st.get('finished') or now) - (st.get('started') or now)
    out = {
        'elapsed_s': max(0.0, el),
        'eta_s': None,
        'fraction': 1.0 if st['status'] == 'done' else 0.0,
        'label': st.get('step_name', ''),
        'part': None,
        'warnings': [],
    }
    n = max(1, len(job['steps']))
    step = job['steps'][min(n, max(1, st.get('step', 1))) - 1] if job['steps'] else None
    if step is None:
        return out
    f = os.path.join(d, step['out'])
    C = scf(f, eng) if eng in ('qe', 'gpaw', 'abinit', 'builtin') else []
    if eng in ('gpaw', 'builtin', 'hamiltonian', 'own'):
        try:
            with open(os.path.join(d, 'progress.json'), encoding='utf-8') as h:
                q = json.load(h)
            i, m = q['done'], max(1, q['total'])
            out['label'] = q['label']
            frac = i / m
            if job['goal'] == 'relax':  # the number of steps is not known in advance
                frac = None
            else:
                out['part'] = [min(i + 1, m), m]
                if i and st['status'] == 'running':
                    out['eta_s'] = max(0.0, (q['time'] - st['started']) / i * (m - i) - (now - q['time']))
        except (OSError, ValueError, KeyError):
            frac = 0.0
            out['label'] = 'Starting' if not C else 'Self-consistent ground state'
        for c in C:  # the goal is not part of GPAW's table
            if c['target'] is None and job['params'].get('conv'):
                c['target'] = math.log10(job['params']['conv'])
    else:
        frac = (st.get('step', 1) - 1) / n
        out['part'] = [min(n, st.get('step', 1)), n]
        if (
            st.get('step', 1) > 1
            and st['status'] == 'running'
            and job['goal'] in ('converge', 'eos', 'elastic', 'phonons', 'tddft')
        ):
            out['eta_s'] = max(
                0.0,
                (st['step_started'] - st['started']) / (st['step'] - 1) * (n - st['step'] + 1)
                - (now - st['step_started']),
            )
        if job['goal'] == 'relax':
            frac = None
        if job['goal'] in ('dfpt', 'tc') and step['cmd'][0].endswith('ph.x') and st['status'] == 'running':
            done, total = ph_progress(read_text(f))
            frac = ((st.get('step', 1) - 1) + done / total) / n
            out['label'] = f'Vibrations: momentum {min(total, int(done) + 1)} of {total}'
            if done > 0.05:
                out['eta_s'] = (now - st['step_started']) * (total - done) / done
    if C and st['status'] == 'running':
        r = remaining(C[-1])
        it = C[-1]['iters']
        dt = [b[1] - a[1] for a, b in zip(it, it[1:]) if a[1] is not None and b[1] is not None]
        if r is not None and dt and n == 1 and job['goal'] == 'scf':
            out['eta_s'] = r * float(np.median(dt[-5:]))
            frac = it[-1][0] / (it[-1][0] + r)
        elif n == 1 and job['goal'] == 'scf':
            frac = None
        if len(it) > 60 and not C[-1]['done']:
            out['warnings'].append(
                f'{len(it)} iterations without converging. The charge is probably sloshing between atoms or k-points: stop it, then lower the mixing, raise the smearing, or start from PBE.'
            )
        y = [i[3] for i in it if i[3] is not None]
        if len(y) > 14 and min(y[-8:]) > min(y[:-8]) - 0.1:
            out['warnings'].append(
                'The last 8 iterations did not get closer to the solution. It may still recover; if not, lower the mixing or raise the smearing.'
            )
    if st['status'] == 'running':
        try:
            q = now - os.path.getmtime(f)
            if q > 1800:
                out['warnings'].append(
                    f'No new output for {q / 60:.0f} minutes. Large hybrid or phonon steps can be silent for long; otherwise it may be stuck.'
                )
        except OSError:
            pass
    if st['status'] == 'done':
        frac, out['eta_s'] = 1.0, 0.0
    out['fraction'] = frac
    k = max(0, len(C) - 6)
    out['scf'] = [dict(c, n=k + i + 1) for i, c in enumerate(C[k:])]
    out['ncycles'] = len(C)
    return out


# ---------------------------------------------------------------- error messages in plain words
def _careful(job):
    p = job.get('params') or {}
    if p.get('engine') in ('gpaw', 'qe', 'abinit') and not p.get('careful'):
        return {'label': 'Repeat with smaller steps', 'params': {'careful': True}}
    return None


def _smear(job):
    width = float((job.get('params') or {}).get('smearing') or 0)
    if not 0 < width < 0.1:
        return None
    wider = 0.1 if width >= 0.05 else 0.05
    return {'label': f'Repeat with a smearing of {wider:g} eV', 'params': {'smearing': wider}}


def _wide(job):
    width = 10 * float((job.get('params') or {}).get('smearing') or 0)
    return (
        {'label': f'Repeat with a smearing of {width:g} eV', 'params': {'smearing': width}} if width else None
    )


def _cores(job):
    n = int(job.get('cores') or 1)
    return {'label': f'Repeat on {n // 2} of {n} cores', 'cores': n // 2} if n > 1 else None


def _with_gpaw(job):
    p = job.get('params') or {}
    f = M.functional_of(p) if p.get('functional') else {}
    if (
        p.get('engine') != 'qe'
        or not f.get('gpaw')
        or not M.answers(M.get(M.ENGINES, 'gpaw'), job.get('goal'))
    ):
        return None
    return {'label': 'Repeat with GPAW', 'params': {'engine': 'gpaw', 'ecut': None, 'pseudos': None}}


# what a button under the message does: repeat the run with something changed, or open the place where it can be put right
REMEDIES = {
    'careful': _careful,
    'smear': _smear,
    'wide': _wide,
    'cores': _cores,
    'gpaw': _with_gpaw,
    'settings': lambda job: {'label': 'Open Settings', 'to': 'settings'},
    'runs': lambda job: {'label': 'Go to the runs', 'to': 'runs'},
    'structure': lambda job: {'label': 'Look at the structure', 'to': 'structure'},
    'files': lambda job: {'label': 'Open the files', 'to': 'files'},
}


def remedies(names, job):
    """The buttons under a message: what the names in REMEDIES stand for in this run. Some do not apply."""
    return [x for x in (REMEDIES[k](job) for k in names) if x]


# (what the program said, title, reason, what to try, buttons)
KNOWN = [
    (
        r'libxc needed for this functional|Libxc is not linked|not linked.*libxc',
        'This Quantum ESPRESSO was built without libxc',
        'SCAN, r2SCAN, TB09 and everything from the libxc list need that library inside pw.x.',
        'Use GPAW for this functional, or point Settings to a Quantum ESPRESSO compiled with --with-libxc.',
        ('gpaw', 'settings'),
    ),
    (
        r'too many bands are not converged',
        'The highest bands did not converge',
        'Empty bands far above the gap are the hardest to find.',
        'Ask for a few more bands than you need, or fewer in total, and run again. The number of bands stands under Options.',
        (),
    ),
    (
        r'convergence NOT achieved with a smearing of [\d.e-]+ eV, but with',
        'The smearing is too narrow',
        'With ten times this smearing the density settled, with the chosen one it did not: levels at the Fermi level flip between full and empty. Two bare faces of a slab that both conduct do that, for example.',
        'Repeat with the wider smearing. The energy extrapolated to no smearing changes little.',
        ('wide', 'structure'),
    ),
    (
        r'convergence NOT achieved|Did not converge|KohnShamConvergenceError|SCF did not converge|not enough SCF cycles to converge|did not settle',
        'The self-consistent cycle did not settle',
        'The density kept changing after the maximum number of iterations.',
        'Let the density move in smaller steps. For a metal, a wider smearing or more k-points help too. If nothing does, look at the structure: atoms at odd distances are a frequent reason.',
        ('careful', 'smear', 'structure'),
    ),
    (
        r'too few (spin up |spin down )?bands',
        'Not enough bands for all the electrons',
        'Every electron needs a place. A magnet fills more bands in one spin direction than in the other.',
        'Raise the number of bands under Options, or leave it empty: Studio then counts them.',
        (),
    ),
    (
        r'charge is wrong',
        'The electron count went wrong',
        'The smearing or the number of bands does not fit this material.',
        'Raise the smearing, add empty bands, and check whether the material is a metal.',
        ('smear',),
    ),
    (
        r'Error in routine \w*(bands|diaghg|diaghg_gpu)\b|S matrix not positive|problems computing cholesky',
        'The band solver lost its footing',
        'Usually a cutoff that is too low, two atoms too close together, or a pseudopotential with a ghost state.',
        'Check the structure first, then raise the cutoff. Fewer cores can also help.',
        ('structure', 'cores'),
    ),
    (
        r'some nodes have no k-?points|invalid number of pools|too many pools',
        'More k-point groups than k-points',
        'The cores could not be divided over the k-points.',
        'Use fewer cores.',
        ('cores',),
    ),
    (
        r'read_upf|readpp|file .*\.upf.* not found|Error in routine read_?ps|opening of pseudo',
        'A pseudopotential file is missing or unreadable',
        'Quantum ESPRESSO needs one file per element.',
        'Settings gets the PseudoDojo set, one file for nearly every element, with one press. Files of your own go into a folder listed there.',
        ('settings', 'gpaw'),
    ),
    (
        r'Unknown.*functional|unknown.*dft|funct.*not.*(avail|found|implement)|Error in routine (set_dft|matching|get_inlc)',
        'This build does not know the functional',
        'Quantum ESPRESSO was built without libxc, or the name is not available in this version.',
        'Use GPAW for this functional, or install a Quantum ESPRESSO build with libxc.',
        ('gpaw', 'settings'),
    ),
    (
        r'(dataset|setup)\w* .*not found|Could not find required PAW',
        'A GPAW dataset is missing',
        'GPAW has no dataset for this element with this functional.',
        'Use PBE, for which nearly all elements are included, or install more datasets with the command: gpaw install-data',
        (),
    ),
    (
        r'atoms? too close|atomic positions.*overlap|atoms #.*overlap|Atoms are too close',
        'Two atoms are on top of each other',
        'The structure has overlapping atoms.',
        'Look at the structure and remove the atom that is there twice.',
        ('structure',),
    ),
    (
        r'No space left on device',
        'The disk is full',
        'Wavefunction files are large.',
        'Delete old runs, then start this one again.',
        ('runs',),
    ),
    (
        r'Cannot allocate|bad_alloc|MemoryError|out of memory|Out of memory',
        'Not enough memory',
        'The calculation asked for more memory than this computer has.',
        'Use fewer cores (each keeps its own copy of some arrays), a lower cutoff, or the primitive cell. The settings page says how much memory a calculation takes, before you start it.',
        ('cores',),
    ),
    (
        r'orte_init|opal_init|PMIX ERROR|MPI_ERR_|mpirun.*\b(not found|unable)\b|There are not enough slots',
        'MPI could not start',
        'The mpirun that was used does not belong to this program, or more processes than cores were requested.',
        'In Settings, set mpirun to the one installed next to the program, or run on one core.',
        ('settings', 'cores'),
    ),
    (
        r'No module named',
        'A Python package is missing',
        'The job needs a package that is not installed in the GPAW Python.',
        'Install the package named in the message (dftd3-python for D3, phonopy for phonons, phono3py for heat conduction).',
        ('settings',),
    ),
]


def python_error(text):
    """The last error that Python reported: its message, then the line of code it comes from. '' without one.
    GPAW on several processes writes 'rank=2 L07: ' in front of every line."""
    L = [re.sub(r'^rank=\d+ L\d+: ', '', x).rstrip() for x in text.splitlines()]
    at = [
        i for i, x in enumerate(L) if re.match(r'(\w+\.)*\w*(Error|Exception|Failed)\b(?!.* occurred\.)', x)
    ]
    if not at:
        return ''
    places = [i for i in range(max(0, at[-1] - 60), at[-1]) if re.match(r'\s+File ".*", line \d+', L[i])]
    where = [L[places[-1]].strip(), L[places[-1] + 1].strip()] if places else []
    return '\n'.join([L[at[-1]], *where])


def explain(d, job, step, rc):
    from .runner import _tail

    f = ['wrapper.log', step['out'], 'stderr.txt', 'stdout.txt', 'CRASH']
    t = '\n'.join(_tail(os.path.join(d, x), 20000) for x in f)
    m = re.search(r'Error in routine.*?\n.*?\n', t)
    abi = re.findall(r'^--- !(?:\w*ERROR|\w*Error|BUG)\n.*?^message: \|\n(.*?)^\.\.\.', t, re.M | re.S)
    py = python_error(_tail(os.path.join(d, 'stderr.txt'), 40000))
    if m:
        raw = m[0].strip()
    elif abi:  # ABINIT names the reason once and then only says that it stops
        raw = '\n'.join(x.strip() for x in abi[0].strip().splitlines())
    else:
        raw = py or '\n'.join(t.strip().splitlines()[-4:])
    raw = raw[:700]
    if rc in (137, -9) or 'signal 9' in t or 'oom-kill' in t:
        k = next(x for x in KNOWN if x[1] == 'Not enough memory')
        return {
            'title': k[1],
            'text': 'The operating system stopped the run because memory ran out. ' + k[2],
            'fix': k[3],
            'do': remedies(k[4], job),
            'raw': raw,
        }
    for src in (raw, t):
        for k in KNOWN:
            if re.search(k[0], src, re.I):
                fix, ways = k[3], k[4]
                if (
                    job.get('engine') == 'qe'
                    and 'Meta' in M.functional_of(job['params']).get('group', '')
                    and 'converge' in k[1]
                ):
                    fix = f'Quantum ESPRESSO often fails to converge {job["params"]["functional"]}, above all with d electrons. Run it with GPAW.'
                    ways = ('gpaw', 'careful')
                return {'title': k[1], 'text': k[2], 'fix': fix, 'do': remedies(ways, job), 'raw': raw}
    if rc in (139, -11):
        return {
            'title': 'The program crashed',
            'text': 'Segmentation fault, usually too small a stack or mixed MPI libraries.',
            'fix': 'Run "ulimit -s unlimited" before starting Studio, and check mpirun in Settings.',
            'do': remedies(('settings', 'cores'), job),
            'raw': raw,
        }
    return {
        'title': f'{step["label"]} failed',
        'text': 'Studio does not know this message.',
        'fix': 'Read the message below and the end of the output file. Often a smaller case tells more: the same question with the accuracy "Quick look".',
        'do': remedies(('files', 'structure'), job),
        'raw': raw,
    }
