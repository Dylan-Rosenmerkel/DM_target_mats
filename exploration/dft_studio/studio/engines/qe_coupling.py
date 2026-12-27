"""Electron-phonon coupling of a metal with ph.x: how strongly each vibration scatters the electrons at the Fermi level.

Three k-point grids work together. A dense one resolves the Fermi surface, a coarser one is enough for the vibrations, and the momentum grid says
at which vibrations the coupling is computed. The width that replaces the sharp Fermi surface is not chosen beforehand: ten widths are computed
in one run. Afterwards the number of electron pairs behind each of them is corrected with the band energies (phase_space.py), which removes most
of the dependence on the width."""

import itertools
import math
import os
import re

import numpy as np
from scipy.ndimage import gaussian_filter1d

from .. import fermi_surface, phase_space
from ..files import read_text
from ..units import RYDBERG as RY
from .qe_input import namelist
from .qe_response import _write_phonopy

FERMI = 3  # the dense grid has this many times more k-points in each direction; it costs little next to the vibrations
WIDTH, WIDTHS = 0.005, 10  # Ry: 0.005, 0.010, ... 0.050
THZ, CM = 4.135667696, 0.1239841984  # meV: one terahertz, one inverse centimetre


def plan(p):
    """(k-points for the vibrations, k-points for the Fermi surface, momenta), each three numbers."""
    o = p.get('options') or {}
    k = [max(1, int(v)) for v in p['kpts']]
    times = max(1, int(o.get('fermi_factor') or FERMI))
    q = [max(1, int(v)) for v in o.get('qgrid') or [2, 2, 2]]
    return k, [times * v for v in k], q


def build(D, job):
    o = job['params'].get('options') or {}
    k, fine, q = plan(job['params'])
    if max(q) < 2:
        raise ValueError('The coupling needs more than one momentum of the vibrations')
    D.pw(
        'fermi',
        'Dense grid for the Fermi surface',
        kpts=fine,
        system={'la2F': True},
        electrons={'conv_thr': 1e-10},
    )
    D.pw(
        'scf',
        'Self-consistent ground state',
        kpts=k,
        control={'tstress': True},
        electrons={'conv_thr': 1e-11},
    )
    k_points = D.steps[-1]['pools']
    D.dispersion_hessian()
    ph = {
        'prefix': 'studio',
        'outdir': './tmp',
        'fildyn': 'studio.dyn',
        'fildvscf': 'dv',
        'ldisp': True,
        'nq1': q[0],
        'nq2': q[1],
        'nq3': q[2],
        'tr2_ph': float(o.get('tr2_ph') or 1e-14),
        'alpha_mix(1)': float(o.get('mixing') or 0.7),
        'electron_phonon': 'interpolated',
        'el_ph_sigma': WIDTH,
        'el_ph_nsigma': WIDTHS,
    }
    D.files['ph.in'] = f'{job["name"]}\n' + namelist('INPUTPH', ph)
    D.steps.append(
        {
            'name': 'ph',
            'label': 'Vibrations and their coupling to the electrons',
            'cmd': ['@qe/ph.x', '-in', 'ph.in'],
            'out': 'ph.out',
            'mpi': True,
            'pools': k_points,
            'kind': 'tool',
        }
    )
    D.tool(
        'q2r.x',
        'q2r',
        'Force constants between atoms',
        namelist('INPUT', {'fildyn': 'studio.dyn', 'zasr': 'simple', 'flfrc': 'studio.fc', 'la2F': True}),
    )
    mesh = interpolated(q)
    points = [' '.join(f'{v:.8f}' for v in x) for x in half(mesh)]
    D.tool(
        'matdyn.x',
        'matdyn',
        'Coupling between the computed momenta',
        namelist(
            'INPUT',
            {
                'asr': 'simple',
                'flfrc': 'studio.fc',
                'flfrq': 'studio.freq',
                'flvec': ' ',
                'la2F': True,
                'q_in_cryst_coord': True,
            },
        )
        + '\n'.join([str(len(points)), *points, '']),
    )
    return {'qgrid': q, 'fine': fine, 'mesh': mesh}


def interpolated(q):
    """The grid on which matdyn.x interpolates between the computed momenta: an even multiple of theirs, about 8000 points in three dimensions."""
    across = [v for v in q if v > 1]
    times = 2 * math.ceil(20 / (2 * np.prod(across) ** (1 / len(across))))
    return [v * max(2, times) if v > 1 else 1 for v in q]


def half(mesh):
    """One of each pair (q, -q) of the grid, as fractions. The grid is shifted by half a step so that it leaves out q = 0. There the frequencies
    vanish and matdyn.x divides by them: its own integral (dos = .true.) then holds no number, or an arbitrary one."""
    first = next(i for i, n in enumerate(mesh) if n > 1)
    axes = [
        (np.arange(n // 2 if i == first else n) + 0.5) / n if n > 1 else np.zeros(1)
        for i, n in enumerate(mesh)
    ]
    return np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1).reshape(-1, 3)


def read_grid(path, mesh):
    """A quantity that matdyn.x wrote for the points of half(mesh), on the whole grid: [i, j, k, mode]. None while the file is not complete."""
    lines = read_text(path).splitlines()
    head = lines and re.search(r'nbnd=\s*(\d+), nks=\s*(\d+)', lines[0])
    if not head:
        return None
    modes, count = int(head[1]), int(head[2])
    rows = math.ceil(modes / 6)  # six numbers in a line, ten characters each
    block = [''.join(l.ljust(60)[:60] for l in lines[2 + i * (rows + 1) :][:rows]) for i in range(count)]
    try:
        x = np.array([[float(b[10 * j : 10 * j + 10]) for j in range(modes)] for b in block])
    except ValueError:
        return None
    first = next(i for i, n in enumerate(mesh) if n > 1)
    shape = [n // 2 if i == first else n for i, n in enumerate(mesh)]
    x = x.reshape(*shape, modes)
    turned = x
    for i, n in enumerate(mesh):
        turned = np.flip(turned, i) if n > 1 else turned  # -q of (i + 1/2) / n is the point n - 1 - i
    return np.concatenate([x, turned], axis=first)


def spectra(folder, mesh, dos):
    """The Eliashberg function for every width: [{w (meV), a2f}], or None. dos: states per Ry and spin at the Fermi level for each width.

    a2F(w) = sum over momenta and modes of gamma / (2 pi N w) at w = the frequency of the mode, with its width gamma; between the points of the grid
    both are interpolated linearly."""
    w = read_grid(os.path.join(folder, 'studio.freq'), mesh)
    g = [read_grid(os.path.join(folder, f'elph.gamma.{i + 1}'), mesh) for i in range(len(dos))]
    if w is None or any(x is None for x in g):
        return None
    w, g = w * CM, np.array(g) * THZ / 1000  # both in meV
    top, bins = 1.03 * w.max(), 300
    fine = [max(1, math.ceil((2e5 / np.prod(mesh)) ** (1 / 3))) if n > 1 else 1 for n in mesh]
    total = np.zeros((len(dos), bins))
    corners = list(itertools.product(*[(0, 1) if n > 1 else (0,) for n in mesh]))
    W = [np.roll(w, [-c for c in corner], (0, 1, 2)) for corner in corners]
    G = [np.roll(g, [-c for c in corner], (1, 2, 3)) for corner in corners]
    for step in itertools.product(*[(np.arange(n) + 0.5) / n for n in fine]):
        share = [
            np.prod([s if c else 1 - s for s, c, n in zip(step, corner, mesh) if n > 1]) for corner in corners
        ]
        at = sum(s * x for s, x in zip(share, W)).ravel()
        width = sum(s * x for s, x in zip(share, G)).reshape(len(dos), -1)
        use = at > 0.3  # meV: slower than any vibration that carries coupling, or unstable
        index = (at[use] / top * bins).astype(int)
        for i in range(len(dos)):
            total[i] += np.bincount(index, width[i, use] / at[use], bins)
    total /= np.prod(mesh) * np.prod(fine) * top / bins * 2 * np.pi * np.array(dos)[:, None] / (RY * 1000)
    e = (np.arange(bins) + 0.5) * top / bins
    smooth = gaussian_filter1d(total, 1.0, axis=1, mode='constant')
    return [{'w': e.round(5).tolist(), 'a2f': np.clip(x, 0, None).round(6).tolist()} for x in smooth]


def read_modes(folder):
    """What ph.x computed at each momentum: [{q, weight, w (meV), widths: [{width (Ry), dos (1/Ry, one spin), lam}]}]."""
    out = []
    for i, part in enumerate(re.split(r'Calculation of q =', read_text(os.path.join(folder, 'ph.out')))[1:]):
        dyn = read_text(os.path.join(folder, f'studio.dyn{i + 1}')).split('Diagonalizing')[0]
        star = len(re.findall(r'^\s*q = \(', dyn, re.M))
        w = [float(v) * THZ for v in re.findall(r'freq \(\s*\d+\) =\s+(-?[\d.]+) \[THz\]', part)]
        widths = []
        for m in re.finditer(
            r'Gaussian Broadening:\s+([\d.]+) Ry(.*?)(?=Gaussian Broadening|\Z)', part, re.S
        ):
            lam = [float(v) for v in re.findall(r'lambda\(\s*\d+\)=\s*(-?[\d.]+)', m[2])][: len(w)]
            dos = re.search(r'DOS =\s+([\d.]+)', m[2])
            if len(lam) == len(w) and dos:
                widths.append({'width': float(m[1]), 'dos': float(dos[1]), 'lam': lam})
        if not star or not w or len(widths) < WIDTHS:
            break  # this momentum is not finished
        out.append(
            {
                'q': [float(v) for v in part.split()[:3]],
                'weight': star,
                'w': w[: len(widths[0]['lam'])],
                'widths': widths[:WIDTHS],
            }
        )
    return out


def direct(modes, i):
    """(coupling, logarithmic mean energy in meV) for width i as a plain sum over the computed momenta, without interpolation."""
    total = sum(m['weight'] for m in modes)
    w = np.concatenate([m['w'] for m in modes])
    s = np.concatenate([m['weight'] / total * np.array(m['widths'][i]['lam']) for m in modes])
    use = (w > 0.3) & (s > 0)
    lam = float(s[use].sum())
    return lam, float(np.exp((s[use] * np.log(w[use])).sum() / lam)) if lam > 0 else 0.0


def read_bands(folder):
    """(k-points as fractions, energies e[k, band] in eV, Fermi level) of the dense grid, or None."""
    t = read_text(os.path.join(folder, 'fermi.out'))
    ef = re.findall(r'the Fermi energy is\s+(-?[\d.]+)', t)
    if not ef or 'cryst. coord.' not in t:
        return None
    k = re.findall(
        r'k\(\s*\d+\) = \(\s*(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\), wk', t[t.rindex('cryst. coord.') :]
    )
    e = [
        [float(v) for v in re.findall(r'-?\d+\.\d{4}', m[1])]
        for m in re.finditer(
            r'bands \(ev\):\s*\n\n(.*?)\n\s*\n', t[t.rfind('End of self-consistent') :], re.S
        )
    ]
    if not e or len(k) < len(e) or len({len(v) for v in e}) > 1:
        return None
    return np.array(k[: len(e)], float), np.array(e), float(ef[-1])


def phase(folder, job, modes):
    """phase_space.correction() for this run, or None when the band energies cannot be used."""
    s, m, got = job['structure'], job['meta'], read_bands(folder)
    if not got:
        return None
    k, e, ef = got
    e = phase_space.unfold(s['cell'], s['atoms'], k, e, m['fine'])
    if e is None:
        return None
    cell = np.array(s['cell'], float)
    q = np.array([x['q'] for x in modes]) @ cell.T / np.linalg.norm(cell[0]) * np.array(m['fine'])
    if np.abs(q - np.rint(q)).max() > 0.02:
        return None
    widths = [x['width'] * RY for x in modes[0]['widths']]
    out = phase_space.correction(cell, e, ef, widths, np.rint(q).astype(int), m['qgrid'])
    if m.get('soc'):  # a band with spin-orbit coupling holds one electron: these are the states of both spins
        out['dos'], out['dense'] = out['dos'] / 2, out['dense'] / 2
    return out


def collect(folder, job):
    m, s = job['meta'], job['structure']
    R = {}
    t = read_text(os.path.join(folder, 'scf.out'))
    e = re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', t)
    if e:
        R['energy_eV'] = float(e[-1]) * RY
    modes = read_modes(folder)
    done = modes and m.get('mesh') and 'JOB DONE' in read_text(os.path.join(folder, 'matdyn.out'))
    found = done and spectra(folder, m['mesh'], [x['dos'] for x in modes[0]['widths']])
    if found:
        p = re.findall(r'P=\s*(-?[\d.]+)', t)
        rows = [direct(modes, i) for i in range(WIDTHS)]
        R['coupling'] = {
            'qgrid': m['qgrid'],
            'fine': m['fine'],
            'width_eV': [x['width'] * RY for x in modes[0]['widths']],
            'dos': [x['dos'] / RY for x in modes[0]['widths']],  # states per eV, spin and cell
            'direct': [{'lam': a, 'w_log': b} for a, b in rows],
            'spectra': found,
            'modes': [
                {'q': x['q'], 'weight': x['weight'], 'w': x['w'], 'lam': [y['lam'] for y in x['widths']]}
                for x in modes
            ],
            'pressure_GPa': float(p[-1]) / 10 if p else None,
            'phase': phase(folder, job, modes),
        }
        got = read_bands(folder)
        n = re.search(r'number of electrons\s+=\s+([\d.]+)', t)
        if got and n:
            k, bands, ef = got
            R['fermi'] = fermi_surface.keep(
                k, bands[None], ef, m['fine'], 1 if m.get('soc') else 2, float(n[1])
            )
    fc = os.path.join(folder, 'studio.fc')
    if os.path.exists(fc) and 'JOB DONE' in read_text(os.path.join(folder, 'q2r.out')):
        y = os.path.join(folder, 'phonopy.yaml')
        if not os.path.exists(y):
            _write_phonopy(fc, y, s, {})
        R.update(phonons_ready=True, supercell=m['qgrid'])
    return R
